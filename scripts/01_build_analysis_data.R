# Build the analysis-ready dataset

library(tidyverse)

clinical <- read_tsv(
  here::here("data", "raw", "df_clinical.tsv"),
  na = "NA"
)
cna <- read_tsv(here::here("data", "raw", "df_cna.tsv"), na = "NA")
mut <- read_tsv(here::here("data", "raw", "df_mut.tsv"), na = "NA")
maf <- read_tsv(here::here("data", "raw", "maf.tsv"), na = "NA")

# 1. Cohort: WHO-2016 MDS at diagnosis ----

mds_who_categories <- c(
  "MDS-MLD",
  "MDS-EB1",
  "MDS-EB2",
  "MDS-RS-SLD",
  "MDS-RS-MLD",
  "MDS-SLD",
  "MDS-del5q",
  "MDS-SLD/MLD",
  "MDS-U",
  "MDS-RS-SLD/MLD"
)

cohort_who <- clinical |>
  filter(WHO_2016 %in% mds_who_categories)

# 2. Outcome: AML transformation within 2 years ----

cohort_outcome <- cohort_who |>
  mutate(
    outcome = case_when(
      AMLt_STATUS == 1 & AMLt_YEARS <= 2 ~ "transform",
      AMLt_YEARS >= 2 ~ "no_transform",
      TRUE ~ NA_character_
    ),
    outcome = factor(outcome, levels = c("no_transform", "transform"))
  )

cohort <- cohort_outcome |>
  filter(!is.na(outcome))

# Baseline IPSS-R/IPSS-M scores are required to compare candidate models
# against those clinical baselines (scripts/08_compare_models.R); dropping
# incomplete cases here, rather than after modeling, keeps the training and
# test populations consistent with what gets reported in the comparison.
n_missing_baseline <- sum(
  is.na(cohort$IPSSR_SCORE) | is.na(cohort$IPSSM) | is.na(cohort$IPSSM_SCORE)
)

cohort <- cohort |>
  filter(!is.na(IPSSR_SCORE), !is.na(IPSSM), !is.na(IPSSM_SCORE))

# 3. Split off the early-HSCT / no-transformation subgroup ----

cohort <- cohort |>
  mutate(
    early_hsct_no_transform = outcome == "no_transform" &
      transplant == 1 &
      !is.na(time_to_transplant_days) &
      time_to_transplant_days <= 365 * 2
  )

# 4. Aggregate maf.tsv to one row per patient ----

maf_agg <- maf |>
  mutate(VAF = as.numeric(VAF)) |>
  group_by(ID) |>
  summarise(
    n_variants = n(),
    vaf_sum = sum(VAF[GENE != "TP53"], na.rm = TRUE),
    TP53_max_VAF = if (!any(GENE == "TP53")) {
      0
    } else if (all(is.na(VAF[GENE == "TP53"]))) {
      NA_real_
    } else {
      max(VAF[GENE == "TP53"], na.rm = TRUE)
    },
    .groups = "drop"
  )

# 5. Copy-number abnormalities ----

top_cna_cols <- c(
  "del5q",
  "plus8",
  "delY",
  "del7",
  "del20q",
  "del7q",
  "del12p",
  "del13",
  "del11q",
  "plus21",
  "del17p",
  "del18",
  "del3p",
  "del16q",
  "plus1p",
  "del4q"
)

cna_features <- cna |>
  select(ID, all_of(top_cna_cols))

# 6. Mutations ----
gene_cols <- setdiff(
  names(mut),
  c("ID", "TP53", "TP53mono", "TP53multi", "TET2", "TET2bi", "TET2other")
)

min_carriers <- 30

# FLT3_ITD and MLL_PTD forced in
always_include_genes <- c("FLT3_ITD", "MLL_PTD")

frequent_genes <- mut |>
  filter(ID %in% cohort$ID) |>
  summarise(across(all_of(gene_cols), sum)) |>
  pivot_longer(everything(), names_to = "gene", values_to = "n") |>
  filter(n >= min_carriers | gene %in% always_include_genes) |>
  pull(gene)

mut_features <- mut |>
  select(ID, all_of(frequent_genes), TP53mono, TP53multi, TET2bi, TET2other)

# 7. Assemble ----

analysis_df <- cohort |>
  mutate(
    .keep = "none",
    ID,
    outcome,
    early_hsct_no_transform,

    # demographics
    age = AGE,
    sex = factor(SEX, levels = c("F", "M")),
    mds_type = fct_na_value_to_level(factor(MDS_TYPE), "unknown"),

    # labs
    bm_blast = BM_BLAST,
    wbc = WBC,
    anc = ANC,
    monocytes = MONOCYTES,
    hb = HB,
    plt = PLT,

    # WHO and cytogenetics
    who_2016 = fct_relevel(factor(WHO_2016), "MDS-SLD"),
    cyto_ipssr = fct_na_value_to_level(
      factor(
        CYTO_IPSSR,
        levels = c("Very-Good", "Good", "Int", "Poor", "Very-Poor")
      ),
      "unknown"
    ),
    complex_karyotype = factor(complex, levels = c("non-complex", "complex")),
    tp53_locus_abnormal = as.integer(chr17 != "normal")
  ) |>
  left_join(cna_features, by = "ID") |>
  left_join(mut_features, by = "ID") |>
  left_join(maf_agg, by = "ID") |>
  mutate(
    # zero-fill for wildtype subjects
    had_maf_row = !is.na(n_variants),
    n_variants = replace_na(n_variants, 0),
    vaf_sum = if_else(had_maf_row, vaf_sum, 0),
    TP53_max_VAF = if_else(had_maf_row, TP53_max_VAF, 0),
    had_maf_row = NULL
  )

# 8. Cohort derivation counts ----

n_missing_amlt <- sum(
  is.na(cohort_who$AMLt_STATUS) | is.na(cohort_who$AMLt_YEARS)
)
n_excluded <- sum(is.na(cohort_outcome$outcome))
n_train_neg <- sum(
  cohort$outcome == "no_transform" & !cohort$early_hsct_no_transform
)
n_event <- sum(cohort$outcome == "transform")

cohort_flow_counts <- tibble::tibble(
  step = c(
    "who_2016_diagnosis",
    "missing_amlt_data",
    "censored_no_event",
    "missing_baseline_scores",
    "analyzable_cohort",
    "event",
    "no_event",
    "held_out_early_hsct",
    "training_negatives",
    "training_set"
  ),
  n = c(
    nrow(cohort_who),
    n_missing_amlt,
    n_excluded - n_missing_amlt,
    n_missing_baseline,
    nrow(cohort),
    n_event,
    sum(cohort$outcome == "no_transform"),
    sum(cohort$early_hsct_no_transform),
    n_train_neg,
    n_event + n_train_neg
  )
)

write_tsv(
  cohort_flow_counts,
  here::here("data", "processed", "cohort_flow_counts.tsv")
)

write_tsv(analysis_df, here::here("data", "processed", "analysis_df.tsv"))

# Table 1

library(tidyverse)
library(gtsummary)

analysis_df <- read_tsv(
  here::here("data", "processed", "analysis_df.tsv"),
  show_col_types = FALSE
)
clinical <- read_tsv(
  here::here("data", "raw", "df_clinical.tsv"),
  na = "NA",
  show_col_types = FALSE
)

table1_df <- analysis_df |>
  left_join(
    clinical |> select(ID, IPSSR, IPSSM),
    by = "ID"
  ) |>
  mutate(
    outcome = fct_recode(
      outcome,
      "AML transformation" = "transform",
      "No transformation" = "no_transform"
    ),
    n_cna_abnormalities = del5q +
      plus8 +
      delY +
      del7 +
      del20q +
      del7q +
      del12p +
      del13 +
      del11q +
      plus21 +
      del17p +
      del18 +
      del3p +
      del16q +
      plus1p +
      del4q,
    any_monosomy7_del7q = as.integer(del7 == 1 | del7q == 1),
    TP53 = as.integer(TP53mono == 1 | TP53multi == 1),
    TET2 = as.integer(TET2bi == 1 | TET2other == 1),
    IPSSR = factor(
      IPSSR,
      levels = c("Very-Low", "Low", "Int", "High", "Very-High")
    ),
    IPSSM = factor(
      IPSSM,
      levels = c(
        "Very-Low",
        "Low",
        "Moderate-Low",
        "Moderate-High",
        "High",
        "Very-High"
      )
    ),

    mds_type = fct_relevel(mds_type, "primary", "s_t_MDS", "unknown"),
    who_2016 = fct_relevel(
      who_2016,
      "MDS-SLD",
      "MDS-SLD/MLD",
      "MDS-RS-SLD",
      "MDS-RS-MLD",
      "MDS-MLD",
      "MDS-del5q",
      "MDS-U",
      "MDS-EB1",
      "MDS-EB2"
    ),
    cyto_ipssr = fct_relevel(
      cyto_ipssr,
      "Very-Good",
      "Good",
      "Int",
      "Poor",
      "Very-Poor",
      "unknown"
    ),
    complex_karyotype = fct_relevel(complex_karyotype, "non-complex", "complex")
  )

table1_vars <- c(
  # demographics
  "age",
  "sex",
  "mds_type",

  # labs at diagnosis
  "bm_blast",
  "wbc",
  "anc",
  "hb",
  "plt",

  # disease classification and risk scores
  "who_2016",
  "IPSSR",
  "IPSSM",

  # cytogenetics
  "cyto_ipssr",
  "complex_karyotype",
  "tp53_locus_abnormal",
  "any_monosomy7_del7q",
  "n_cna_abnormalities",

  # mutations
  "TP53",
  "TP53mono",
  "TP53multi",
  "TET2",
  "TET2bi",
  "TET2other",
  "ASXL1",
  "SF3B1",
  "DNMT3A",
  "RUNX1",
  "EZH2",
  "U2AF1",
  "SRSF2",
  "STAG2",
  "n_variants"
)

table1_labels <- list(
  age ~ "Age, years",
  sex ~ "Sex",
  mds_type ~ "MDS type",
  bm_blast ~ "Bone marrow blasts, %",
  wbc ~ "WBC, ×10⁹/L",
  anc ~ "ANC, ×10⁹/L",
  hb ~ "Hemoglobin, g/dL",
  plt ~ "Platelets, ×10⁹/L",
  who_2016 ~ "WHO 2016 classification",
  IPSSR ~ "IPSS-R risk category",
  IPSSM ~ "IPSS-M risk category",
  cyto_ipssr ~ "IPSS-R cytogenetic risk group",
  complex_karyotype ~ "Complex karyotype",
  tp53_locus_abnormal ~ "TP53 locus abnormality",
  any_monosomy7_del7q ~ "Monosomy 7 or del(7q)",
  n_cna_abnormalities ~ "No. of CNA abnormalities",
  TP53 ~ "TP53, any",
  TP53mono ~ "TP53, monoallelic",
  TP53multi ~ "TP53, multi-hit",
  TET2 ~ "TET2, any",
  TET2bi ~ "TET2, biallelic",
  TET2other ~ "TET2, other",
  ASXL1 ~ "ASXL1",
  SF3B1 ~ "SF3B1",
  DNMT3A ~ "DNMT3A",
  RUNX1 ~ "RUNX1",
  EZH2 ~ "EZH2",
  U2AF1 ~ "U2AF1",
  SRSF2 ~ "SRSF2",
  STAG2 ~ "STAG2",
  n_variants ~ "No. of driver mutations"
)

tbl1 <- table1_df |>
  filter(!early_hsct_no_transform) |>
  select(outcome, all_of(table1_vars)) |>
  tbl_summary(
    by = outcome,
    missing = "no",
    type = list(n_cna_abnormalities ~ "continuous", n_variants ~ "continuous"),
    statistic = list(all_continuous() ~ "{median} ({p25}, {p75})"),
    label = table1_labels
  ) |>
  bold_labels()

tbl1

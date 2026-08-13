# Main predictors

library(tidymodels)

source(here::here("scripts", "04_prep_split.R"))

predictor_labels <- c(
  age = "Age",
  sex = "Sex",
  mds_type = "MDS type",
  bm_blast = "Bone marrow blasts (%)",
  wbc = "WBC",
  anc = "ANC",
  monocytes = "Monocyte count",
  hb = "Hemoglobin",
  plt = "Platelets",
  who_2016 = "WHO 2016 subtype",
  cyto_ipssr = "IPSS-R cytogenetic risk",
  complex_karyotype = "Complex karyotype",
  tp53_locus_abnormal = "TP53 locus abnormality",
  del5q = "del(5q)",
  plus8 = "+8 (trisomy 8)",
  delY = "-Y",
  del7 = "-7 (monosomy 7)",
  del20q = "del(20q)",
  del7q = "del(7q)",
  del12p = "del(12p)",
  del13 = "del(13)",
  del11q = "del(11q)",
  plus21 = "+21",
  del17p = "del(17p)",
  del18 = "del(18)",
  del3p = "del(3p)",
  del16q = "del(16q)",
  plus1p = "+1p",
  del4q = "del(4q)",
  MLL_PTD = "MLL-PTD",
  FLT3_ITD = "FLT3-ITD",
  TP53mono = "TP53, monoallelic",
  TP53multi = "TP53, multi-hit",
  TET2bi = "TET2, biallelic",
  TET2other = "TET2, other",
  n_variants = "No. of driver mutations",
  vaf_sum = "Total non-TP53 VAF",
  TP53_max_VAF = "TP53 max VAF"
)

label_predictor <- function(x) {
  unname(if_else(x %in% names(predictor_labels), predictor_labels[x], x))
}

lasso_saved <- readRDS(here::here("models", "lasso_fit.rds"))
rf_saved <- readRDS(here::here("models", "rf_fit.rds"))
xgb_saved <- readRDS(here::here("models", "xgb_fit.rds"))

base_predictors <- setdiff(names(model_data), c("ID", "outcome"))
base_predictors_sorted <- base_predictors[order(-nchar(base_predictors))]

map_to_base <- function(term) {
  vapply(
    term,
    function(t) {
      is_match <- t == base_predictors_sorted |
        startsWith(t, paste0(base_predictors_sorted, "_"))
      if (!any(is_match)) {
        NA_character_
      } else {
        base_predictors_sorted[which(is_match)[1]]
      }
    },
    character(1)
  )
}

# LASSO: nonzero coefficients
lasso_importance <- tidy(extract_fit_parsnip(lasso_saved$fit)) |>
  filter(term != "(Intercept)", estimate != 0) |>
  mutate(base = map_to_base(term), importance = abs(estimate)) |>
  group_by(base) |>
  summarise(importance = max(importance), .groups = "drop")

n_selected <- nrow(lasso_importance)

# RF/XGBoost: top-N by importance
rf_importance <- randomForest::importance(extract_fit_engine(rf_saved$fit)) |>
  as_tibble(rownames = "term") |>
  mutate(base = map_to_base(term)) |>
  group_by(base) |>
  summarise(importance = sum(MeanDecreaseGini), .groups = "drop") |>
  slice_max(importance, n = n_selected, with_ties = FALSE)

xgb_importance <- xgboost::xgb.importance(
  model = extract_fit_engine(xgb_saved$fit)
) |>
  as_tibble() |>
  mutate(base = map_to_base(Feature)) |>
  group_by(base) |>
  summarise(importance = sum(Gain), .groups = "drop") |>
  slice_max(importance, n = n_selected, with_ties = FALSE)

predictor_sets <- list(
  LASSO = lasso_importance$base,
  `Random forest` = rf_importance$base,
  XGBoost = xgb_importance$base
)

overlap_table <- tibble(base = base_predictors) |>
  mutate(
    in_lasso = base %in% predictor_sets$LASSO,
    in_rf = base %in% predictor_sets$`Random forest`,
    in_xgb = base %in% predictor_sets$XGBoost,
    n_models = in_lasso + in_rf + in_xgb
  ) |>
  filter(n_models > 0) |>
  arrange(desc(n_models), base)

print(overlap_table, n = Inf)

# Ranked dot plot

dot_data <- bind_rows(
  lasso_importance |> mutate(model = "LASSO"),
  rf_importance |> mutate(model = "Random forest"),
  xgb_importance |> mutate(model = "XGBoost")
) |>
  group_by(model) |>
  mutate(importance_scaled = importance / max(importance)) |>
  ungroup() |>
  left_join(
    overlap_table |> select(base, n_models),
    by = "base"
  )

# order predictors by LASSO importance, breaking ties (or LASSO absence)
# by RF importance, then XGBoost importance
feature_order <- overlap_table |>
  left_join(
    lasso_importance |> select(base, lasso_imp = importance),
    by = "base"
  ) |>
  left_join(rf_importance |> select(base, rf_imp = importance), by = "base") |>
  left_join(
    xgb_importance |> select(base, xgb_imp = importance),
    by = "base"
  ) |>
  mutate(across(c(lasso_imp, rf_imp, xgb_imp), \(x) replace_na(x, 0))) |>
  arrange(lasso_imp, rf_imp, xgb_imp) |>
  pull(base)

dot_data <- dot_data |>
  mutate(
    base = factor(
      label_predictor(base),
      levels = label_predictor(feature_order)
    ),
    model = factor(model, levels = c("LASSO", "Random forest", "XGBoost"))
  )

dot_plot <- ggplot(
  dot_data,
  aes(model, base, size = importance_scaled, color = model)
) +
  geom_point() +
  scale_size_area(max_size = 8) +
  scale_color_manual(
    values = c(
      LASSO = "#1B9E77",
      `Random forest` = "#D95F02",
      XGBoost = "#7570B3"
    )
  ) +
  labs(
    x = NULL,
    y = NULL,
    size = "Rescaled\nimportance"
  ) +
  guides(color = "none") +
  theme_minimal(base_size = 13, base_family = "Arial") +
  theme(
    panel.grid.major.x = element_blank(),
    text = element_text(color = "black"),
    axis.text = element_text(color = "black")
  )

ggsave(
  here::here("figures", "predictor_overlap.png"),
  dot_plot,
  width = 8,
  height = 8,
  dpi = 300
)

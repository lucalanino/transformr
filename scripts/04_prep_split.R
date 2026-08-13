# Shared data prep + train/test split

library(tidymodels)

set.seed(209)

analysis_df <- readr::read_tsv(
  here::here("data", "processed", "analysis_df.tsv"),
  show_col_types = FALSE
)

model_data <- analysis_df |>
  filter(!early_hsct_no_transform) |>
  select(-early_hsct_no_transform) |>
  mutate(
    outcome = factor(outcome, levels = c("transform", "no_transform")),
    across(c(sex, mds_type, who_2016, cyto_ipssr, complex_karyotype), as.factor)
  )

split <- initial_split(model_data, prop = 0.8, strata = outcome)
cv_folds <- vfold_cv(training(split), v = 5, strata = outcome)

# Decision threshold at sens = 0.9
choose_threshold <- function(oof_predictions, prob_col, target_sens = 0.90) {
  roc_curve(oof_predictions, outcome, {{ prob_col }}) |>
    filter(sensitivity >= target_sens) |>
    slice_max(specificity, n = 1, with_ties = FALSE) |>
    pull(.threshold)
}

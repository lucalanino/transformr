# Compare LASSO, random forest, and gradient boosting (xgboost) against the
# IPSS-R/IPSS-M baselines on the same held-out test set.

library(tidymodels)

source(here::here("scripts", "04_prep_split.R"))

lasso_saved <- readRDS(here::here("models", "lasso_fit.rds"))
rf_saved <- readRDS(here::here("models", "rf_fit.rds"))
xgb_saved <- readRDS(here::here("models", "xgb_fit.rds"))

lasso_fit <- lasso_saved$fit
rf_fit <- rf_saved$fit
xgb_fit <- xgb_saved$fit
lasso_threshold <- lasso_saved$threshold
rf_threshold <- rf_saved$threshold
xgb_threshold <- xgb_saved$threshold

clinical <- readr::read_tsv(
  here::here("data", "raw", "df_clinical.tsv"),
  na = "NA",
  show_col_types = FALSE
)

model_data_indexed <- model_data |>
  mutate(.row = row_number()) |>
  select(.row, ID)

lasso_preds <- collect_predictions(lasso_fit) |>
  mutate(
    lasso_class = factor(
      if_else(.pred_transform >= lasso_threshold, "transform", "no_transform"),
      levels = c("transform", "no_transform")
    )
  ) |>
  select(.row, lasso_prob = .pred_transform, lasso_class)

rf_preds <- collect_predictions(rf_fit) |>
  mutate(
    rf_class = factor(
      if_else(.pred_transform >= rf_threshold, "transform", "no_transform"),
      levels = c("transform", "no_transform")
    )
  ) |>
  select(.row, rf_prob = .pred_transform, rf_class)

xgb_preds <- collect_predictions(xgb_fit) |>
  mutate(
    xgb_class = factor(
      if_else(.pred_transform >= xgb_threshold, "transform", "no_transform"),
      levels = c("transform", "no_transform")
    )
  ) |>
  select(.row, xgb_prob = .pred_transform, xgb_class)

comparison_data <- model_data_indexed |>
  inner_join(lasso_preds, by = ".row") |>
  inner_join(rf_preds, by = ".row") |>
  inner_join(xgb_preds, by = ".row") |>
  left_join(
    clinical |> select(ID, IPSSR_SCORE, IPSSM, IPSSM_SCORE),
    by = "ID"
  ) |>
  left_join(model_data |> select(ID, outcome), by = "ID") |>
  mutate(
    ipssr_class = factor(
      if_else(IPSSR_SCORE >= 3.5, "transform", "no_transform"),
      levels = c("transform", "no_transform")
    ),
    ipssm_class = factor(
      if_else(
        IPSSM %in% c("Moderate-High", "High", "Very-High"),
        "transform",
        "no_transform"
      ),
      levels = c("transform", "no_transform")
    )
  )

# IPSS-R/IPSS-M recalibration ----

ipssr_recal_train <- training(split) |>
  select(ID, outcome) |>
  inner_join(clinical |> select(ID, IPSSR_SCORE), by = "ID") |>
  filter(!is.na(IPSSR_SCORE))

ipssr_recal_fit <- logistic_reg() |>
  set_engine("glm") |>
  fit(outcome ~ IPSSR_SCORE, data = ipssr_recal_train)

ipssm_recal_train <- training(split) |>
  select(ID, outcome) |>
  inner_join(clinical |> select(ID, IPSSM_SCORE), by = "ID") |>
  filter(!is.na(IPSSM_SCORE))

ipssm_recal_fit <- logistic_reg() |>
  set_engine("glm") |>
  fit(outcome ~ IPSSM_SCORE, data = ipssm_recal_train)

comparison_data <- comparison_data |>
  bind_cols(
    predict(ipssr_recal_fit, comparison_data, type = "prob") |>
      select(ipssr_recal_prob = .pred_transform)
  ) |>
  bind_cols(
    predict(ipssm_recal_fit, comparison_data, type = "prob") |>
      select(ipssm_recal_prob = .pred_transform)
  )

readr::write_tsv(
  comparison_data,
  here::here("data", "processed", "comparison_data.tsv")
)

# 1. AUC (threshold-free) ----

auc_table <- bind_rows(
  roc_auc(comparison_data, outcome, lasso_prob) |> mutate(model = "LASSO"),
  roc_auc(comparison_data, outcome, rf_prob) |> mutate(model = "Random forest"),
  roc_auc(comparison_data, outcome, xgb_prob) |> mutate(model = "XGBoost"),
  roc_auc(comparison_data, outcome, IPSSR_SCORE) |> mutate(model = "IPSS-R"),
  roc_auc(comparison_data, outcome, IPSSM_SCORE) |> mutate(model = "IPSS-M")
) |>
  select(model, roc_auc = .estimate)

print(auc_table)

# 2. Sensitivity/specificity at each candidate's actual cutoff ----

sens_spec_at_cutoff <- function(estimate_col, model_name) {
  bind_rows(
    sens(comparison_data, outcome, {{ estimate_col }}),
    spec(comparison_data, outcome, {{ estimate_col }})
  ) |>
    mutate(model = model_name) |>
    select(model, .metric, .estimate)
}

cutoff_table <- bind_rows(
  sens_spec_at_cutoff(
    lasso_class,
    paste0("LASSO (p >= ", round(lasso_threshold, 3), ")")
  ),
  sens_spec_at_cutoff(
    rf_class,
    paste0("Random forest (p >= ", round(rf_threshold, 3), ")")
  ),
  sens_spec_at_cutoff(
    xgb_class,
    paste0("XGBoost (p >= ", round(xgb_threshold, 3), ")")
  ),
  sens_spec_at_cutoff(ipssr_class, "IPSS-R (score >= 3.5)"),
  sens_spec_at_cutoff(ipssm_class, "IPSS-M (Moderate-High+)")
) |>
  pivot_wider(names_from = .metric, values_from = .estimate)

print(cutoff_table)

# 3. Brier score (LASSO/RF/XGBoost native, IPSS-R/IPSS-M recalibrated) ----

brier_table <- bind_rows(
  brier_class(comparison_data, outcome, lasso_prob) |> mutate(model = "LASSO"),
  brier_class(comparison_data, outcome, rf_prob) |>
    mutate(model = "Random forest"),
  brier_class(comparison_data, outcome, xgb_prob) |> mutate(model = "XGBoost"),
  brier_class(comparison_data, outcome, ipssr_recal_prob) |>
    mutate(model = "IPSS-R (recalibrated)"),
  brier_class(comparison_data, outcome, ipssm_recal_prob) |>
    mutate(model = "IPSS-M (recalibrated)")
) |>
  select(model, brier = .estimate)

print(brier_table)

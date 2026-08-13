# 1,000-resample nonparametric bootstrap of the complete-case test set

library(tidymodels)

comparison_data <- readr::read_tsv(
  here::here("data", "processed", "comparison_data.tsv"),
  show_col_types = FALSE
) |>
  mutate(
    across(
      c(outcome, lasso_class, rf_class, xgb_class, ipssr_class, ipssm_class),
      ~ factor(.x, levels = c("transform", "no_transform"))
    )
  )

set.seed(209)
boot_splits <- bootstraps(comparison_data, times = 1000)

calib_metrics <- function(d, prob_col, model_name) {
  tibble(
    model = model_name,
    metric = "brier",
    value = brier_class(d, outcome, {{ prob_col }})$.estimate
  )
}

boot_metrics <- function(split) {
  d <- analysis(split)
  bind_rows(
    tibble(
      model = "LASSO",
      metric = "auc",
      value = roc_auc(d, outcome, lasso_prob)$.estimate
    ),
    tibble(
      model = "LASSO",
      metric = "sens",
      value = sens(d, outcome, lasso_class)$.estimate
    ),
    tibble(
      model = "LASSO",
      metric = "spec",
      value = spec(d, outcome, lasso_class)$.estimate
    ),
    tibble(
      model = "Random forest",
      metric = "auc",
      value = roc_auc(d, outcome, rf_prob)$.estimate
    ),
    tibble(
      model = "Random forest",
      metric = "sens",
      value = sens(d, outcome, rf_class)$.estimate
    ),
    tibble(
      model = "Random forest",
      metric = "spec",
      value = spec(d, outcome, rf_class)$.estimate
    ),
    tibble(
      model = "XGBoost",
      metric = "auc",
      value = roc_auc(d, outcome, xgb_prob)$.estimate
    ),
    tibble(
      model = "XGBoost",
      metric = "sens",
      value = sens(d, outcome, xgb_class)$.estimate
    ),
    tibble(
      model = "XGBoost",
      metric = "spec",
      value = spec(d, outcome, xgb_class)$.estimate
    ),
    tibble(
      model = "IPSS-R",
      metric = "auc",
      value = roc_auc(d, outcome, IPSSR_SCORE)$.estimate
    ),
    tibble(
      model = "IPSS-R",
      metric = "sens",
      value = sens(d, outcome, ipssr_class)$.estimate
    ),
    tibble(
      model = "IPSS-R",
      metric = "spec",
      value = spec(d, outcome, ipssr_class)$.estimate
    ),
    tibble(
      model = "IPSS-M",
      metric = "auc",
      value = roc_auc(d, outcome, IPSSM_SCORE)$.estimate
    ),
    tibble(
      model = "IPSS-M",
      metric = "sens",
      value = sens(d, outcome, ipssm_class)$.estimate
    ),
    tibble(
      model = "IPSS-M",
      metric = "spec",
      value = spec(d, outcome, ipssm_class)$.estimate
    ),
    calib_metrics(d, lasso_prob, "LASSO"),
    calib_metrics(d, rf_prob, "Random forest"),
    calib_metrics(d, xgb_prob, "XGBoost"),
    calib_metrics(d, ipssr_recal_prob, "IPSS-R"),
    calib_metrics(d, ipssm_recal_prob, "IPSS-M")
  )
}

boot_results <- map(boot_splits$splits, boot_metrics) |> list_rbind()

ci_bounds <- boot_results |>
  group_by(model, metric) |>
  summarise(
    ci_low = quantile(value, 0.025),
    ci_high = quantile(value, 0.975),
    .groups = "drop"
  )

print(ci_bounds, n = Inf)

readr::write_tsv(
  ci_bounds,
  here::here("data", "processed", "bootstrap_ci.tsv")
)

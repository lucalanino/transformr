# Summary table
library(tidymodels)
library(gt)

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

# AUC, sensitivity, specificity ----

model_metrics <- function(prob_col, class_col, model_name) {
  tibble(
    model = model_name,
    auc = roc_auc(comparison_data, outcome, {{ prob_col }})$.estimate,
    sens = sens(comparison_data, outcome, {{ class_col }})$.estimate,
    spec = spec(comparison_data, outcome, {{ class_col }})$.estimate
  )
}

metrics_table <- bind_rows(
  model_metrics(lasso_prob, lasso_class, "LASSO"),
  model_metrics(rf_prob, rf_class, "Random forest"),
  model_metrics(xgb_prob, xgb_class, "XGBoost"),
  model_metrics(IPSSR_SCORE, ipssr_class, "IPSS-R"),
  model_metrics(IPSSM_SCORE, ipssm_class, "IPSS-M")
)

# Calibration ----

calibration_metrics <- function(prob_col, model_name) {
  tibble(
    model = model_name,
    brier = brier_class(comparison_data, outcome, {{ prob_col }})$.estimate
  )
}

calibration_table <- bind_rows(
  calibration_metrics(lasso_prob, "LASSO"),
  calibration_metrics(rf_prob, "Random forest"),
  calibration_metrics(xgb_prob, "XGBoost"),
  calibration_metrics(ipssr_recal_prob, "IPSS-R"),
  calibration_metrics(ipssm_recal_prob, "IPSS-M")
)

# Combine with bootstrap CIs and format ----

full_table <- metrics_table |>
  left_join(calibration_table, by = "model")

print(full_table)

ci_bounds <- readr::read_tsv(
  here::here("data", "processed", "bootstrap_ci.tsv"),
  show_col_types = FALSE
) |>
  pivot_wider(
    names_from = metric,
    values_from = c(ci_low, ci_high),
    names_glue = "{metric}_{.value}"
  )

fmt_ci <- function(estimate, lo, hi) {
  if_else(
    is.na(estimate) | is.na(lo),
    NA_character_,
    sprintf("%.3f (%.3f-%.3f)", estimate, lo, hi)
  )
}

model_order <- c("LASSO", "Random forest", "XGBoost", "IPSS-R", "IPSS-M")
model_labels <- c(
  "LASSO",
  "Random forest",
  "XGBoost",
  "IPSS-R (score ≥ 3.5)",
  "IPSS-M (Moderate-High+)"
)

recal_labels <- model_labels[model_order %in% c("IPSS-R", "IPSS-M")]

display_table <- full_table |>
  left_join(ci_bounds, by = "model") |>
  mutate(
    model = factor(
      model_labels[match(model, model_order)],
      levels = model_labels
    ),
    auc = fmt_ci(auc, auc_ci_low, auc_ci_high),
    sens = fmt_ci(sens, sens_ci_low, sens_ci_high),
    spec = fmt_ci(spec, spec_ci_low, spec_ci_high),
    brier = fmt_ci(brier, brier_ci_low, brier_ci_high)
  ) |>
  arrange(model) |>
  select(model, auc, sens, spec, brier)

comparison_gt <- display_table |>
  gt(rowname_col = "model") |>
  sub_missing(columns = brier, missing_text = "—") |>
  cols_label(
    auc = "AUC",
    sens = "Sensitivity",
    spec = "Specificity",
    brier = "Brier score"
  ) |>
  tab_header(
    title = "Test-set performance: LASSO/RF/XGBoost vs. IPSS-R/IPSS-M",
    subtitle = paste0(
      "N = ",
      nrow(comparison_data),
      " (complete-case test set); 95% bootstrap CIs, 1,000 resamples"
    )
  ) |>
  tab_footnote(
    footnote = "LASSO/RF/XGBoost: CV-selected threshold (target sensitivity ≥ 0.90). IPSS-R/IPSS-M: clinical cutoffs.",
    locations = cells_column_labels(columns = c(sens, spec))
  ) |>
  tab_footnote(
    footnote = "Mean squared error of predicted probability vs. outcome; lower is better (0 = perfect, 0.25 = uninformative coin flip at p = 0.5).",
    locations = cells_column_labels(columns = brier)
  ) |>
  tab_footnote(
    footnote = "IPSS-R/IPSS-M scores aren't on a 0–1 probability scale, so these values use a logistic recalibration of the raw score.",
    locations = cells_body(columns = brier, rows = model %in% recal_labels)
  )

comparison_gt

# Export ----

comparison_gt_export <- comparison_gt |>
  opt_table_font(font = "Arial", weight = "normal") |>
  tab_options(
    table.font.weight = "normal",
    heading.title.font.weight = "normal",
    heading.subtitle.font.weight = "normal",
    column_labels.font.weight = "normal",
    row_group.font.weight = "normal",
    stub.font.weight = "normal",
    stub_row_group.font.weight = "normal"
  )

png_width_px <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  readBin(con, "raw", n = 16)
  readBin(con, "integer", n = 1, size = 4, endian = "big")
}

probe_png <- tempfile(fileext = ".png")
gtsave(comparison_gt_export, probe_png, vwidth = 2000, zoom = 1, expand = 0)

gtsave(
  comparison_gt_export,
  here::here("figures", "comparison_table.png"),
  vwidth = 2000,
  zoom = (8 * 300) / png_width_px(probe_png),
  expand = 0
)

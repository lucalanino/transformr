# ROC curves for LASSO, random forest, XGBoost, IPSS-R, and IPSS-M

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

auc_label <- function(data, prob_col, name) {
  auc <- roc_auc(data, outcome, {{ prob_col }})$.estimate
  paste0(name, " (AUC ", sprintf("%.2f", auc), ")")
}

model_labels <- c(
  lasso = auc_label(comparison_data, lasso_prob, "LASSO"),
  rf = auc_label(comparison_data, rf_prob, "Random forest"),
  xgb = auc_label(comparison_data, xgb_prob, "XGBoost"),
  ipssr = auc_label(comparison_data, IPSSR_SCORE, "IPSS-R"),
  ipssm = auc_label(comparison_data, IPSSM_SCORE, "IPSS-M")
)

roc_data <- bind_rows(
  roc_curve(comparison_data, outcome, lasso_prob) |>
    mutate(model = model_labels["lasso"]),
  roc_curve(comparison_data, outcome, rf_prob) |>
    mutate(model = model_labels["rf"]),
  roc_curve(comparison_data, outcome, xgb_prob) |>
    mutate(model = model_labels["xgb"]),
  roc_curve(comparison_data, outcome, IPSSR_SCORE) |>
    mutate(model = model_labels["ipssr"]),
  roc_curve(comparison_data, outcome, IPSSM_SCORE) |>
    mutate(model = model_labels["ipssm"])
)

cutoff_fpr <- function(pred_class_col, model_name) {
  spec_val <- spec(comparison_data, outcome, {{ pred_class_col }})$.estimate
  tibble(model = model_name, fpr = 1 - spec_val)
}

cutoff_lines <- bind_rows(
  cutoff_fpr(lasso_class, model_labels["lasso"]),
  cutoff_fpr(rf_class, model_labels["rf"]),
  cutoff_fpr(xgb_class, model_labels["xgb"]),
  cutoff_fpr(ipssr_class, model_labels["ipssr"]),
  cutoff_fpr(ipssm_class, model_labels["ipssm"])
)

roc_data <- roc_data |> mutate(model = factor(model, levels = model_labels))
cutoff_lines <- cutoff_lines |>
  mutate(model = factor(model, levels = model_labels))

palette <- c(
  lasso = "#1B9E77",
  rf = "#D95F02",
  xgb = "#7570B3",
  ipssr = "#E7298A",
  ipssm = "#66A61E"
)
names(palette) <- model_labels[names(palette)]

roc_plot <- ggplot(
  roc_data,
  aes(x = 1 - specificity, y = sensitivity, color = model)
) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
  geom_line(linewidth = 0.9) +
  geom_vline(
    data = cutoff_lines,
    aes(xintercept = fpr, color = model),
    linetype = "dotted",
    linewidth = 0.7,
    show.legend = FALSE
  ) +
  coord_equal() +
  scale_color_manual(values = palette) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(
    x = "1 - Specificity (false positive rate)",
    y = "Sensitivity (true positive rate)",
    color = NULL
  ) +
  theme_minimal(base_size = 16, base_family = "Arial") +
  theme(
    legend.position = "bottom",
    text = element_text(color = "black"),
    axis.text = element_text(color = "black")
  )

ggsave(
  here::here("figures", "roc_comparison.png"),
  roc_plot,
  width = 8,
  height = 8,
  dpi = 300
)

print(model_labels)

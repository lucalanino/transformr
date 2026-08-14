# Face-validity check for the early-transplant patients held out of training

library(tidymodels)

source(here::here("scripts", "04_prep_split.R"))

lasso_saved <- readRDS(here::here("models", "lasso_fit.rds"))
rf_saved <- readRDS(here::here("models", "rf_fit.rds"))
xgb_saved <- readRDS(here::here("models", "xgb_fit.rds"))

lasso_wf <- extract_workflow(lasso_saved$fit)
rf_wf <- extract_workflow(rf_saved$fit)
xgb_wf <- extract_workflow(xgb_saved$fit)

clinical <- readr::read_tsv(
  here::here("data", "raw", "df_clinical.tsv"),
  na = "NA",
  show_col_types = FALSE
) |>
  select(ID, IPSSR_SCORE, IPSSM_SCORE)

hsct_data <- analysis_df |>
  filter(early_hsct_no_transform) |>
  mutate(
    outcome = factor(outcome, levels = c("transform", "no_transform")),
    across(c(sex, mds_type, who_2016, cyto_ipssr, complex_karyotype), as.factor)
  )

hsct_preds <- hsct_data |>
  mutate(
    lasso_prob = predict(
      lasso_wf,
      new_data = hsct_data,
      type = "prob"
    )$.pred_transform,
    rf_prob = predict(
      rf_wf,
      new_data = hsct_data,
      type = "prob"
    )$.pred_transform,
    xgb_prob = predict(
      xgb_wf,
      new_data = hsct_data,
      type = "prob"
    )$.pred_transform
  ) |>
  select(ID, lasso_prob, rf_prob, xgb_prob) |>
  left_join(clinical, by = "ID") |>
  filter(!is.na(IPSSR_SCORE), !is.na(IPSSM_SCORE))

test_no_transform_data <- testing(split) |>
  filter(outcome == "no_transform")

test_no_transform <- test_no_transform_data |>
  mutate(
    lasso_prob = predict(
      lasso_wf,
      new_data = test_no_transform_data,
      type = "prob"
    )$.pred_transform,
    rf_prob = predict(
      rf_wf,
      new_data = test_no_transform_data,
      type = "prob"
    )$.pred_transform,
    xgb_prob = predict(
      xgb_wf,
      new_data = test_no_transform_data,
      type = "prob"
    )$.pred_transform
  ) |>
  select(ID, lasso_prob, rf_prob, xgb_prob) |>
  left_join(clinical, by = "ID") |>
  filter(!is.na(IPSSR_SCORE), !is.na(IPSSM_SCORE))


# 1. Distribution comparison ----

summary_table <- bind_rows(
  hsct_preds |> mutate(group = "Early HSCT, no transformation"),
  test_no_transform |> mutate(group = "Ordinary no-transformation (test set)")
) |>
  group_by(group) |>
  summarise(
    n = n(),
    lasso_median = median(lasso_prob),
    lasso_mean = mean(lasso_prob),
    rf_median = median(rf_prob),
    rf_mean = mean(rf_prob),
    xgb_median = median(xgb_prob),
    xgb_mean = mean(xgb_prob),
    ipssr_median = median(IPSSR_SCORE),
    ipssr_mean = mean(IPSSR_SCORE),
    ipssm_median = median(IPSSM_SCORE),
    ipssm_mean = mean(IPSSM_SCORE),
    .groups = "drop"
  )

print(summary_table)

wilcox_test <- function(col_name) {
  wilcox.test(
    hsct_preds[[col_name]],
    test_no_transform[[col_name]],
    alternative = "greater"
  )$p.value
}

p_values <- c(
  LASSO = wilcox_test("lasso_prob"),
  `Random forest` = wilcox_test("rf_prob"),
  XGBoost = wilcox_test("xgb_prob"),
  `IPSS-R` = wilcox_test("IPSSR_SCORE"),
  `IPSS-M` = wilcox_test("IPSSM_SCORE")
)

flag_rate <- hsct_preds |>
  summarise(
    n = n(),
    pct_flagged_lasso = mean(lasso_prob >= lasso_saved$threshold),
    pct_flagged_rf = mean(rf_prob >= rf_saved$threshold),
    pct_flagged_xgb = mean(xgb_prob >= xgb_saved$threshold),
    pct_flagged_ipssr = mean(IPSSR_SCORE >= 3.5),
    pct_flagged_ipssm = mean(IPSSM_SCORE > 0)
  )

print(flag_rate)

plot_data <- bind_rows(
  hsct_preds |>
    mutate(
      .keep = "none",
      group = "Early HSCT, no transformation",
      lasso_prob,
      rf_prob,
      xgb_prob
    ),
  test_no_transform |>
    mutate(
      .keep = "none",
      group = "Ordinary no-transformation (test set)",
      lasso_prob,
      rf_prob,
      xgb_prob
    )
) |>
  pivot_longer(
    c(lasso_prob, rf_prob, xgb_prob),
    names_to = "model",
    values_to = "value"
  ) |>
  mutate(
    model = recode(
      model,
      lasso_prob = "LASSO",
      rf_prob = "Random forest",
      xgb_prob = "XGBoost"
    )
  )

threshold_lines <- tibble(
  model = c("LASSO", "Random forest", "XGBoost"),
  threshold = c(lasso_saved$threshold, rf_saved$threshold, xgb_saved$threshold)
)

hsct_plot <- ggplot(plot_data, aes(x = value, fill = group)) +
  geom_density(alpha = 0.5) +
  geom_vline(
    data = threshold_lines,
    aes(xintercept = threshold),
    linetype = "dotted"
  ) +
  facet_wrap(~model) +
  scale_fill_manual(values = c("#D95F02", "#7570B3")) +
  labs(
    x = "Predicted 2-year transformation probability",
    y = "Density",
    fill = NULL
  ) +
  theme_minimal(base_size = 16, base_family = "Arial") +
  theme(
    legend.position = "bottom",
    text = element_text(color = "black"),
    axis.text = element_text(color = "black")
  )

ggsave(
  here::here("figures", "hsct_face_validity.png"),
  hsct_plot,
  width = 8,
  height = 8,
  dpi = 300
)

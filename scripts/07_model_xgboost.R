# Gradient boosted trees (xgboost)

library(tidymodels)

source(here::here("scripts", "04_prep_split.R"))

xgb_recipe <- recipe(outcome ~ ., data = training(split)) |>
  update_role(ID, new_role = "id") |>
  step_impute_median(all_numeric_predictors()) |>
  step_dummy(all_nominal_predictors()) |>
  step_zv(all_predictors())

# nthread = 1 for reproducibility
xgb_spec <- boost_tree(
  trees = tune(),
  tree_depth = tune(),
  learn_rate = tune(),
  min_n = tune()
) |>
  set_engine("xgboost", nthread = 1) |>
  set_mode("classification")

xgb_wf <- workflow() |>
  add_recipe(xgb_recipe) |>
  add_model(xgb_spec)

set.seed(209)
xgb_grid <- grid_space_filling(
  trees(range = c(100, 1000)),
  tree_depth(range = c(1, 10)),
  learn_rate(range = c(-3, -0.5)),
  min_n(range = c(2, 40)),
  size = 30,
  type = "latin_hypercube"
)

xgb_tune <- tune_grid(
  xgb_wf,
  resamples = cv_folds,
  grid = xgb_grid,
  metrics = metric_set(roc_auc),
  control = control_grid(save_pred = TRUE)
)

xgb_color <- "#7570B3"

xgb_tuning_plot <- collect_metrics(xgb_tune) |>
  mutate(learn_rate = log10(learn_rate)) |>
  select(trees, tree_depth, learn_rate, min_n, mean) |>
  pivot_longer(
    c(trees, tree_depth, learn_rate, min_n),
    names_to = "hyperparameter",
    values_to = "value"
  ) |>
  mutate(
    hyperparameter = recode(
      hyperparameter,
      trees = "Trees",
      tree_depth = "Tree depth",
      learn_rate = "Learning rate (log10)",
      min_n = "Minimum node size"
    )
  ) |>
  ggplot(aes(value, mean)) +
  geom_point(color = xgb_color, size = 2.6, alpha = 0.85) +
  facet_wrap(~hyperparameter, scales = "free_x") +
  labs(x = NULL, y = "CV ROC-AUC") +
  theme_minimal(base_size = 16, base_family = "Arial") +
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(color = "black")
  )

ggsave(
  here::here("figures", "xgb_tuning_grid.png"),
  xgb_tuning_plot,
  width = 8,
  height = 8,
  dpi = 300
)

best_xgb <- select_best(xgb_tune, metric = "roc_auc")
xgb_final_wf <- finalize_workflow(xgb_wf, best_xgb)

# decision threshold from the CV out-of-fold predictions
xgb_oof <- collect_predictions(xgb_tune, parameters = best_xgb)
xgb_threshold <- choose_threshold(xgb_oof, .pred_transform, target_sens = 0.90)

xgb_fit <- last_fit(
  xgb_final_wf,
  split,
  metrics = metric_set(roc_auc, accuracy, sens, spec)
)

collect_metrics(xgb_fit)
collect_predictions(xgb_fit)

# variable importance (gain-based)
xgboost::xgb.importance(model = extract_fit_engine(xgb_fit)) |>
  as_tibble() |>
  arrange(desc(Gain))

# test-set sensitivity/specificity at the CV-selected threshold
xgb_test_at_threshold <- collect_predictions(xgb_fit) |>
  mutate(
    .pred_class_thresh = factor(
      if_else(.pred_transform >= xgb_threshold, "transform", "no_transform"),
      levels = c("transform", "no_transform")
    )
  )

bind_rows(
  sens(xgb_test_at_threshold, outcome, .pred_class_thresh),
  spec(xgb_test_at_threshold, outcome, .pred_class_thresh)
)

saveRDS(
  list(fit = xgb_fit, threshold = xgb_threshold),
  here::here("models", "xgb_fit.rds")
)

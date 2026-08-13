# LASSO logistic regression

library(tidymodels)

source(here::here("scripts", "04_prep_split.R"))

lasso_recipe <- recipe(outcome ~ ., data = training(split)) |>
  update_role(ID, new_role = "id") |>
  step_impute_median(all_numeric_predictors()) |>
  step_dummy(all_nominal_predictors()) |>
  step_zv(all_predictors()) |>
  step_normalize(all_numeric_predictors())

lasso_spec <- logistic_reg(penalty = tune(), mixture = 1) |>
  set_engine("glmnet")

lasso_wf <- workflow() |>
  add_recipe(lasso_recipe) |>
  add_model(lasso_spec)

penalty_grid <- grid_regular(penalty(range = c(-4, -0.5)), levels = 30)

lasso_tune <- tune_grid(
  lasso_wf,
  resamples = cv_folds,
  grid = penalty_grid,
  metrics = metric_set(roc_auc),
  control = control_grid(save_pred = TRUE)
)

best_penalty <- select_by_one_std_err(
  lasso_tune,
  metric = "roc_auc",
  desc(penalty)
)
lasso_final_wf <- finalize_workflow(lasso_wf, best_penalty)

# decision threshold from the CV out-of-fold predictions
lasso_oof <- collect_predictions(lasso_tune, parameters = best_penalty)
lasso_threshold <- choose_threshold(
  lasso_oof,
  .pred_transform,
  target_sens = 0.90
)

lasso_fit <- last_fit(
  lasso_final_wf,
  split,
  metrics = metric_set(roc_auc, accuracy, sens, spec)
)

collect_metrics(lasso_fit)
collect_predictions(lasso_fit)

# nonzero coefficients at the selected penalty
tidy(extract_fit_parsnip(lasso_fit)) |>
  filter(estimate != 0) |>
  mutate(estimate = -estimate) |>
  arrange(desc(abs(estimate)))

# test-set sensitivity/specificity at the CV-selected threshold
lasso_test_at_threshold <- collect_predictions(lasso_fit) |>
  mutate(
    .pred_class_thresh = factor(
      if_else(.pred_transform >= lasso_threshold, "transform", "no_transform"),
      levels = c("transform", "no_transform")
    )
  )

bind_rows(
  sens(lasso_test_at_threshold, outcome, .pred_class_thresh),
  spec(lasso_test_at_threshold, outcome, .pred_class_thresh)
)

saveRDS(
  list(fit = lasso_fit, threshold = lasso_threshold),
  here::here("models", "lasso_fit.rds")
)

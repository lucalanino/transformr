# Random forest

library(tidymodels)

source(here::here("scripts", "04_prep_split.R"))

rf_recipe <- recipe(outcome ~ ., data = training(split)) |>
  update_role(ID, new_role = "id") |>
  step_impute_median(all_numeric_predictors())

rf_spec <- rand_forest(trees = 500, mtry = tune(), min_n = tune()) |>
  set_engine("randomForest") |>
  set_mode("classification")

rf_wf <- workflow() |>
  add_recipe(rf_recipe) |>
  add_model(rf_spec)

rf_oob_check_data <- rf_recipe |>
  prep(training(split)) |>
  bake(new_data = NULL) |>
  select(-ID)

rf_oob_fit <- randomForest::randomForest(
  outcome ~ .,
  data = rf_oob_check_data,
  ntree = 1000
)

rf_color <- "#D95F02"

rf_oob_plot <- tibble(
  trees = seq_len(nrow(rf_oob_fit$err.rate)),
  oob_error = rf_oob_fit$err.rate[, "OOB"]
) |>
  ggplot(aes(trees, oob_error)) +
  geom_line(color = rf_color, linewidth = 0.9) +
  geom_vline(xintercept = 500, linetype = "dotted", color = "grey40") +
  annotate(
    "text",
    x = 520,
    y = max(rf_oob_fit$err.rate[, "OOB"]),
    label = "500 trees (final model)",
    hjust = 0,
    vjust = 1,
    size = 4.5,
    family = "Arial",
    color = "grey30"
  ) +
  labs(x = "Number of trees", y = "OOB error rate") +
  theme_minimal(base_size = 16, base_family = "Arial") +
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(color = "black")
  )

ggsave(
  here::here("figures", "rf_oob_error.png"),
  rf_oob_plot,
  width = 8,
  height = 8,
  dpi = 300
)

n_predictors <- ncol(training(split)) - 2 # minus ID and outcome
rf_grid <- grid_regular(
  mtry(range = c(2, floor(sqrt(n_predictors)) * 2)),
  min_n(range = c(2, 20)),
  levels = 5
)

rf_tune <- tune_grid(
  rf_wf,
  resamples = cv_folds,
  grid = rf_grid,
  metrics = metric_set(roc_auc),
  control = control_grid(save_pred = TRUE)
)

best_rf <- select_best(rf_tune, metric = "roc_auc")
rf_final_wf <- finalize_workflow(rf_wf, best_rf)

# decision threshold from the CV out-of-fold predictions
rf_oof <- collect_predictions(rf_tune, parameters = best_rf)
rf_threshold <- choose_threshold(rf_oof, .pred_transform, target_sens = 0.90)

rf_fit <- last_fit(
  rf_final_wf,
  split,
  metrics = metric_set(roc_auc, accuracy, sens, spec)
)

collect_metrics(rf_fit)
collect_predictions(rf_fit)

# variable importance (Gini)
randomForest::importance(extract_fit_engine(rf_fit)) |>
  tibble::as_tibble(rownames = "term") |>
  arrange(desc(MeanDecreaseGini))

# test-set sensitivity/specificity at the CV-selected threshold
rf_test_at_threshold <- collect_predictions(rf_fit) |>
  mutate(
    .pred_class_thresh = factor(
      if_else(.pred_transform >= rf_threshold, "transform", "no_transform"),
      levels = c("transform", "no_transform")
    )
  )

bind_rows(
  sens(rf_test_at_threshold, outcome, .pred_class_thresh),
  spec(rf_test_at_threshold, outcome, .pred_class_thresh)
)

saveRDS(
  list(fit = rf_fit, threshold = rf_threshold),
  here::here("models", "rf_fit.rds")
)

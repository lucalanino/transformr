# Calibration check for LASSO, RF, and XGBoost
library(tidymodels)
library(probably)
library(patchwork)

source(here::here("scripts", "04_prep_split.R"))

lasso_saved <- readRDS(here::here("models", "lasso_fit.rds"))
rf_saved <- readRDS(here::here("models", "rf_fit.rds"))
xgb_saved <- readRDS(here::here("models", "xgb_fit.rds"))

calibration_data <- bind_rows(
  collect_predictions(lasso_saved$fit) |>
    mutate(
      .keep = "none",
      model = "LASSO",
      outcome,
      pred = .pred_transform,
      threshold = lasso_saved$threshold
    ),
  collect_predictions(rf_saved$fit) |>
    mutate(
      .keep = "none",
      model = "Random forest",
      outcome,
      pred = .pred_transform,
      threshold = rf_saved$threshold
    ),
  collect_predictions(xgb_saved$fit) |>
    mutate(
      .keep = "none",
      model = "XGBoost",
      outcome,
      pred = .pred_transform,
      threshold = xgb_saved$threshold
    )
) |>
  mutate(event = as.integer(outcome == "transform"))

# Smoothed reliability curve
probably_data <- calibration_data |>
  mutate(.keep = "none", model, outcome, .pred_transform = pred)

model_thresholds <- calibration_data |>
  distinct(model, threshold) |>
  tibble::deframe()

model_colors <- c(
  LASSO = "#1B9E77",
  `Random forest` = "#D95F02",
  XGBoost = "#7570B3"
)

patch_color <- function(p, colour) {
  for (i in seq_along(p$layers)) {
    geom <- p$layers[[i]]$geom
    if (inherits(geom, "GeomAbline")) {
      next
    }
    is_ribbon <- inherits(geom, "GeomRibbon")
    default_aes_names <- names(geom$default_aes)
    if ("colour" %in% default_aes_names && !is_ribbon) {
      p$layers[[i]]$aes_params$colour <- colour
    }
    if ("fill" %in% default_aes_names) {
      p$layers[[i]]$aes_params$fill <- colour
    }
    if (is_ribbon) {
      p$layers[[i]]$aes_params$alpha <- 0.15
    }
  }
  p
}

model_plots <- map(names(model_colors), function(m) {
  cal_plot_logistic(
    filter(probably_data, model == m),
    truth = outcome,
    estimate = .pred_transform,
    include_rug = TRUE
  ) |>
    patch_color(model_colors[[m]]) +
    geom_vline(
      xintercept = model_thresholds[[m]],
      color = model_colors[[m]],
      linetype = "dotted"
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(title = m) +
    theme_minimal(base_size = 13, base_family = "Arial") +
    theme(
      text = element_text(color = "black"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(color = "black", size = 11)
    )
})

calibration_plot <- wrap_plots(model_plots, ncol = 2)

ggsave(
  here::here("figures", "calibration_comparison.png"),
  calibration_plot,
  width = 8,
  height = 8,
  dpi = 300
)

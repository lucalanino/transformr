# Cohort derivation flow diagram

library(tidyverse)
library(grid)

counts <- read_tsv(
  here::here("data", "processed", "cohort_flow_counts.tsv"),
  show_col_types = FALSE
) |>
  deframe()

# split object for the train/test box counts below
source(here::here("scripts", "04_prep_split.R"))

train_df <- training(split)
test_df <- testing(split)
train_n <- nrow(train_df)
train_events <- sum(train_df$outcome == "transform")
test_n <- nrow(test_df)
test_events <- sum(test_df$outcome == "transform")

fmt <- function(n) format(n, big.mark = ",")

png(
  here::here("figures", "cohort_flow.png"),
  width = 2400,
  height = 2400,
  res = 300
)
grid.newpage()

box <- function(x, y, w, h, label, fill = "grey95", fontsize = 13) {
  grid.roundrect(
    x = x,
    y = y,
    width = w,
    height = h,
    r = unit(0.06, "snpc"),
    gp = gpar(fill = fill, col = "grey30", lwd = 1.2)
  )
  grid.text(
    label,
    x = x,
    y = y,
    gp = gpar(
      fontsize = fontsize,
      lineheight = 0.95,
      fontfamily = "Arial",
      col = "black"
    )
  )
}

checkpoint_fill <- "grey90"
excluded_fill <- "#F1948A"
kept_fill <- "#AED6F1"
kept_final_fill <- "#5DADE2"
sanity_check_fill <- "#F9E79F"
train_fill <- "#A9DFBF"
test_fill <- "#D7BDE2"

arrow_down <- function(x, y0, y1) {
  grid.lines(
    x = unit(c(x, x), "npc"),
    y = unit(c(y0, y1), "npc"),
    arrow = arrow(length = unit(0.02, "npc"), type = "closed"),
    gp = gpar(fill = "grey30", col = "grey30", lwd = 1.2)
  )
}

elbow_right <- function(x0, y0, x1, y1) {
  grid.lines(
    x = unit(c(x0, x1, x1), "npc"),
    y = unit(c(y0, y0, y1), "npc"),
    arrow = arrow(length = unit(0.02, "npc"), type = "closed"),
    gp = gpar(fill = "grey30", col = "grey30", lwd = 1.2)
  )
}

# main column x
xc <- 0.34

# Step 1
box(
  xc,
  0.93,
  0.46,
  0.09,
  paste0("WHO-2016 MDS diagnosis\nN = ", fmt(counts["who_2016_diagnosis"])),
  fill = checkpoint_fill
)

arrow_down(xc, 0.885, 0.79)
elbow_right(xc, 0.84, 0.62, 0.84)
box(
  0.80,
  0.83,
  0.36,
  0.13,
  paste0(
    "Excluded, N = ",
    fmt(
      counts["missing_amlt_data"] +
        counts["censored_no_event"] +
        counts["missing_baseline_scores"]
    ),
    "\n",
    "Missing AMLt data: ",
    fmt(counts["missing_amlt_data"]),
    "\n",
    "Censored <2yr, AML-free: ",
    fmt(counts["censored_no_event"]),
    "\n",
    "Missing IPSS-R/IPSS-M: ",
    fmt(counts["missing_baseline_scores"])
  ),
  fill = excluded_fill,
  fontsize = 12
)

# Step 2
box(
  xc,
  0.74,
  0.46,
  0.09,
  paste0("Analyzable cohort\nN = ", fmt(counts["analyzable_cohort"])),
  fill = checkpoint_fill
)

# rows below "Analyzable cohort" are evenly spaced (gap = 0.063) so the
# added train/test row isn't cramped against the row above or the canvas edge
step3_y <- 0.587
step4_y <- 0.429
model_y <- 0.261
split_y <- 0.103

# Step 3: split into event / no-event
box(
  0.16,
  step3_y,
  0.30,
  0.09,
  paste0("AML transformation ≤ 2 yr\n(event), n = ", fmt(counts["event"])),
  fill = kept_fill
)
box(
  0.52,
  step3_y,
  0.30,
  0.09,
  paste0("AML-free ≥ 2 yr\n(no event), n = ", fmt(counts["no_event"])),
  fill = checkpoint_fill
)

# connector from analyzable box down then split left/right
grid.lines(
  x = unit(c(xc, xc), "npc"),
  y = unit(c(0.695, 0.665), "npc"),
  gp = gpar(col = "grey30", lwd = 1.2)
)
grid.lines(
  x = unit(c(0.16, 0.52), "npc"),
  y = unit(c(0.665, 0.665), "npc"),
  gp = gpar(col = "grey30", lwd = 1.2)
)
arrow_down(0.16, 0.665, 0.632)
arrow_down(0.52, 0.665, 0.632)

# Step 4: split no-event group further
box(
  0.34,
  step4_y,
  0.30,
  0.10,
  paste0(
    "Held out: early HSCT,\nno transformation\n(face-validity check), n = ",
    fmt(counts["held_out_early_hsct"])
  ),
  fill = sanity_check_fill
)
box(
  0.70,
  step4_y,
  0.30,
  0.10,
  paste0("Training negatives\nn = ", fmt(counts["training_negatives"])),
  fill = kept_fill
)

grid.lines(
  x = unit(c(0.52, 0.52), "npc"),
  y = unit(c(0.542, 0.512), "npc"),
  gp = gpar(col = "grey30", lwd = 1.2)
)
grid.lines(
  x = unit(c(0.34, 0.70), "npc"),
  y = unit(c(0.512, 0.512), "npc"),
  gp = gpar(col = "grey30", lwd = 1.2)
)
arrow_down(0.34, 0.512, 0.479)
arrow_down(0.70, 0.512, 0.479)

# modeling cohort checkpoint, before the stratified train/test split
box(
  0.34,
  model_y,
  0.66,
  0.11,
  paste0(
    "Modeling cohort\nn = ",
    fmt(counts["training_set"]),
    " (",
    fmt(counts["event"]),
    " events, ",
    fmt(counts["training_negatives"]),
    " negatives)"
  ),
  fill = kept_final_fill
)

arrow_down(0.16, 0.542, 0.316)

grid.lines(
  x = unit(c(0.70, 0.70), "npc"),
  y = unit(c(0.379, 0.349), "npc"),
  gp = gpar(col = "grey30", lwd = 1.2)
)
grid.lines(
  x = unit(c(0.70, 0.52), "npc"),
  y = unit(c(0.349, 0.349), "npc"),
  gp = gpar(col = "grey30", lwd = 1.2)
)
arrow_down(0.52, 0.349, 0.316)

# stratified 80/20 split into training and test sets
grid.lines(
  x = unit(c(0.34, 0.34), "npc"),
  y = unit(c(0.206, 0.176), "npc"),
  gp = gpar(col = "grey30", lwd = 1.2)
)
grid.lines(
  x = unit(c(0.16, 0.52), "npc"),
  y = unit(c(0.176, 0.176), "npc"),
  gp = gpar(col = "grey30", lwd = 1.2)
)
arrow_down(0.16, 0.176, 0.143)
arrow_down(0.52, 0.176, 0.143)

box(
  0.16,
  split_y,
  0.30,
  0.08,
  paste0(
    "Training set\nn = ",
    fmt(train_n),
    " (",
    fmt(train_events),
    " events)"
  ),
  fill = train_fill,
  fontsize = 12
)
box(
  0.52,
  split_y,
  0.30,
  0.08,
  paste0("Test set\nn = ", fmt(test_n), " (", fmt(test_events), " events)"),
  fill = test_fill,
  fontsize = 12
)

dev.off()

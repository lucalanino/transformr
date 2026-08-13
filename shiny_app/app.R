# TransformR: AML transformation risk calculator.
#
# Loads the three tidymodels fits saved by scripts/05-07 and runs one
# patient's data through all three at once. No batch mode -- this is a
# decision-support demo for a single case at a time, not a scoring pipeline.
# IPSS-R/IPSS-M baselines are intentionally not reproduced here: this repo
# has no scoring logic for them, only pre-computed columns from the raw
# registry, which a new patient wouldn't have (see poster for that
# comparison on the historical cohort).

# Setup ----

library(shiny)
library(bslib)
library(tidymodels)
# Never called directly -- parsnip's predict.model_fit() dispatches to these
# by engine name (glmnet/randomForest/xgboost) when it unserializes each
# saved workflow, so they must be installed and loadable even though no code
# here references them. Loading explicitly (rather than leaving it to lazy
# namespace lookup) makes them visible to rsconnect::writeManifest(), which
# only detects library()/require() calls.
library(glmnet)
library(randomForest)
library(xgboost)

# The path is relative rather than here::here()-based: Shiny sets the
# working directory to the app's own directory both locally and once
# deployed to Posit Connect, but here::here()'s project-root heuristics
# aren't reliable inside a Connect bundle.
#
# models/ here is a standalone COPY of the top-level models/ (which is
# what scripts/05-07 actually write into), not a symlink: Posit Connect's
# git-backed deployment extracts content via `git archive` scoped to this
# directory and doesn't dereference symlinks pointing outside it, so a
# symlinked models/ would extract as dangling. See shiny_app/README.md --
# re-copy the three .rds files here whenever the fits are retrained.
#
# Fail fast and clearly if a checkout is missing the model artifacts, rather
# than letting a cryptic error surface later inside server() the first time
# someone clicks Predict.
model_paths <- c(
  lasso = "models/lasso_fit.rds",
  rf = "models/rf_fit.rds",
  xgb = "models/xgb_fit.rds"
)
missing_models <- model_paths[!file.exists(model_paths)]
if (length(missing_models) > 0) {
  stop(
    "Missing model file(s): ",
    paste(missing_models, collapse = ", "),
    ". Run scripts/05-07 first (see CLAUDE.md), then copy them into shiny_app/models/."
  )
}

saved_models <- map(model_paths, readRDS)

# One row per model: workflow + its own CV-selected threshold, so the
# predict/compare logic in the server can iterate this instead of repeating
# per-model code three times.
model_registry <- tibble(
  model_name = c("LASSO logistic regression", "Random forest", "XGBoost"),
  model_id = names(saved_models),
  workflow = map(saved_models, \(x) extract_workflow(x$fit)),
  threshold = map_dbl(saved_models, \(x) x$threshold)
)

# Factor levels for dropdowns are hardcoded rather than read from
# data/processed/analysis_df.tsv at startup: this is the post-transform
# level set scripts/01_build_analysis_data.R produces (fct_relevel(),
# fct_na_value_to_level()), which is what the fitted recipes' step_dummy()
# expects -- not what's in the raw registry file. If scripts/01 ever adds a
# new mds_type/who_2016 category, update these vectors to match.
sex_levels <- c("F", "M")
mds_type_levels <- c("primary", "s_t_MDS", "unknown")
who_2016_levels <- c(
  "MDS-del5q",
  "MDS-EB1",
  "MDS-EB2",
  "MDS-MLD",
  "MDS-RS-MLD",
  "MDS-RS-SLD",
  "MDS-SLD",
  "MDS-SLD/MLD",
  "MDS-U"
)
# Clinical severity order, not alphabetical, is the useful order here.
cyto_ipssr_levels <- c(
  "Very-Good",
  "Good",
  "Int",
  "Poor",
  "Very-Poor",
  "unknown"
)
complex_karyo_levels <- c("non-complex", "complex")

cna_flag_choices <- c(
  "del5q",
  "plus8",
  "delY",
  "del7",
  "del20q",
  "del7q",
  "del12p",
  "del13",
  "del11q",
  "plus21",
  "del17p",
  "del18",
  "del3p",
  "del16q",
  "plus1p",
  "del4q"
)
gene_flag_choices <- c(
  "ASXL1",
  "SF3B1",
  "SRSF2",
  "DNMT3A",
  "RUNX1",
  "STAG2",
  "U2AF1",
  "EZH2",
  "BCOR",
  "CBL",
  "ZRSR2",
  "NRAS",
  "IDH2",
  "CUX1",
  "NF1",
  "SETBP1",
  "DDX41",
  "PHF6",
  "MLL_PTD",
  "IDH1",
  "FLT3_ITD"
)

# Random patient generator ----
# Not a statistical sampler from the training distribution -- a hand-tuned
# generator that respects the handful of biological dependencies a real MDS
# case would have (blast count tracks WHO subtype, splicing-factor genes are
# near-mutually-exclusive, complex karyotype drags in more CNAs and TP53
# hits, etc.), so "Randomize" demos the form with a plausible case instead
# of an internally-contradictory one.
random_patient <- function() {
  age <- round(pmin(pmax(rnorm(1, mean = 71, sd = 10), 20), 95))
  sex <- sample(c("M", "F"), 1, prob = c(0.6, 0.4))
  mds_type <- sample(
    mds_type_levels,
    1,
    prob = c(primary = 0.85, s_t_MDS = 0.10, unknown = 0.05)[mds_type_levels]
  )

  who_2016 <- sample(
    who_2016_levels,
    1,
    prob = c(
      "MDS-del5q" = 0.05,
      "MDS-EB1" = 0.15,
      "MDS-EB2" = 0.15,
      "MDS-MLD" = 0.30,
      "MDS-RS-MLD" = 0.10,
      "MDS-RS-SLD" = 0.05,
      "MDS-SLD" = 0.10,
      "MDS-SLD/MLD" = 0.05,
      "MDS-U" = 0.05
    )[who_2016_levels]
  )
  # Blast count is diagnostic of WHO subtype (that's how the WHO categories
  # are defined), so it must be drawn conditional on who_2016, not
  # independently.
  bm_blast <- round(
    switch(
      who_2016,
      "MDS-EB2" = runif(1, 10, 19.5),
      "MDS-EB1" = runif(1, 5, 10),
      runif(1, 0, 5)
    ),
    1
  )

  # Cytogenetic risk correlates with blast burden in practice (both track
  # underlying disease severity) -- shift the category weights up with
  # blast count rather than sampling independently.
  high_blast <- bm_blast >= 10
  cyto_ipssr <- sample(
    cyto_ipssr_levels[cyto_ipssr_levels != "unknown"],
    1,
    prob = if (high_blast) {
      c(0.05, 0.15, 0.25, 0.35, 0.20)
    } else {
      c(0.25, 0.45, 0.20, 0.08, 0.02)
    }
  )
  poor_cyto <- cyto_ipssr %in% c("Poor", "Very-Poor")

  complex_karyotype <- sample(
    complex_karyo_levels,
    1,
    prob = if (poor_cyto) c(0.35, 0.65) else c(0.93, 0.07)
  )
  is_complex <- complex_karyotype == "complex"

  tp53_locus_abnormal <- sample(
    c(FALSE, TRUE),
    1,
    prob = if (is_complex) c(0.4, 0.6) else c(0.95, 0.05)
  )

  # Complex karyotypes carry multiple CNAs by definition (>=3); a
  # non-complex case gets at most one incidental abnormality, and del17p is
  # linked to the TP53 locus flag above rather than drawn independently.
  cna_flags <- if (is_complex) {
    sample(cna_flag_choices, size = sample(3:6, 1))
  } else {
    sample(cna_flag_choices, size = rbinom(1, 1, 0.15))
  }
  if (tp53_locus_abnormal && !("del17p" %in% cna_flags)) {
    cna_flags <- c(cna_flags, "del17p")
  }

  # Splicing-factor mutations (SF3B1/SRSF2/U2AF1) are near-mutually
  # exclusive in MDS -- sample at most one of the three, then the rest of
  # the panel independently at roughly their reported prevalence.
  splicing_genes <- c("SF3B1", "SRSF2", "U2AF1")
  splicing_pick <- sample(
    c(splicing_genes, "none"),
    1,
    prob = c(0.20, 0.12, 0.10, 0.58)
  )
  other_gene_prev <- c(
    ASXL1 = 0.20,
    DNMT3A = 0.15,
    RUNX1 = 0.10,
    STAG2 = 0.08,
    EZH2 = 0.06,
    BCOR = 0.05,
    CBL = 0.04,
    ZRSR2 = 0.05,
    NRAS = 0.04,
    IDH2 = 0.04,
    CUX1 = 0.03,
    NF1 = 0.02,
    SETBP1 = 0.03,
    DDX41 = 0.03,
    PHF6 = 0.03,
    MLL_PTD = 0.02,
    IDH1 = 0.02,
    FLT3_ITD = 0.01
  )
  other_genes <- names(other_gene_prev)[
    runif(length(other_gene_prev)) < other_gene_prev
  ]
  gene_flags <- c(
    if (splicing_pick != "none") splicing_pick,
    other_genes
  )

  # TP53 mutation status tracks the karyotype/locus signals already drawn,
  # rather than being independent of them.
  tp53_status <- if (is_complex || tp53_locus_abnormal) {
    sample(c("none", "mono", "multi"), 1, prob = c(0.35, 0.30, 0.35))
  } else {
    sample(c("none", "mono", "multi"), 1, prob = c(0.93, 0.05, 0.02))
  }
  # TET2 loss is common and age-associated (clonal hematopoiesis
  # background), so nudge its probability up with age.
  tet2_p_mutated <- pmin(0.10 + (age - 50) * 0.004, 0.35)
  tet2_status <- if (runif(1) < tet2_p_mutated) {
    sample(c("bi", "other"), 1, prob = c(0.4, 0.6))
  } else {
    "none"
  }

  # Cytopenias track disease severity -- draw labs worse (lower blood
  # counts) when cytogenetic risk is poor, rather than independently of it.
  severity_shift <- if (poor_cyto) -1 else 0
  hb <- round(pmin(pmax(rnorm(1, 9.5 + severity_shift, 1.8), 4), 16.6), 1)
  plt <- round(pmin(
    pmax(rlnorm(1, log(120) + severity_shift * 0.3, 0.9), 5),
    956
  ))
  anc <- round(
    pmin(pmax(rlnorm(1, log(1.4) + severity_shift * 0.3, 0.8), 0), 10.24),
    2
  )
  wbc <- round(
    pmin(pmax(rlnorm(1, log(3) + severity_shift * 0.2, 0.7), 0.4), 13),
    1
  )
  monocytes <- round(pmin(pmax(rlnorm(1, log(0.3), 0.8), 0), 2.28), 2)

  # Mutation burden is derived from the gene calls above, not sampled
  # independently, so the panel and the burden numbers stay consistent with
  # each other.
  n_panel_hits <- length(gene_flags) + (tet2_status != "none")
  n_variants <- n_panel_hits + rpois(1, 1)
  vaf_sum <- if (n_panel_hits > 0) {
    round(sum(runif(n_panel_hits, 0.05, 0.45)), 4)
  } else {
    0
  }
  TP53_max_VAF <- if (tp53_status == "none") {
    0
  } else if (tp53_status == "mono") {
    round(runif(1, 0.05, 0.5), 2)
  } else {
    round(runif(1, 0.3, 0.9), 2)
  }

  list(
    age = age,
    sex = sex,
    mds_type = mds_type,
    bm_blast = bm_blast,
    wbc = wbc,
    anc = anc,
    monocytes = monocytes,
    hb = hb,
    plt = plt,
    who_2016 = who_2016,
    cyto_ipssr = cyto_ipssr,
    complex_karyotype = complex_karyotype,
    tp53_locus_abnormal = tp53_locus_abnormal,
    cna_flags = cna_flags,
    gene_flags = gene_flags,
    tp53_status = tp53_status,
    tet2_status = tet2_status,
    n_variants = n_variants,
    vaf_sum = vaf_sum,
    TP53_max_VAF = TP53_max_VAF
  )
}

# UI ----

# Single source of truth for tab order, shared between the tabPanel calls
# below and the Back/Next server logic -- updateTabsetPanel() moves to a
# tab by its title, so this vector is what "next"/"previous" actually
# means.
tab_titles <- c(
  "Demographics",
  "Labs",
  "Cytogenetics / CNA",
  "Gene Panel",
  "Mutation Burden",
  "Predict"
)

ui <- page_fluid(
  title = "TransformR",
  theme = bs_theme(version = 5, bootswatch = "flatly"),
  div(
    style = "background-color: #2c3e50; color: #fff; font-size: 1.4rem; font-weight: 600; padding: 14px 20px; margin: -15px -15px 15px -15px;",
    "TransformR"
  ),
  div(
    class = "alert alert-danger",
    strong("⚠️ This is a toy coursework project, not a clinical tool. "),
    "It is ",
    strong("not"),
    " a validated or approved medical device, ",
    "has ",
    strong("not"),
    " undergone clinical or regulatory review, and ",
    "must ",
    strong("not"),
    " be used to inform real patient care or any ",
    "clinical decision-making."
  ),
  div(
    style = "display: flex; align-items: center; gap: 10px; margin-bottom: 15px;",
    # conditionalPanel hides Back on the first tab and Next on the last,
    # evaluated client-side against the tabset's own input value so it
    # doesn't need a server round-trip to update.
    conditionalPanel(
      condition = sprintf("input.main_nav != '%s'", tab_titles[1]),
      actionButton("nav_back", "Back")
    ),
    conditionalPanel(
      condition = sprintf(
        "input.main_nav != '%s'",
        tab_titles[length(tab_titles)]
      ),
      actionButton("nav_next", "Next", class = "btn-primary")
    ),
    # Lives in this shared toolbar (not a per-tab widget) so it stays
    # reachable from every tab, since randomizing touches fields across all
    # of them; btn-warning sets it apart as a distinct, one-off action
    # rather than a step in the form flow.
    actionButton(
      "randomize_btn",
      "\U0001f3b2 Randomize patient",
      class = "btn-warning",
      style = "margin-left: auto;"
    )
  ),

  # type = "hidden" renders no tab-link UI at all (unlike nav_panel/
  # page_navbar, which always draws a clickable tab strip) -- Back/Next
  # above are the only way to move between sections, driven by
  # updateTabsetPanel() in the server.
  tabsetPanel(
    id = "main_nav",
    type = "hidden",

    tabPanel(
      "Demographics",
      numericInput("age", "Age (years)", value = NA, min = 18, max = 100),
      selectInput("sex", "Sex", choices = sex_levels),
      selectInput("mds_type", "MDS type", choices = mds_type_levels)
    ),

    tabPanel(
      "Labs",
      numericInput(
        "bm_blast",
        "Bone marrow blasts (%)",
        value = NA,
        min = 0,
        max = 30
      ),
      numericInput("wbc", "WBC (x10^9/L)", value = NA, min = 0),
      numericInput("anc", "ANC (x10^9/L)", value = NA, min = 0),
      numericInput("monocytes", "Monocytes (x10^9/L)", value = NA, min = 0),
      numericInput("hb", "Hemoglobin (g/dL)", value = NA, min = 0),
      numericInput("plt", "Platelets (x10^9/L)", value = NA, min = 0)
    ),

    tabPanel(
      "Cytogenetics / CNA",
      selectInput("who_2016", "WHO 2016 subtype", choices = who_2016_levels),
      selectInput(
        "cyto_ipssr",
        "IPSS-R cytogenetic category",
        choices = cyto_ipssr_levels
      ),
      selectInput(
        "complex_karyotype",
        "Karyotype complexity",
        choices = complex_karyo_levels
      ),
      checkboxInput(
        "tp53_locus_abnormal",
        "TP53 locus abnormal (17p)",
        value = FALSE
      ),
      h5("Copy-number abnormalities"),
      checkboxGroupInput(
        "cna_flags",
        label = NULL,
        choices = cna_flag_choices,
        inline = TRUE
      )
    ),

    tabPanel(
      "Gene Panel",
      p("Select all genes/regions with a reported mutation."),
      checkboxGroupInput(
        "gene_flags",
        label = NULL,
        choices = gene_flag_choices,
        inline = TRUE
      ),
      h5("TP53 / TET2 (mutually exclusive sub-status per gene)"),
      radioButtons(
        "tp53_status",
        "TP53 status",
        choices = c(
          "None" = "none",
          "Monoallelic" = "mono",
          "Multi-hit" = "multi"
        ),
        selected = "none",
        inline = TRUE
      ),
      radioButtons(
        "tet2_status",
        "TET2 status",
        choices = c("None" = "none", "Biallelic" = "bi", "Other" = "other"),
        selected = "none",
        inline = TRUE
      )
    ),

    tabPanel(
      "Mutation Burden",
      numericInput(
        "n_variants",
        "Number of variants detected",
        value = NA,
        min = 0,
        step = 1
      ),
      numericInput(
        "vaf_sum",
        "Sum of VAFs, non-TP53 genes (0-1 scale each)",
        value = NA,
        min = 0
      ),
      numericInput(
        "TP53_max_VAF",
        "Max TP53 VAF (0 if no TP53 variant)",
        value = 0,
        min = 0,
        max = 1
      )
    ),

    tabPanel(
      "Predict",
      actionButton("predict_btn", "Calculate risk", class = "btn-primary"),
      hr(),
      tableOutput("results_table")
    )
  )
)

# Server ----

server <- function(input, output, session) {
  ## Section navigation ----
  # Back/Next move relative to whichever tab is currently active
  # (input$main_nav), not a fixed target, since these buttons are one
  # shared instance in the header rather than per-tab widgets.
  observeEvent(input$nav_back, {
    current <- match(input$main_nav, tab_titles)
    if (!is.na(current) && current > 1) {
      updateTabsetPanel(session, "main_nav", selected = tab_titles[current - 1])
    }
  })
  observeEvent(input$nav_next, {
    current <- match(input$main_nav, tab_titles)
    if (!is.na(current) && current < length(tab_titles)) {
      updateTabsetPanel(session, "main_nav", selected = tab_titles[current + 1])
    }
  })

  ## Randomize handler ----
  observeEvent(input$randomize_btn, {
    p <- random_patient()
    updateNumericInput(session, "age", value = p$age)
    updateSelectInput(session, "sex", selected = p$sex)
    updateSelectInput(session, "mds_type", selected = p$mds_type)
    updateNumericInput(session, "bm_blast", value = p$bm_blast)
    updateNumericInput(session, "wbc", value = p$wbc)
    updateNumericInput(session, "anc", value = p$anc)
    updateNumericInput(session, "monocytes", value = p$monocytes)
    updateNumericInput(session, "hb", value = p$hb)
    updateNumericInput(session, "plt", value = p$plt)
    updateSelectInput(session, "who_2016", selected = p$who_2016)
    updateSelectInput(session, "cyto_ipssr", selected = p$cyto_ipssr)
    updateSelectInput(
      session,
      "complex_karyotype",
      selected = p$complex_karyotype
    )
    updateCheckboxInput(
      session,
      "tp53_locus_abnormal",
      value = p$tp53_locus_abnormal
    )
    updateCheckboxGroupInput(session, "cna_flags", selected = p$cna_flags)
    updateCheckboxGroupInput(session, "gene_flags", selected = p$gene_flags)
    updateRadioButtons(session, "tp53_status", selected = p$tp53_status)
    updateRadioButtons(session, "tet2_status", selected = p$tet2_status)
    updateNumericInput(session, "n_variants", value = p$n_variants)
    updateNumericInput(session, "vaf_sum", value = p$vaf_sum)
    updateNumericInput(session, "TP53_max_VAF", value = p$TP53_max_VAF)
  })

  ## Assemble new_data ----
  # Column names, types, and factor levels must match analysis_df.tsv
  # exactly -- that's what the recipes were fit against, so a mismatch
  # (wrong level string, wrong type) either errors inside predict() or
  # silently produces a wrong dummy encoding.
  build_new_data <- function(input) {
    cna_row <- as.list(set_names(
      as.integer(cna_flag_choices %in% input$cna_flags),
      cna_flag_choices
    ))
    gene_row <- as.list(set_names(
      as.integer(gene_flag_choices %in% input$gene_flags),
      gene_flag_choices
    ))

    tibble(
      # Recipes were built with update_role(ID, "id") -- ID isn't used as a
      # predictor, but hardhat::forge() still requires the column to exist.
      ID = "new_patient",
      age = input$age,
      sex = factor(input$sex, levels = sex_levels),
      mds_type = factor(input$mds_type, levels = mds_type_levels),
      bm_blast = input$bm_blast,
      wbc = input$wbc,
      anc = input$anc,
      monocytes = input$monocytes,
      hb = input$hb,
      plt = input$plt,
      who_2016 = factor(input$who_2016, levels = who_2016_levels),
      cyto_ipssr = factor(input$cyto_ipssr, levels = cyto_ipssr_levels),
      complex_karyotype = factor(
        input$complex_karyotype,
        levels = complex_karyo_levels
      ),
      tp53_locus_abnormal = as.integer(input$tp53_locus_abnormal)
    ) |>
      bind_cols(cna_row) |>
      bind_cols(gene_row) |>
      mutate(
        TP53mono = as.integer(input$tp53_status == "mono"),
        TP53multi = as.integer(input$tp53_status == "multi"),
        TET2bi = as.integer(input$tet2_status == "bi"),
        TET2other = as.integer(input$tet2_status == "other"),
        n_variants = as.integer(input$n_variants),
        vaf_sum = input$vaf_sum,
        TP53_max_VAF = input$TP53_max_VAF
      )
  }

  ## Predict handler ----
  observeEvent(input$predict_btn, {
    new_data <- build_new_data(input)

    # Only fields with no imputation step in any of the three recipes need
    # to be non-missing here; labs and mutation-burden numerics are handled
    # by each workflow's own step_impute_median() at predict() time.
    req(!is.na(new_data$age), !is.na(new_data$sex), !is.na(new_data$mds_type))

    results <- model_registry |>
      mutate(
        pred = map(workflow, ~ predict(.x, new_data, type = "prob")),
        prob_transform = map_dbl(pred, ~ .x$.pred_transform),
        risk_call = if_else(
          prob_transform >= threshold,
          "High risk",
          "Not high risk"
        )
      ) |>
      select(model_name, prob_transform, threshold, risk_call)

    output$results_table <- renderTable({
      results |>
        mutate(
          prob_transform = scales::percent(prob_transform, accuracy = 0.1),
          threshold = scales::percent(threshold, accuracy = 0.1)
        ) |>
        rename(
          Model = model_name,
          `Predicted probability` = prob_transform,
          `Decision threshold` = threshold,
          `Risk call` = risk_call
        )
    })
  })
}

shinyApp(ui, server)

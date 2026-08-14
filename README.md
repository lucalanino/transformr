# transformR 

> ⚠️ **This is a toy coursework project, not a clinical tool.** It is
> **not** a validated or approved medical device, has **not** undergone
> clinical or regulatory review, and must **not** be used to inform real
> patient care or any clinical decision-making.

## The problem

MDS carries an inherent risk of progressing to AML, and outcomes after
evolution are poor. Bone marrow transplantation is the only curative option,
but it's a high-risk procedure associated with morbidity and mortality and 
should thus only be offered to patient who are more likely to benefit from it.

The intended user of this risk classifier is a hematology team, at the first
visit after diagnosis, deciding whether to initiate a transplant workup now or wait. 
While a risk model cannot make that call by itself, having a good risk
estimate at diagnosis is something that can help the clinican's decision making.

## Data and cohort

Data comes from the MDS IWG 2022 dataset (Bernard et al., *NEJM
Evidence* 2022), made public by [papaemmelab/IPSSMstudy](https://github.com/papaemmelab/IPSSMstudy). 

Of 2,496 WHO-2016 MDS patients, 1,144 have a determinable two-year outcome
and a complete baseline IPSS-R/IPSS-M score, after dropping 232 with missing
follow-up data, 1,026 who were censored early, and 94 missing a baseline
IPSS-R/IPSS-M score.

![Cohort flow from WHO-2016 diagnosis to the modeling cohort](figures/cohort_flow.png)

- **263 patients (23.0%)** transformed to AML within two years.
- **89 patients** were transplanted early without a recorded
  transformation. These are set aside and used later as a sanity
  check.
- The remaining **1,055 patients (263 events, 792 negatives)** are the
  actual training/test cohort, split 80/20 (stratified on outcome) into
  an **843-patient training set (210 events)** and a **212-patient test
  set (53 events)**.

Predictors: demographics, labs, WHO-2016 subtype, cytogenetics, 
copy-number abnormalities, mutation status for genes mutated in at least
30 of the 1,144 analyzable patients (~2.6%, with `FLT3_ITD` and `MLL_PTD`
kept regardless of frequency), and mutation-burden summaries.
Overall, 55 columns become 66 predictors once factors are dummy-encoded.
Missing labs are median-imputed.

## Modeling strategy

Three candidate models with a shared 80/20 train/test split, stratified on outcome:

- **LASSO logistic regression** — penalty tuned by 5-fold CV, taking the
  largest penalty within one standard error of the best AUC.
- **Random forest** (500 trees) — `mtry`/`min_n` tuned by 5-fold CV.
- **XGBoost** — `trees`/`tree_depth`/`learn_rate`/`min_n` tuned via a
  Latin hypercube search.

<p float="left">
  <img src="figures/rf_oob_error.png" width="49%" />
  <img src="figures/xgb_tuning_grid.png" width="49%" />
</p>

The test set is only used for the last fit and metrics computation.

**Decision threshold.** Each model's threshold is chosen
from its own cross-validated, out-of-fold training predictions, at the
point sensitivity first reaches ~90%.

Baselines are IPSS-R and IPSS-M evaluated at their clinical cutoffs 
(IPSS-R ≥ 3.5; IPSS-M Moderate-High or above).

## Results

![Test-set AUC, sensitivity, specificity, and Brier score with 95% bootstrap CIs for LASSO, random forest, XGBoost, IPSS-R, and IPSS-M](figures/comparison_table.png)

This table is `figures/comparison_table.png`, written by
`scripts/12_comparison_table.R` on every run, so it can't drift from the
numbers the pipeline actually produces.

![Test-set ROC curves for all five candidates, with each model's actual operating point marked](figures/roc_comparison.png)

**Calibration.** 

![Smoothed calibration curves for LASSO, random forest, and XGBoost, with a rug of individual patients' predicted risk](figures/calibration_comparison.png)

LASSO/random forest/XGBoost's own predicted probabilities on their full
212-patient test set: a smoothed GAM fit through predicted risk vs. actual
outcome.
Random forest's curve is a good illustration of the effect of extremes.

**Face-validity check.** The 89 early-transplant patients held out of
training were scored by all five candidates. 

![Predicted risk distribution: early-transplant patients vs. ordinary no-transformation patients](figures/hsct_face_validity.png)

**Predictors importance.** Comparing each model's top
predictors, five variables show up across all three candidates:
`RUNX1` mutation status, `TP53` max VAF, bone marrow blast percentage,
complex karyotype, and mutation count. 

![Top predictors by model, sized by relative importance within each model](figures/predictor_overlap.png)

LASSO's coefficients, random forest's Gini decrease, and XGBoost's
Gain are on non-comparable scales, so dot size represents each predictor's
importance divided by that model's own top predictor, per column.
A large dot means "central to this model relative to its own top feature".

## Limitations

- **Selection bias.** The registry draws mostly from academic centers.
- **Competing risk.** Patients who died within two years without
  transforming are excluded.
- **Sample size.** 66 predictors against 263 events is below usual
  guidance.
- **Mild leakage.** Mutation/CNA features were frequency-screened on the
  full cohort before the train/test split.
- **Calibration.** Recalibration would need held-out data disjoint from what fit
  the original model, which is not feasible with this sample size.
- **No external validation.** 

## Repository layout

```
scripts/          numbered analysis pipeline, run in ascending order
data/             raw registry files + derived tsvs (gitignored)
models/           saved model fits (gitignored)
figures/          generated plots
shiny_app/        a prototype single-patient web calculator
```

## Reproducing the pipeline

```
git clone https://github.com/lucalanino/transformr.git
```

```r
for (f in sort(list.files("scripts", full.names = TRUE))) source(f)
```

`00_setup.R` runs first: it checks that the required packages are
installed (stopping with an `install.packages()` line if any are
missing), fetches the four raw data files into `data/raw/`, checks their
sha256 against the copies this pipeline was validated on, and creates
the `data/`, `figures/`, and `models/` output directories. Then each
numbered script runs in order.

`12_comparison_table.R` renders the results table to PNG through
`gt`/`webshot2`, which needs a Chrome or Chromium install
(`webshot2::find_chrome()` to check).

Or run scripts individually, starting from `00_setup.R`.

## TransformR

`shiny_app/` contains a simple interactive calculator built on the three model fits. 

See `shiny_app/README.md` for details.

A web-hosted version is accessible [here.](https://lucalanino-transformr.share.connect.posit.cloud/)

It has a "Randomize patient" button for a quick demo.

## License

Code in this repo comes with a MIT license.
The registry data itself is not included, check the source for up-to-date licensing.
([papaemmelab/IPSSMstudy](https://github.com/papaemmelab/IPSSMstudy)).

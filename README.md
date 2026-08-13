# transformR 

> ⚠️ **This is a toy coursework project, not a clinical tool.** It is
> **not** a validated or approved medical device, has **not** undergone
> clinical or regulatory review, and must **not** be used to inform real
> patient care or any clinical decision-making.
A BST 209 project aimed at estimating the probability of 2-year AML transformation in MDS.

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
copy-number abnormalities, mutation status for genes present in at least
2% of the cohort, and mutation-burden summaries.
Overall, 66 predictors are selected and encoded.
Missing labs are median-imputed.

## Modeling strategy

Three candidate models with a shared 80/20 train/test split, stratified on outcome:

- **LASSO logistic regression** — penalty tuned by 5-fold CV.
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

| Model | AUC | Sensitivity | Specificity | Brier score |
|---|---|---|---|---|
| LASSO | 0.92 (0.88–0.95) | 0.96 (0.90–1.00) | 0.62 (0.54–0.69) | 0.111 (0.089–0.135) |
| Random forest | 0.94 (0.90–0.97) | 0.96 (0.90–1.00) | 0.72 (0.65–0.79) | 0.103 (0.079–0.128) |
| XGBoost | 0.92 (0.88–0.95) | 0.98 (0.94–1.00) | 0.67 (0.60–0.74) | 0.103 (0.080–0.127) |
| IPSS-R (≥ 3.5) | 0.87 (0.81–0.92) | 0.89 (0.80–0.96) | 0.74 (0.66–0.80) | 0.123 (0.096–0.151)* |
| IPSS-M (Moderate-High+) | 0.91 (0.86–0.95) | 0.85 (0.75–0.95) | 0.77 (0.70–0.84) | 0.104 (0.077–0.132)* |

\* IPSS-R/IPSS-M's Brier score is computed on a recalibrated probability
taken from a 1-predictor logistic fit of outcome on the raw score applied 
to the test split.

![Test-set ROC curves for all five candidates, with each model's actual operating point marked](figures/roc_comparison.png)

**Calibration.** 

![Smoothed calibration curves for LASSO, random forest, and XGBoost, with a rug of individual patients' predicted risk](figures/calibration_comparison.png)

LASSO/random forest/XGBoost's own predicted probabilities on their full
212-patient test set: a smoothed GAM fit through predicted risk vs. actual
outcome.
Random forest's curve is a good illustration of the effect of extremes.

**Face-validity check.** The 95 early-transplant patients held out of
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
data/             raw registry files + derived tsvs
models/           saved model fits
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

`00_setup.R` runs first, fetching the four raw data files into
`data/raw/` and creating the `data/`, `figures/`, and `models/` output
directories, then each numbered script runs in order.

Or run scripts individually, starting from `00_setup.R`.

## TransformR

`shiny_app/` contains a simple interactive calculator built on the three model fits. 

```r
shiny::runApp("shiny_app")
```

A web-hosted version is accessible [here.](https://lucalanino-transformr.share.connect.posit.cloud/)

It has a "Randomize patient" button for a quick demo.

## License

Code in this repo comes with a MIT license.
The registry data itself is not included, check the source for up-to-date licensing.
([papaemmelab/IPSSMstudy](https://github.com/papaemmelab/IPSSMstudy)).

# From Patients to Providers: Explaining Variation in Avoidable Hospitalizations with Interpretable Machine Learning

Replication code for the study of ambulatory care sensitive condition (ACSC) hospitalization
rates across Catalan primary care teams, 2018–2023.

**Author**: Carlos Gallego-Moll — INARBE, Universidad Pública de Navarra; Department of
Econometrics, Statistics and Applied Economics, Universitat de Barcelona.
ORCID [0000-0001-7215-4584](https://orcid.org/0000-0001-7215-4584).

## What this study does

ACSC hospitalizations are admissions that timely and effective primary care can often prevent, so
their rate is used as a performance signal for primary care. Most work explaining geographic
variation in that rate draws on demand-side information: case-mix, morbidity, deprivation. This
study asks how much is added by supply-side information — how teams are staffed, resourced,
organized and used — and which specific organizational features carry that signal.

The unit of analysis is the primary care team (PCT). The panel covers 379 teams over six years
(2,241 team-year observations; it is unbalanced because teams open, close and merge). Models are
trained on 2018–2022 and evaluated on a held-out 2023.

Three research questions:

- **RQ1** — Does integrating supply-side covariates improve prediction over autoregressive and
  conventional statistical baselines?
- **RQ2** — What is the relative contribution of each conceptual domain?
- **RQ3** — Which specific supply-side covariates are systematically associated with variation?

Headline results: Lasso and XGBoost reach a test RMSE of 95.8 and 96.4, a 19% reduction against
the naïve lag-1 baseline (118.4) and roughly 10% against an entity fixed-effects panel
autoregression (106.7), the strongest conventional comparator. In the grouped SHAP decomposition
the autoregressive term takes 32.5% of total importance; among substantive domains clinical
morbidity leads (22.3%), then service utilization (18.0%), quality indicators (14.8%), provider
resources (7.8%) and population/socioeconomic covariates (4.4%). Ownership adds essentially
nothing conditional on the rest.

All results are predictive associations, not causal estimates. Nothing here identifies levers
that will lower ACSC rates if manipulated.

## Data availability

**The microdata are not in this repository and cannot be redistributed.** Access is governed by
the PADRIS programme (Data Analytics Programme for Research and Innovation in Health), managed by
the Agency for Health Quality and Assessment of Catalonia (AQuAS). Requests require research
ethics committee approval and are restricted to accredited research centres, SISCAT agents,
public university research centres and the health administration. Contact **padris@gencat.cat**.

The code is therefore auditable but not end-to-end executable without a data-access agreement.
Every analytical step can be inspected and, by a researcher holding the data, re-run exactly;
random seeds are set throughout.

To let the published figures be checked without the microdata, the repository includes the
supplementary material in `supplementary/` and the variable dictionary `variable_analysis.xlsx`.

A researcher holding a PADRIS extract places it at `data/input_0_0_data.RDS`. The `data/`,
`results/`, `outputs/` and `revision/` directories are not tracked here: they hold derived
artefacts and are created by the scripts themselves.

## Repository layout

```
scripts/
  0_filter_missing_variables.R             Missingness filter: 766 -> 623 columns
  1_feature_selection.R                    Multi-signal selection -> 251 covariates
  2_models.R                               Model training, tuning and leaderboard
  2b_models_benchmark_exogenous.R          Exogenous-covariates-only benchmark
  2c_models_benchmark_exogenous_resources.R  Exogenous covariates plus provider resources
  3_shap_analysis.R                        SHAP values, figures, domain shares
  4_descriptive_tables.R                   Table 1 and PCA composite indices
  5_variable_documentation.R               Variable and domain documentation tables
  6_model_comparison_tests.R               Full versus reduced feature set tests

  revision/                                Additional and sensitivity analyses
    domain_map.R                           Single source of the variable -> domain mapping
    utils_eval.R, utils_folds.R            Shared evaluation and fold helpers
    r01_sample_accounting.R                Sample accounting by year
    r02_domain_recount.R                   Domain counts across pipeline stages
    r03_fold_scheme.R                      Expanding-origin fold scheme
    r04_stronger_baselines.R               OLS-AR, OLS-AR + core covariates, entity FE panel AR
    r06_threshold_sensitivity.R            Selection-threshold sensitivity grid
    r07_ridge_diagnostic.R                 Ridge penalty diagnostic
    r10_benchmark_extract.R                Extracts the exogenous-only leaderboards
    r11_figures.R                          Revision figures
    r12_build_supplements.R                Builds the supplementary files
    run_jobA.R                             Driver for r01 + r02 + r03
    run_jobD.R                             Driver for r05 + r08 + r09

supplementary/                             Supplemental Material 1-4
variable_analysis.xlsx                     Variable metadata, descriptions and domains
requirements.txt                           R package dependencies
```

Every script carries a header stating its purpose, inputs and outputs.

Three of the revision analyses have no file of their own. `r05` (population-weighted
metrics), `r08` (practical significance of the predictive gain) and `r09` (SHAP domain shares
with and without the autoregressive term) all need the same 100 MB+ results archive in memory,
so they run as three sections of `run_jobD.R` rather than as separate scripts. That is why the
`rNN` numbering skips 05, 08 and 09.

The revision scripts write their derived artefacts to `revision/analysis/` (CSV and Markdown
notes), `revision/tables/` (booktabs `.tex` fragments) and `revision/figures/` (PDF + PNG).
`r12_build_supplements.R` writes the Supplemental Material workbooks to `supplementary/`,
overwriting the copies tracked here.

## Pipeline

The steps run in the order below. Steps 0–2 are computationally heavy; full model training takes
hours.

**Step 0 — `0_filter_missing_variables.R`.** Drops covariates missing in more than 50% of rows in
every study year, or in more than 45% of rows in more than four of the six years. This removes
143 variables. Input `data/input_0_0_data.RDS` (766 columns); output `data/0_1_filteredVars.RDS`
(2,241 × 623) and `data/0_1_droppedVars.csv`.

**Step 1 — `1_feature_selection.R`.** Multi-signal selection inside each training
fold, combining Boruta (random forest wrapper against shadow features), Elastic Net at
`lambda.1se`, and grouped SHAP from an XGBoost reference model. A covariate is retained if it is
stable in at least 60% of folds under Boruta or Elastic Net, or if it falls in the top 90% of
cumulative mean absolute SHAP. This yields **251 covariates** (141 stable under Boruta, 127 under
Elastic Net). Artefacts go to `data/1_artefactos_feat_selection_*.rds` and
`data/1_workspace_feat_selection_*.RData`. Sensitivity of this set to both thresholds is in
Supplemental Material 3.

**Step 2 — `2_models.R`.** Trains Lasso, Ridge, decision tree, random forest, XGBoost, SVM-RBF and
MARS, plus the naïve lag-1 baseline, on both the 251-covariate set and the full 623-column set.
The switch at the top of the script, `workspace_choice`, takes the value 1 for the full set and 2
for the selected set; the script is run once with each. Hyperparameters are tuned by grid search
within the folds, minimising validation RMSE. Test metrics carry percentile bootstrap confidence
intervals (B = 1,000). `6_model_comparison_tests.R` compares the two runs and therefore needs
both to have been executed.

The two `2b`/`2c` benchmark scripts train the same suite on exogenous covariates only — patient case-mix
and fixed structural endowments, excluding utilization, quality indicators and the autoregressive
term — with and without provider resources. These isolate how much of the predictive signal
depends on operational information. Because they exclude the autoregressive term by construction,
neither reports the naïve lag-1 baseline.

**Step 3 — `3_shap_analysis.R`.** Extracts SHAP values from the XGBoost fit on the 2023 test year,
aggregates them by domain using the mapping in `revision/domain_map.R`, and produces the figures.

Steps 3 and 5 feed each other and are not run strictly in sequence. `3_shap_analysis.R` writes
`results/shap_mean_abs_values_with_variable_groups.xlsx`, which `5_variable_documentation.R`
reads; `5_variable_documentation.R` in turn writes `results/variable_group_distribution.xlsx`,
which the second half of `3_shap_analysis.R` reads. The order used was: the first blocks of step
3 up to that export, then step 5, then the remainder of step 3. Both scripts state this in their
headers.

**Additional analyses — `scripts/revision/`.** Each `rNN_*.R` is a self-contained analysis and
documents its inputs and outputs in its own header. They read stored artefacts rather than
retraining: no model is refitted and Boruta is not re-run.

**Artefact file names.** Steps 1 and 2 stamp the run date into the names of the objects they
save (`1_artefactos_feat_selection_623Vars07-11-2025.rds`,
`2_results_leaderboard_reduced_dataset_09-11-2025.RData`, and so on). The downstream scripts
load the artefacts of the published run by those exact names, so a re-run under a different date
produces files that the loading scripts will not find until the names are reconciled. The dates
of the published run are 07-11-2025 for the selection artefacts, 09-11-2025 for the reduced-set
leaderboard and 10-11-2025 for the full-set leaderboard.

## Validation design

Four-fold expanding-origin cross-validation. Each fold trains on all years up to *t*−1 and
validates on *t*, with validation years 2019, 2020, 2021 and 2022. Final models are fit on
2018–2022 and evaluated once on the held-out 2023 (374 observations). Temporal ordering is
respected throughout, so no future information enters a training fold.

The lagged outcome `y_lag1` is constructed per team; the test year uses the lag from the last
training year, which is what would be available in operational use.

One caveat shapes interpretation: apart from `y_lag1`, covariates are measured in the same year as
the outcome. The models perform a contemporaneous decomposition rather than a forecast, and
same-year covariates and outcomes may be jointly determined.

## Requirements

The analysis ran on **R 4.4.3**. `requirements.txt` pins the exact version of every package used,
rather than a lower bound, so the environment can be reproduced as it was. To install a pinned
version:

```r
remotes::install_version("xgboost", "1.7.11.1")
```

Two things are worth knowing before re-running anything. The boosters stored in the results
archives were serialized with **xgboost 1.7.11.1** and cannot be read by xgboost 3.x, so scripts
that reload a saved booster need 1.7.11.1 in a library pointed to by the environment variable
`XGB_COMPAT_LIB`; training from scratch works with any 1.7 release. And seeds are set at several
points rather than once globally (2025 in the main scripts, plus 42, 100, 123 and 2024 inside the
selection routine), so reproducing a specific artefact means running its script from the top
rather than re-executing a fragment.

## Citation

Gallego-Moll C. From patients to providers: explaining variation in avoidable hospitalizations
with interpretable machine learning. *Socio-Economic Planning Sciences* (under review).

## License

Code is released under the MIT License (see `LICENSE`). The files in `supplementary/` accompany
the manuscript and are subject to the publisher's terms.

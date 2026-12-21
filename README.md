# From Patients to Providers: Explaining Variation in Avoidable Hospitalizations with Interpretable Machine Learning

Code for the study of ambulatory care sensitive condition (ACSC) hospitalization rates across
primary care teams in Catalonia, 2018–2023.

**Author**: Carlos Gallego-Moll. INARBE, Universidad Pública de Navarra; Department of
Econometrics, Statistics and Applied Economics, Universitat de Barcelona.
ORCID [0000-0001-7215-4584](https://orcid.org/0000-0001-7215-4584).

## The study

The unit of analysis is the primary care team. The panel is unbalanced: 379 teams and 2,241
team-year observations. Models are trained on 2018–2022 and evaluated on 2023.

- **RQ1**: To what extent does integrating supply-side factors with demand-side factors improve the
  predictive accuracy of ACSC rates relative to autoregressive baselines, both naïve and statistical?
- **RQ2**: What is the relative contribution of supply-side domains to the model's predictions?
- **RQ3**: Which specific supply-side covariates emerge as key predictive correlates of ACSC variation?

On the 2023 test year, Lasso and XGBoost reach an RMSE of 95.8 and 96.4, against 118.4 for naïve
persistence and 106.7 for an entity fixed-effects panel autoregression. The gain comes from the
combined information set. In nested models that keep the lagged outcome, supply-side covariates
improve on need covariates for Lasso but not for XGBoost, so their separate contribution is not
established.

All results are predictive associations, not causal effects.

## Data availability

**The microdata are not in this repository and cannot be redistributed.** Access is governed by the
PADRIS program (Data Analytics Program for Research and Innovation in Health) of the Agency for
Health Quality and Assessment of Catalonia (AQuAS). It requires approval by a research ethics
committee and is restricted to accredited research centers, SISCAT agents, public university
research centers and the health administration. Contact: **padris@gencat.cat**.

The code can be inspected by anyone and re-run by a researcher who holds the data. The extract goes
in `data/input_0_0_data.RDS`. The folders `data/`, `results/`, `outputs/` and `revision/` are created
by the scripts and are not tracked. The Supplemental Materials and the variable dictionary
(`variable_analysis.xlsx`) are included.

## Contents

```
scripts/
  0_filter_missing_variables.R               Missingness filter, 766 to 623 columns
  1_feature_selection.R                      Covariate selection, 251 covariates
  2_models.R                                 Training, tuning and leaderboard
  2b_models_benchmark_exogenous.R            Models on need-side covariates only
  2c_models_benchmark_exogenous_resources.R  The same, adding provider resources
  3_shap_analysis.R                          SHAP values by covariate and domain
  4_descriptive_tables.R                     Descriptive statistics
  5_variable_documentation.R                 Tables by variable and domain
  6_model_comparison_tests.R                 Full against selected set

  revision/
    domain_map.R                             Variable to domain mapping
    utils_eval.R, utils_folds.R              Metrics, bootstrap and temporal folds
    r01_sample_accounting.R                  Teams and observations by year
    r02_domain_recount.R                     Covariates per domain
    r03_fold_scheme.R                        Fold scheme
    r04_stronger_baselines.R                 Statistical comparators
    r06_threshold_sensitivity.R              Selection thresholds
    r07_ridge_diagnostic.R                   Ridge on the full set
    r10_benchmark_extract.R                  Leaderboards of 2b and 2c
    r11_figures.R                            Earlier version of Figures 1 and 6
    r12_build_supplements.R                  Base workbooks of Supplemental Materials 1, 3 and 4
    r14_descriptive_threshold_sensitivity.R  Cut-points of the descriptive strata
    r15_persistence.R                        Persistence of team rates
    r17_paired_uncertainty.R                 Paired bootstrap, level error, baseline checks
    r18_nested_ablation.R                    Nested models that keep the lagged outcome
    r18b_ablation_by_year.R                  The same, by validation year
    r19_linear_tuning_check.R                Wider penalty grids for Ridge and Lasso
    r20_shap_interactions.R                  SHAP interactions and grouped permutation
    r21_coverage_missingness.R               Sources, coverage and missingness filter
    r22_supplement_tables.R                  Workbooks and tables of the supplements
    r23_figures.R                            Figures 1 to 6
    run_jobA.R                               Runs r01, r02 and r03 in sequence
    run_jobD.R                               Contains r05, r08 and r09

supplementary/                               Supplemental Materials 1 to 8
variable_analysis.xlsx                       Variable descriptions, sources and domains
requirements.txt                             R package versions
```

`run_jobA.R` runs three short scripts one after another. `run_jobD.R` contains its analyses:
population-weighted metrics (r05), practical value of the gain (r08) and SHAP shares with and without
the lagged outcome (r09). The three need the same 107 MB results archive, so it is loaded once.

## Running the analysis

Run every script from the root of the repository. Model training takes hours.

**Step 0** drops covariates missing in more than 50% of rows in every study year, or in more than 45%
of rows in more than four of the six years. The rule removes 142 covariates. One more, the type of
population served, is excluded manually. The rule looks at availability only, never at the outcome.
Computed on 2018–2022 alone, it would remove none of the 251 covariates selected in step 1 (`r21`).

**Step 1** combines Boruta, Elastic Net at `lambda.1se` and grouped SHAP on two temporal folds, with
2021 and 2022 as validation years. A covariate is kept if Boruta or Elastic Net selects it in at
least 60% of the folds, or if it falls in the top 90% of cumulative SHAP. The result is 251
covariates. Supplemental Material 3 shows the sets obtained with other thresholds.

**Step 2** trains the seven algorithms and the naïve baseline. Run it once with
`workspace_choice <- 1` (full set) and once with `workspace_choice <- 2` (selected set).
`6_model_comparison_tests.R` needs both runs. Scripts `2b` and `2c` leave out the lagged outcome and
the process covariates together, so their gap to the main models cannot be assigned to either one.
The nested models in `r18` address that question.

**Step 3** computes the SHAP values. Scripts 3 and 5 read a file written by the other: run
`3_shap_analysis.R` up to the export of `shap_mean_abs_values_with_variable_groups.xlsx`, then
`5_variable_documentation.R`, then the rest of script 3.

**Additional analyses.** `r04` to `r23` read the stored results of the previous steps. None of them
trains the published models again. `r18` and `r18b` fit the nested models, `r19` fits Ridge and Lasso
on wider grids, and `r17` fits the baselines on other samples. Order: `run_jobA`, `r04`, `run_jobD`,
then `r06` to `r21`, then `r22` and `r23`. `r14` needs the output of step 4. `r20` runs in two parts,
and `r22` needs both:

```
Rscript scripts/revision/r20_shap_interactions.R interactions
Rscript scripts/revision/r20_shap_interactions.R permutation
```

Steps 1 and 2 write the run date in the file names, and the later scripts load the published run by
name: 07-11-2025 for the selection, 09-11-2025 for the selected-set models and 10-11-2025 for the
full-set models. After a new run, update those names.

## Validation design

Hyperparameters are tuned on four expanding-origin folds. Each one trains on all years up to *t*−1 and
validates on year *t*, from 2019 to 2022. The tuned models are refitted on 2018–2022 and evaluated once
on 2023 (374 teams).

Covariate selection drew on the 2021 and 2022 validation years, so the tuning folds are not strictly
prospective with respect to the selected set. The 2023 data entered neither step.

The lagged outcome is the rate of the previous year under the same team code. It is missing for every
team in 2018 and for later entrants in their first year, and it is imputed with the training median.
The other covariates are measured in the same year as the outcome, so the models explain variation in
that year and are not a forecast.

## Requirements

R 4.4.3. `requirements.txt` lists the package versions used. For example:

```r
remotes::install_version("xgboost", "1.7.11.1")
```

xgboost 3.x cannot read the boosters stored in the results archives. To run `3_shap_analysis.R`,
`run_jobD.R`, `r18`, `r18b`, `r20` or `r23`, set the environment variable `XGB_COMPAT_LIB` to an R library that contains
xgboost 1.7.11.1. Each script sets its own seeds, so run it from the top.

## Citation

Gallego-Moll C. From patients to providers: explaining variation in avoidable hospitalizations with
interpretable machine learning. *Socio-Economic Planning Sciences* (under review).

## License

The code is released under the MIT License (see `LICENSE`). The files in `supplementary/` accompany
the manuscript and are subject to the publisher's terms.

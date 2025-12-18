# From Patients to Providers: Explaining Variation in Avoidable Hospitalizations with Interpretable Machine Learning

## Overview

Ambulatory Care Sensitive Conditions (ACSC) are health conditions for which timely and effective primary care can prevent the need for hospitalization. Geographic variation in ACSC hospitalization rates reflects disparities in healthcare access, quality, and utilization across primary care facilities. This project employs interpretable machine learning methods—specifically Lasso regression, XGBoost, Random Forest, and Support Vector Machines—to predict ACSC rates across Primary Care Teams (PCTs) and identify the key supply-side and demand-side determinants driving this variation.

**Objective**: We develop and validate machine learning models that predict ACSC rates at the primary care team level (PCT), utilizing a population-wide dataset that jointly captures (i) patient need and case-mix, and (ii) provider-side characteristics and processes. Unlike previous studies limited to specific domains, we integrate over 620 team-level variables from different domains to address three research questions:

- **RQ1**: To what extent does integrating supply-side determinants—such as service utilization, resource endowment, ownership, and quality processes— with demand-side factors improve the predictive accuracy of ACSC rates relative to naïve autoregressive baselines?

- **RQ2**: What is the relative contribution of supply-side factors to the overall predictive performance? 

- **RQ3**: Which specific supply-side factors under provider control emerge as key covariates of ACSC variation? 

**Methodology**: The analysis leverages supervised machine learning techniques with:
- Multi-signal feature selection (Boruta, Elastic Net, grouped SHAP)
- Temporal cross-validation with expansive windows
- Autoregressive modeling (lagged outcome variable)
- Comprehensive model comparison with bootstrap confidence intervals
- SHAP-based interpretability analysis

**Preview of Results**: Lasso and XGBoost models achieved a 19% reduction in RMSE relative to the autoregressive naïve baseline. Morbidity contributes most (22%), then utilisation (18%), quality (15%), resources (8%), and population/socioeconomics (4%); ownership is negligible. Implications: (i) policy should unlock standardised provider data to enable actionable analytics; (ii) future research should prioritize causal identification strategies to test the operational levers systematically associated with ACSC variation, specifically schedule adherence, attended population size, visit supply, and nurse–GP access complementarity; (iii) management should move toward high-frequency surveillance and context-adjusted, counterfactual benchmarking for fairer allocation.

## Repository Structure

```
.
├── data/
│   ├── input_0_0_data.RDS              # Raw dataset (all variables)
│   ├── 0_1_filteredVars.RDS            # Dataset after missingness filtering
│   ├── 0_1_droppedVars.csv             # Log of removed variables
│   ├── 1_artefactos_feat_selection_*.rds  # Feature selection artifacts
│   └── 1_workspace_feat_selection_*.RData # Complete workspace post-selection
│
├── scripts/
│   ├── 0_filter_missingVariables.R     # Step 0: Variable filtering by missingness
│   ├── 1_feature_selection_filtered621Vars.R  # Step 1: Multi-signal feature selection
│   ├── 2_models.R                       # Step 2: Model training & comparison
│   ├── 3_shap.R                         # Step 3: SHAP analysis & visualization
│   └── variables_documentation.R        # Auxiliary: Variable documentation
│
├── results/
│   ├── 2_results_leaderboard_*.RData   # Model comparison artifacts
│   ├── model_diagnostics_*.xlsx         # CV diagnostics & optimal configs
│   ├── leaderboard_*.xlsx               # Test performance with CI
│   ├── shap_mean_abs_values_with_variable_groups.xlsx
│   └── variable_group_distribution.xlsx
│
├── outputs/
│   └── figures/
│       ├── shap_01_variable_group_distribution.png
│       ├── shap_02_feature_importance_beeswarm.png
│       ├── shap_*_dependence_*.png      # SHAP dependence plots
│       └── ...
│
├── variable_analysis.xlsx              # Variable metadata & English descriptions
├── requirements.txt                    # R package dependencies
└── README.md
```

## Installation

### Prerequisites
- **R** version ≥ 4.3.3
- **RStudio** (recommended)
- Git

## Data Availability

The anonymized and de-identified data used in this project are accessible through the **PADRIS (Data analytics programme for research and innovation in health)** program. Data access is restricted to:

- Research personnel from accredited research centers under the Centres de Recerca de Catalunya (CERCA) institution
- SISCAT (Catalan Health System) agents
- Public university research centers
- The healthcare administration (e.g., research groups within the Department of Health's strategic plans)

All data access requests must comply with PADRIS ethical principles, security standards, and risk assessment protocols, and require approval from a research ethics committee (CEI). Data requests must include:
- Detailed project description and scientific justification
- Alignment with strategic plans
- Potential benefits for citizen health and the healthcare system
- Commitment to publish results and support scientific implementation

For more information on PADRIS and data access procedures, contact: **padris@gencat.cat**

## Usage / Execution Pipeline

### Step 0: Variable Filtering by Missingness

**Script**: `scripts/0_filter_missingVariables.R`

**Purpose**: Remove variables with excessive missing data (>50% in all years OR >45% in >4 years)

**Input**: 
- `data/input_0_0_data.RDS` (raw dataset with ~623 variables)

**Output**: 
- `data/0_1_filteredVars.RDS` (cleaned dataset with retained variables)
- `data/0_1_droppedVars.csv` (log of removed variable names)

**Execution**:
```r
source("scripts/0_filter_missingVariables.R")
```

---

### Step 1: Multi-Signal Feature Selection

**Script**: `scripts/1_feature_selection_filtered621Vars.R`

**Purpose**: Robust feature selection using three complementary methods:
1. **Boruta** algorithm (random forest-based importance)
2. **Elastic Net** (L1+L2 regularization with lambda.1se)
3. **Grouped SHAP** (XGBoost-based contribution aggregation)

Selection criteria: Variables stable across ≥60% of CV folds (Boruta/ENet) UNION top SHAP contributors (cumulative 90% importance, minimum 20 variables).

**Input**: 
- `data/0_1_filteredVars.RDS`

**Output**: 
- `data/1_artefactos_feat_selection_*.rds` (feature selection artifacts: stability tables, SHAP summary, selected variables)
- `data/1_workspace_feat_selection_*.RData` (complete workspace with `sel_all` vector)

**Key Artifacts**:
- `cv_metrics`: Cross-validation performance per fold
- `boruta_stability`: Boruta selection frequency per variable
- `enet_stability`: Elastic Net selection frequency per variable
- `shap_summary`: Mean SHAP contributions per variable
- `sel_all`: Final selected variable list

**Execution**:
```r
source("scripts/1_feature_selection_filtered621Vars.R")
```

**Expected Console Output**:
- CV RMSE/R² per temporal fold
- Selection summary: n variables selected (~XX variables)
- Test set RMSE/R² (reference XGBoost model)

---

### Step 2: Model Training & Comparison

**Script**: `scripts/2_models.R`

**Purpose**: Train and evaluate 7 models + naive baseline using temporal cross-validation:
- Lasso / Ridge Regression
- Decision Tree (rpart)
- Random Forest (ranger)
- **XGBoost** (Bayesian optimization: 200 initial LHC + 40 Bayesian iterations)
- SVM with RBF kernel
- MARS (Multivariate Adaptive Regression Splines)
- Naive baseline (Y_{t-1})

**Workspace Selection**:
```r
workspace_choice <- 1  # Full dataset (623 vars)
workspace_choice <- 2  # Multi-signal Reduced dataset (post-selection)
```

**Input**: 
- `data/0_1_filteredVars.RDS` (if `workspace_choice = 1`)
- `data/1_workspace_feat_selection_*.RData` (if `workspace_choice = 2`)

**Output**: 
- `results/2_results_leaderboard_*.RData` (all model objects: `out_lasso`, `out_xgb_default`, etc.)
- `results/model_diagnostics_*.xlsx`:
  - Sheet 1: `optimal_configs` (best hyperparameters per model)
  - Sheet 2: `rmse_by_fold` (RMSE per CV fold, per model)
  - Sheet 3: `performance_summary` (CV mean ± CI + Test estimate ± bootstrap CI)
- `results/leaderboard_*.xlsx` (test performance with bootstrap 95% CI for RMSE/MAE/R²)

**Execution**:
```r
source("scripts/2_models.R")
```

**Expected Console Output**:
- Timing per model (via `tictoc`)
- Test metrics per model (RMSE, MAE, R²)
- Final leaderboard (sorted by RMSE)
- Bootstrap confidence intervals (1000 resamples)

---

### Step 3: SHAP Analysis & Interpretation

**Script**: `scripts/3_shap.R`

**Purpose**: 
1. Extract SHAP values from best XGBoost model
2. Aggregate SHAP contributions by variable domain
3. Generate publication-ready visualizations:
   - Feature importance plots (beeswarm, excluding Y_{t-1})
   - Dependence plots with color interactions
   - Domain-level contribution analysis

**Input**: 
- `results/2_results_leaderboard_*.RData` (contains `out_xgb_default$final_fit`)
- `data/1_workspace_feat_selection_*.RData` (for `sel_all` and data split)
- `variable_analysis.xlsx` (English descriptions & domain classifications)

**Output**: 
- `results/shap_mean_abs_values_with_variable_groups.xlsx` (SHAP values + domain + English descriptions)
- `results/variable_group_distribution.xlsx` (domain representation vs. importance)
- `outputs/figures/`:
  - `shap_01_variable_group_distribution.png` (domain bar chart)
  - `shap_02_feature_importance_beeswarm.png` (top 20 features)
  - `shap_*_dependence_*.png` (individual feature effects with interactions)

**Execution**:
```r
source("scripts/3_shap.R")
```

**Key Visualizations**:
1. **Feature Importance** (excluding autoregressive term): Top 20 predictors by mean |SHAP|
2. **Dependence Plots**: 
   - Y_{t-1} effect (strongest predictor)
   - Prescriptions per capita (colored by Y_{t-1})
   - GP accessibility metrics (colored by chronic disease prevalence)
   - Population size (colored by professional type accessibility)
   - Socioeconomic index interactions

---

### Step 4 (Auxiliary): Variable Documentation

**Script**: `scripts/variables_documentation.R`

**Purpose**: Generate documentation tables showing:
- Full dataset representation by domain
- Selected features representation by domain
- Relative SHAP contribution by domain

**Input**: 
- `variable_analysis.xlsx`
- `data/1_artefactos_feat_selection_*.rds`
- `results/shap_mean_abs_values_with_variable_groups.xlsx`

**Output**: 
- `results/variable_group_distribution.xlsx` (consolidated table)
- `results/feature_importance_description.xlsx` (ranked features with descriptions)
- `outputs/figures/shap_01_variable_group_distribution.png`

**Execution**:
```r
source("scripts/variables_documentation.R")
```

---

## Methodology Details

### Temporal Cross-Validation Strategy

- **Training**: 90% of years (expansive window: all data up to year Y-1)
- **Validation**: Last 1-2 years of training period (rolling assessment)
- **Test**: Holdout 10% of years (final evaluation)
- **Rationale**: Respects temporal ordering; prevents data leakage; mimics real-world forecasting

### Autoregressive Modeling

- **Lag variable**: `y_lag1 = acsc_100mil_hab_{t-1}` created per Primary Care Team (PCT)
- **Handling**: First year of test uses lag from last year of train (realistic prediction scenario)

### Feature Selection Philosophy

**Multi-signal consensus approach**:
1. **Boruta**: Identifies statistically significant features vs. shadow features
2. **Elastic Net**: Enforces sparsity; selects features with non-zero coefficients at `lambda.1se`
3. **Grouped SHAP**: Aggregates dummy variable contributions to original categorical variables; prioritizes top 90% cumulative importance

**Final set (`sel_all`)**: Union of stable features (≥60% CV frequency) + top SHAP contributors (minimum 20 variables)

### Evaluation Metrics

- **Primary**: RMSE (Root Mean Squared Error)
- **Secondary**: MAE (Mean Absolute Error), R² (coefficient of determination)
- **Uncertainty Quantification**: 
  - CV: 95% confidence intervals assuming normality
  - Test: 1000-resample bootstrap percentile method (95% CI)

### SHAP Interpretability Framework

- **SHAP Values**: Shapley additive explanations from XGBoost TreeExplainer
- **Aggregation**: Dummy variables grouped by original categorical feature (mean of absolute SHAP values summed)
- **Visualizations**:
  - **Global Importance**: Beeswarm plots (feature distribution + SHAP magnitude)
  - **Dependence Plots**: Feature value vs. SHAP value (colored by interaction variable)
  - **Domain Analysis**: Percentage contribution by variable group (service utilization, quality, supply, etc.)

---

## Citation

If you use this code or methodology in your research, please cite:

## Contact

For questions or collaborations, please contact:
- **Author**: Carlos Gallego-Moll
- **Affiliation**: 
    - Institute for Advanced Research in Business and Economics (INARBE), Public University of Navarre (UPNA), Pamplona, Spain
    - Department of Econometrics, Statistics and Applied Economics, Universitat de Barcelona, Barcelona, Spain
- **Email**: carlosgallego@ub.edu; carlosgallegomoll@hotmail.com
- **ORCID**: [\[(https://orcid.org/0000-0001-7215-4584)\]](https://orcid.org/0000-0001-7215-4584)

---

**Keywords**: Artificial Intelligence, Health Economics, Ambulatory Care Sensitive Conditions,  Avoidable Hospitalizations, Primary Care, Machine Learning, Resource Allocation.

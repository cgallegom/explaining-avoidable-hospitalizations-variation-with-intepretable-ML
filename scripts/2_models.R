# ---- Packages ----
# Load libraries for data manipulation, modeling, and utilities to execute the complete pipeline.
library(tidyverse)      # Manipulation and visualization of data
library(tidymodels)     # Ecosystem (recipes, parsnip, rsample, tune, yardstick)
library(workflowsets)   # Management of multiple workflows
library(glmnet)         # Penalized models (Lasso/Ridge)
library(rpart)          # Decision trees
library(ranger)         # Efficient random forest
library(gbm)            # Classic gradient boosting
library(xgboost)        # Optimized XGBoost
library(kernlab)        # SVM with different kernels
library(doParallel)     # Back-end for parallelization
library(earth)          # MARS (adaptive splines)
library(tictoc)         # Timer to measure times
library(beepr)          # Acoustic signals at the end of blocks

# ---- Workspace loading ----
# 1: filteredVars.RDS: dataset without pruning (623 vars)
## 2: filteredVars.RDS: dataset with filtered variables (x vars)

workspace_choice <- 1 # Change to 2 to load workspace with prior variable selection

switch(workspace_choice,
       "1" = data <-readRDS("data/0_1_filteredVars.RDS"),                    # Read complete dataset in RDS format
       "2" = load("data/1_workspace_feat_selection_623Vars07-11-2025.RData"),# Load R objects with variable selection
       stop("Invalid option. Select a number from 1 to 2.")             # Validation in case of out-of-range option
)

set.seed(2025)  # Global seed for partial reproducibility (random grids, bootstrap, etc.)

# ---- 0) Autoregressive signal (lag_1) BEFORE split ----
# [CHANGE] Create y_lag1 per entity; thus the first year of test has the lag from the last year of train
data <- data %>%
  arrange(eap_anonym_cod, year) %>%                         # Order by entity and year to maintain chronology
  group_by(eap_anonym_cod) %>%                              # Group by EAP to compute lags independently
  mutate(y_lag1 = dplyr::lag(acsc_100mil_hab, 1)) %>%       # Calculate ACSC rate from previous year as autoregressive predictor
  ungroup()

# ---- 1) Temporal partition by complete years, including all entities ----
years <- sort(unique(data$year))                            # Identifies all available years
cut_idx <- floor(length(years) * 0.90)                      # Determines the 90/10 cut point for train/test
train_years <- years[seq_len(cut_idx)]                      # Years assigned to training
test_years  <- years[(cut_idx + 1):length(years)]           # Years assigned to evaluation

train_df <- data %>% filter(year %in% train_years)          # Temporal subset for training
test_df  <- data %>% filter(year %in% test_years)           # Temporal subset for testing

# ---- 2) Predictor selection from 'sel_all' (if exists) ----
if (workspace_choice == 2) {
  all_cols   <- names(data)                                 # Columns available in the reduced workspace
  predictors <- intersect(sel_all, all_cols)                # Takes only previously selected variables
  predictors <- unique(c(predictors, "y_lag1"))             # Ensures lag is present in predictors
} else {
  all_cols   <- names(data)                                 # All columns from complete dataset
  predictors <- unique(c(all_cols, "y_lag1"))               # Includes all columns plus y_lag1 (must check for target duplicates)
}

train_df <- train_df %>%
  select(all_of(c("acsc_100mil_hab","eap_anonym_cod","year", predictors)))  # Keeps target, identifiers, and chosen predictors
test_df  <- test_df  %>%
  select(all_of(c("acsc_100mil_hab","eap_anonym_cod","year", predictors)))  # Same structure for test set

# [CHANGE] To train with real y_lag1 (not imputed), remove NAs from y_lag1 in TRAIN
# train_df <- train_df %>% filter(!is.na(y_lag1))             # Removes rows without lag so models see only valid historical values

# ---- 3) Temporal CV by complete years within train ----
# [CV FIX] Available years after filtering by y_lag1
train_years_avail <- sort(unique(train_df$year))            # Years actually present after discarding NAs in lag

# [CV FIX] Number of cuts: up to 5 or (n_years - 1) if less
K <- min(5, length(train_years_avail) - 1)                  # Maximum number of temporal validations

# [CV FIX] Validations ONLY in years after minimum available (guarantees non-empty analysis)
val_years <- tail(train_years_avail[train_years_avail > min(train_years_avail)], K)  # Years used as "assessment" in CV

# (optional) sanity check
if (length(val_years) == 0) {
  stop("No sufficient years for CV after filtering by y_lag1.") # Prevents continuing without valid folds
}

cv_splits <- purrr::map(val_years, function(y) {
  analysis_idx   <- which(train_df$year <= (y - 1))     # EXPANSIVE window: everything up to y-1
  assessment_idx <- which(train_df$year == y)           # validation in y
  if (length(analysis_idx) == 0L) stop("Split without analysis rows; check val_years.")         # Quality control of split
  if (length(assessment_idx) == 0L) stop("Split without validation rows for year ", y, ".")   # Ensures data in each fold
  rsample::make_splits(
    list(analysis = analysis_idx, assessment = assessment_idx),
    data = train_df
  )                                                     # Creates the split object manually with indices
})

cv_folds <- rsample::manual_rset(
  splits = cv_splits,
  ids    = paste0("year_", val_years)                    # Labels each fold with the corresponding year
)

# [CV FIX - OPTIONAL SLIDING WINDOW]
# W <- min(5, length(train_years_avail) - 1)  # window width
# cv_splits <- purrr::map(val_years, function(y) {
#   analysis_idx   <- which(train_df$year > (y - 1 - W) & train_df$year <= (y - 1))
#   assessment_idx <- which(train_df$year == y)
#   if (length(analysis_idx) == 0L) stop("Sliding split without analysis; increase W or adjust val_years.")
#   rsample::make_splits(list(analysis = analysis_idx, assessment = assessment_idx), data = train_df)
# })                                              # Alternative variant for sliding window CV

metrics <- yardstick::metric_set(rmse, mae, rsq)   # Set of metrics to be used in tuning and final evaluation
cl <- makeCluster(parallel::detectCores() - 1)     # Initializes parallel cluster leaving one core free
registerDoParallel(cl)                             # Registers the cluster for tune_grid/tune_bayes to use
on.exit(stopCluster(cl))                           # Ensures stopping the cluster even if the script ends with an error
ctrl    <- control_grid(save_pred = TRUE, parallel_over = "resamples")  # Adjusts tune_grid to parallelize by resample and save predictions

# ---- 4) Recipes by model (all already include y_lag1 as numeric predictor) ----

## Linear (glmnet: Lasso/Ridge) and SVM (RBF)
rec_linear_svm <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%                # Marks identifiers to exclude them from modeling
  step_impute_median(all_numeric_predictors()) %>%                      # Imputes missing numeric values with median
  step_unknown(all_nominal_predictors()) %>%                            # Assigns "unknown" label to absent levels
  step_novel(all_nominal_predictors()) %>%                              # Allows handling new levels in test
  step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%              # Encodes categories in one-hot format (required by glmnet/SVM)
  step_zv(all_predictors()) %>%                                         # Removes columns with zero variance
  step_normalize(all_numeric_predictors())                              # Scales numeric predictors for scale-sensitive models

## Trees and Random Forest
rec_tree_factors <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%                # Excludes identifiers from predictors
  step_impute_median(all_numeric_predictors()) %>%                      # Imputes numeric with median
  step_unknown(all_nominal_predictors()) %>%                            # Manages unknown levels in factors
  step_novel(all_nominal_predictors()) %>%                              # Prepares for unseen levels
  step_other(all_nominal_predictors(), threshold = 0.01) %>%            # Groups minority categories (1% threshold)
  step_zv(all_predictors())                                             # Removes redundant predictors (zero variance)

## XGBoost / GBM
rec_xgb_numeric <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%                # Identifiers outside of modeling
  step_impute_median(all_numeric_predictors()) %>%                      # Imputation of numeric
  step_unknown(all_nominal_predictors()) %>%                            # Handles NA in factors
  step_novel(all_nominal_predictors()) %>%                              # Allows new levels
  step_other(all_nominal_predictors(), threshold = 0.01) %>%            # Reduces cardinality of infrequent factors
  step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%              # Converts factors to dummies (xgboost requirement)
  step_zv(all_predictors())                                             # Removes constant columns after one-hot

# MARS
rec_mars_scaled <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%
  step_impute_median(all_numeric_predictors()) %>%
  step_unknown(all_nominal_predictors()) %>%
  step_novel(all_nominal_predictors()) %>%
  step_other(all_nominal_predictors(), threshold = 0.01) %>%    # Groups rare categories before dummifying
  step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%     # Dummifies (MARS needs numeric predictors)
  step_normalize(all_numeric_predictors()) %>%                 # Normalizes AFTER creating dummies (includes dummies)
  step_zv(all_predictors())

# ---- 5) Model specifications + grids (centralized) ----

# LASSO / Ridge
spec_lasso <- linear_reg(penalty = tune(), mixture = 1) %>%
  set_engine("glmnet", standardize = FALSE)

spec_ridge <- linear_reg(penalty = tune(), mixture = 0) %>%
  set_engine("glmnet", standardize = FALSE)

# Decision Tree (rpart)
spec_tree <- decision_tree(
  cost_complexity = tune(), tree_depth = tune(), min_n = tune()
) %>% set_engine("rpart") %>% set_mode("regression")

# Random Forest (ranger)
spec_rf <- rand_forest(
  mtry = tune(),
  min_n = tune(),
  trees = 1000
) %>%
  set_engine("ranger", importance = "impurity") %>%
  set_mode("regression")

# XGBoost
spec_xgb <- boost_tree(
  trees          = tune(),                                              # Total number of trees
  tree_depth     = tune(),                                              # Maximum depth of each tree
  learn_rate     = tune(),      # eta                                    # Learning rate
  loss_reduction = tune(),      # gamma                                 # Minimum loss reduction (gamma)
  min_n          = tune(),      # min_child_weight                       # Minimum samples per leaf
  sample_size    = tune(),      # subsample                             # Percentage of rows per iteration
  mtry           = tune()       # colsample_bytree                      # Percentage of columns per iteration
) %>%
  set_engine("xgboost") %>%
  set_mode("regression")

# SVM RBF (kernlab)
spec_svm <- svm_rbf(cost = tune(), rbf_sigma = tune()) %>%
  set_engine("kernlab") %>% set_mode("regression")

# MARS/EARTH
spec_mars <- mars(
  num_terms   = tune(),
  prod_degree = tune(),
  prune_method = tune()
) %>% set_engine("earth") %>% set_mode("regression")

# ---- Centralization: lists of recipes and specs ----
recipes_list <- list(
  lasso = rec_linear_svm,
  ridge = rec_linear_svm,
  tree  = rec_tree_factors,
  rf    = rec_tree_factors,
  xgb   = rec_xgb_numeric,
  svm   = rec_linear_svm,
  mars  = rec_mars_scaled
)

specs_list <- list(
  lasso = spec_lasso,
  ridge = spec_ridge,
  tree  = spec_tree,
  rf    = spec_rf,
  xgb   = spec_xgb,
  svm   = spec_svm,
  mars  = spec_mars
)

# ---- Finalization of hyperparameters using appropriate recipe ----

# Helper: prepares recipe and extracts baked predictors
prep_recipe_for_finalize <- function(rec) {
  prep_rec <- prep(rec, training = train_df, retain = TRUE)
  x_all <- juice(prep_rec, all_predictors())
  x_num <- dplyr::select(x_all, where(is.numeric))
  list(x_all = x_all, x_num = x_num)
}

# Random Forest: finalizes mtry with rec_tree_factors
x_rf <- prep_recipe_for_finalize(recipes_list$rf)
params_rf <- tune::extract_parameter_set_dials(spec_rf) %>%
  finalize(x_rf$x_all)
grid_rf <- grid_latin_hypercube(params_rf, size = 40)

# XGBoost: finalizes with rec_xgb_numeric
prep_rec_xgb <- prep(recipes_list$xgb, training = train_df, retain = TRUE)
x_xgb_baked <- bake(prep_rec_xgb, new_data = NULL, all_predictors())  # Uses bake instead of juice

params_xgb_default <- tune::extract_parameter_set_dials(spec_xgb) %>%
  finalize(x_xgb_baked)  # Finalizes with complete baked object

grid_xgb_default <- grid_latin_hypercube(params_xgb_default, size = 200)

# ---- 6) Helper to tune, select and evaluate on test ----

# Auxiliary functions for bootstrap (moved before main helper)
point_metrics <- function(df) {
  tibble(
    metric = c("rmse", "mae", "rsq"),
    estimate = c(
      rmse_vec(df$truth, df$pred),
      mae_vec(df$truth, df$pred),
      rsq_vec(df$truth, df$pred)
    )
  )
}

bootstrap_ci <- function(df, B = 1000, conf = 0.95) {
  n <- nrow(df)
  alpha_low  <- (1 - conf) / 2
  alpha_high <- 1 - alpha_low
  
  boot_stats <- replicate(B, {
    idx <- sample.int(n, size = n, replace = TRUE)
    truth_b <- df$truth[idx]
    pred_b  <- df$pred[idx]
    
    c(
      rmse = rmse_vec(truth_b, pred_b),
      mae  = mae_vec(truth_b, pred_b),
      rsq  = rsq_vec(truth_b, pred_b)
    )
  })
  
  boot_stats <- t(boot_stats) %>% as.data.frame()
  
  tibble(
    metric = c("rmse", "mae", "rsq"),
    ci_low = c(
      quantile(boot_stats$rmse, probs = alpha_low,  na.rm = TRUE),
      quantile(boot_stats$mae,  probs = alpha_low,  na.rm = TRUE),
      quantile(boot_stats$rsq,  probs = alpha_low,  na.rm = TRUE)
    ),
    ci_high = c(
      quantile(boot_stats$rmse, probs = alpha_high, na.rm = TRUE),
      quantile(boot_stats$mae,  probs = alpha_high, na.rm = TRUE),
      quantile(boot_stats$rsq,  probs = alpha_high, na.rm = TRUE)
    )
  )
}

model_performance_with_ci <- function(name, df_preds, B = 1000, conf = 0.95) {
  pts <- point_metrics(df_preds)
  ci  <- bootstrap_ci(df_preds, B = B, conf = conf)
  
  left_join(pts, ci, by = "metric") %>%
    mutate(model = name) %>%
    select(model, metric, estimate, ci_low, ci_high)
}

tune_and_eval <- function(spec, name, rec, grid = NULL, B_boot = 1000){
  # General function that prepares recipe, generates grid (if needed), executes tune_grid, selects by RMSE and evaluates on filtered test.
  prep_rec <- prep(rec, training = train_df, retain = TRUE)             # Prepares the recipe with train_df to obtain processed design
  # [CHANGE] Uses ONLY predictors (excludes id roles) and separates numeric for SVM
  x_all <- juice(prep_rec, all_predictors())                            # Data frame of predictors after preprocessing
  x_num <- dplyr::select(x_all, where(is.numeric))                      # Numeric subset (required for SVM sigest)
  
  # Builds grid if not provided
  if (is.null(grid)) {
    params_default <- tryCatch(parameters(spec) %>% finalize(x_all),
                               error = function(e) parameters(spec))    # Finalizes ranges with x_all; if fails, uses base parameters
    
    if (inherits(spec, "linear_reg")) {
      grid <- grid_regular(penalty(range = c(-6, 1)), levels = 20)      # Logarithmic grid of 20 points for lambda
      
    } else if (inherits(spec, "decision_tree")) {
      grid <- grid_regular(cost_complexity(), tree_depth(), min_n(),
                           levels = c(6, 6, 6))                         # Reuses extensive grid for trees
      
    } else if (inherits(spec, "rand_forest")) {
      grid <- grid_latin_hypercube(params_default, size = 25)           # LHC to explore mtry and min_n
      
    } else if (inherits(spec, "boost_tree")) {
      grid <- grid_latin_hypercube(params_default, size = 40)           # Moderate LHC for boosting
      
    } else if (inherits(spec, "svm_rbf")) {
      # [SVM OPTIMIZATION] Expand ranges with update() + finalize()
      params_svm <- parameters(spec) %>%
        update(
          cost = cost(range = c(-5, 10), trans = log2_trans()),           # 2^-5 (0.03) to 2^10 (1024)
          rbf_sigma = rbf_sigma(range = c(-4, -0.5), trans = log10_trans())  # 10^-4 to 10^-0.5 (~0.316)
        ) %>%
        finalize(x_num)  # Adjusts sigma with sigest() within expanded range
      
      grid <- grid_regular(params_svm, levels = 20)  # 400 combinations (20×20)
      
    } else if (inherits(spec, "mars")) {
      grid <- grid_regular(
        num_terms(range = c(5L, 60L)),
        prod_degree(range = c(1L, 2L)),
        prune_method(values = c("backward", "none")),
        levels = c(12, 2, 2)
      )
      
    } else {
      grid <- grid_latin_hypercube(params_default, size = 20)           # Default option for new models
    }
  }
  
  wf <- workflow() %>% add_model(spec) %>% add_recipe(rec)              # Builds workflow with specification and appropriate recipe
  
  res <- tune_grid(
    wf, resamples = cv_folds,
    grid = grid, metrics = metrics, control = ctrl                      # Executes CV with parallelization and defined metrics
  )
  
  best <- select_best(res, metric = "rmse")                             # Selects hyperparameters that minimize RMSE
  wf_final <- finalize_workflow(wf, best)                               # Finalizes workflow with optimal parameters
  
  fit_train <- fit(wf_final, train_df)                                  # Fits final model on entire training set
  
  preds <- predict(fit_train, test_df) %>%
    bind_cols(test_df %>% select(acsc_100mil_hab, y_lag1)) %>%
    transmute(
      truth = acsc_100mil_hab,
      pred  = .pred
    )
  
  # [FIXED] Calculate metrics using transformed columns
  test_metrics <- tibble(
    metric = c("rmse", "mae", "rsq"),
    estimate = c(
      rmse_vec(preds$truth, preds$pred),
      mae_vec(preds$truth, preds$pred),
      rsq_vec(preds$truth, preds$pred)
    )
  )
  
  # [NEW] Calculate confidence intervals via bootstrap
  perf_with_ci <- model_performance_with_ci(name, preds, B = B_boot)
  
  tibble(
    model = name,
    metric = test_metrics$metric,
    estimate = test_metrics$estimate
  ) %>%
    list(
      leaderboard = .,
      resamples   = res,
      best_params = best,
      final_fit   = fit_train,
      performance_ci = perf_with_ci  # [NEW] Metrics with CI included
    )                                                                  # Returns list with results (ranking, resamples, parameters, final fit)
}

tune_and_eval_xgb <- function(spec, name, rec, grid_init, iter_bayes = 30, B_boot = 1000){
  wf <- workflow() %>%
    add_model(spec) %>%
    add_recipe(rec)
  
  res_initial <- tune_grid(
    wf,
    resamples = cv_folds,
    grid = grid_init,
    metrics = metrics,
    control = ctrl
  )
  
  ctrl_bayes <- control_bayes(
    verbose = TRUE,                  # Shows progress in console
    no_improve = 10,                 # Stops if 10 iterations don't improve
    parallel_over = "resamples",     # Parallelizes by resample using active cluster
    save_pred = TRUE                 # Stores predictions from each iteration
  )
  
  res_bayes <- tune_bayes(
    wf,
    resamples = cv_folds,
    metrics = metrics,
    initial  = res_initial,          # Uses results from the grid as initial history
    iter     = iter_bayes,           # Number of Bayesian iterations (default 30, uses 40 in execution)
    control  = ctrl_bayes
  )
  
  # Select final hyperparameters with RMSE metric
  best <- select_best(res_bayes, metric = "rmse")                       # Chooses configuration with best RMSE
  
  wf_final <- finalize_workflow(wf, best)                               # Finalizes workflow with selected hyperparameters
  
  # Final fit on entire train_df (same logic as original code)
  fit_train <- fit(wf_final, train_df)                                  # Fits final model with entire training set
  
  # Prediction on test and just filtering (only rows with real y_lag1)
  preds <- predict(fit_train, test_df) %>%
    bind_cols(test_df %>% select(acsc_100mil_hab, y_lag1)) %>%
    transmute(
      truth = acsc_100mil_hab,
      pred  = .pred
    )
  
  # [FIXED] Calculate metrics using transformed columns
  test_metrics <- tibble(
    metric = c("rmse", "mae", "rsq"),
    estimate = c(
      rmse_vec(preds$truth, preds$pred),
      mae_vec(preds$truth, preds$pred),
      rsq_vec(preds$truth, preds$pred)
    )
  )
  
  # [NEW] Calculate confidence intervals via bootstrap
  perf_with_ci <- model_performance_with_ci(name, preds, B = B_boot)
  
  tibble(
    model    = name,
    metric   = test_metrics$metric,
    estimate = test_metrics$estimate
  ) %>%
    list(
      leaderboard       = .,
      resamples_initial = res_initial,
      resamples_bayes   = res_bayes,
      best_params       = best,
      final_fit         = fit_train,
      performance_ci    = perf_with_ci  # [NEW] Metrics with CI included
    )
}

# ---- 7) Execute all models (using centralized lists) ----
library(beepr)
library(tictoc)

tic(); out_lasso <- tune_and_eval(specs_list$lasso, "Lasso", recipes_list$lasso, grid = NULL); toc()
print(out_lasso$leaderboard)

tic(); out_ridge <- tune_and_eval(specs_list$ridge, "Ridge", recipes_list$ridge, grid = NULL); toc()
print(out_ridge$leaderboard)

tic(); out_svm   <- tune_and_eval(specs_list$svm, "SVM_RBF", recipes_list$svm, grid = NULL); toc()
beep(3)
print(out_svm$leaderboard)

tic(); out_tree  <- tune_and_eval(specs_list$tree, "DecisionTree", recipes_list$tree, grid = NULL); toc()
print(out_tree$leaderboard)

tic(); out_xgb_default <- tune_and_eval_xgb(
  spec = specs_list$xgb,
  name = "XGBoost_default",
  rec  = recipes_list$xgb,
  grid_init  = grid_xgb_default,
  iter_bayes = 40
); toc()
print(out_xgb_default$leaderboard)

tic(); out_mars  <- tune_and_eval(specs_list$mars, "MARS", recipes_list$mars, grid = NULL); toc()
print(out_mars$leaderboard)

tic(); out_rf    <- tune_and_eval(specs_list$rf, "RandomForest", recipes_list$rf, grid = NULL); toc()
beep(3)
print(out_rf$leaderboard)

# ---- 8) Final leaderboard by RMSE (test) ----
# [CHANGE] Naive baseline using real y_lag1 from TEST (same subset)
baseline_preds <- test_df %>%
  transmute(
    truth = acsc_100mil_hab,
    pred  = y_lag1
  )

# [FIXED] Calculate metrics using correct columns
baseline_metrics <- tibble(
  metric = c("rmse", "mae", "rsq"),
  estimate = c(
    rmse_vec(baseline_preds$truth, baseline_preds$pred),
    mae_vec(baseline_preds$truth, baseline_preds$pred),
    rsq_vec(baseline_preds$truth, baseline_preds$pred)
  )
)

# [NEW] Calculate CI for naive baseline
baseline_perf_ci <- model_performance_with_ci("Naive_lag1", baseline_preds, B = 1000)

out_naive <- list(
  leaderboard = tibble(
    model    = "Naive_lag1",
    metric   = baseline_metrics$metric,
    estimate = baseline_metrics$estimate
  ),
  resamples   = NULL,                                                   # Baseline does not perform CV
  best_params = NULL,
  final_fit   = NULL,                                                    # No fit to save
  performance_ci = baseline_perf_ci  # [NEW] Baseline CI
)

leaderboard <- bind_rows(
  out_lasso$leaderboard,
  out_ridge$leaderboard,
  out_tree$leaderboard,
  out_rf$leaderboard,
  out_xgb_default$leaderboard,
  out_svm$leaderboard,
  out_naive$leaderboard,
  out_mars$leaderboard
) %>%
  filter(metric %in% c("rmse", "mae", "rsq")) %>%                      # [CORREGIDO] Usar %in% en lugar de ==
  arrange(metric, estimate)                                             # Orders by metric and then by value

print(leaderboard, n=35)                                                # Shows the complete table up to 35 rows

# [NEW] Consolidate performance table with IC from all models
perf_all <- bind_rows(
  out_lasso$performance_ci,
  out_ridge$performance_ci,
  out_tree$performance_ci,
  out_rf$performance_ci,
  out_xgb_default$performance_ci,
  out_svm$performance_ci,
  out_mars$performance_ci,
  out_naive$performance_ci
)

print(perf_all, n = nrow(perf_all))                                   # Shows all rows with metrics and intervals

workspace_suffix <- switch(workspace_choice,
                           "1" = "full_623vars_dataset",                # Suffix for complete dataset results
                           "2" = "reduced_dataset"                      # Suffix for reduced dataset
)

# ---- 9) Save results ----
dir.create("results", showWarnings = FALSE, recursive = TRUE)           # Creates results folder if not exists

# select objects starting with 'out_' from global environment
objs <- ls(pattern = "^out_", envir = .GlobalEnv)                        # Identifies all result objects

# if none, fail explicitly
if (length(objs) == 0) stop("No objects starting with 'out_' in .GlobalEnv")  # Prevents saving empty files

# save
outfile <- sprintf("results/2_results_leaderboard_%s_%s.RData",
                   workspace_suffix, format(Sys.Date(), "%d-%m-%Y"))    # Dynamic name with suffix and current date

save(list = objs, file = outfile)                                      # Persists all out_* objects for posterior analysis

# ---- 10) Extract optimal configurations and RMSE per resample ----

# Helper to extract RMSE per resample from optimal configuration
extract_optimal_config_rmse <- function(out_obj, model_name) {
  # For naive without resamples
  if (is.null(out_obj$resamples)) {
    return(NULL)
  }
  
  # Identify optimal configuration
  best_config <- out_obj$best_params
  
  # Extract CV metrics
  cv_metrics <- collect_metrics(out_obj$resamples, summarize = FALSE)
  
  # Filter by optimal configuration and RMSE
  optimal_rmse <- cv_metrics %>%
    filter(.metric == "rmse") %>%
    inner_join(best_config, by = names(best_config)) %>%
    select(id, .estimate) %>%
    rename(resample = id, rmse = .estimate) %>%
    mutate(model = model_name)
  
  return(optimal_rmse)
}

# Special helper for XGBoost with Bayesian optimization
extract_optimal_config_rmse_xgb <- function(out_obj, model_name) {
  best_config <- out_obj$best_params
  
  # Use resamples_bayes instead of resamples
  cv_metrics <- collect_metrics(out_obj$resamples_bayes, summarize = FALSE)
  
  optimal_rmse <- cv_metrics %>%
    filter(.metric == "rmse") %>%
    inner_join(best_config, by = names(best_config)) %>%
    select(id, .estimate) %>%
    rename(resample = id, rmse = .estimate) %>%
    mutate(model = model_name)
  
  return(optimal_rmse)
}

# [NEW] Helper to calculate Naive RMSE in each CV fold
extract_naive_cv_rmse <- function(model_name = "Naive_lag1") {
  # Calculate RMSE of y_lag1 in each validation fold
  naive_rmse <- purrr::map_dfr(cv_folds$splits, function(split) {
    # Extract assessment (validation) data
    val_data <- rsample::assessment(split)
    
    # Calculate RMSE using y_lag1 as prediction
    rmse_val <- rmse_vec(val_data$acsc_100mil_hab, val_data$y_lag1)
    
    tibble(
      resample = split$id,
      rmse = rmse_val,
      model = model_name
    )
  })
  
  # Add fold IDs manually
  naive_rmse$resample <- names(cv_folds$splits)
  
  return(naive_rmse)
}

# Extract for each model
rmse_by_resample_list <- list(
  lasso = extract_optimal_config_rmse(out_lasso, "Lasso"),
  ridge = extract_optimal_config_rmse(out_ridge, "Ridge"),
  tree  = extract_optimal_config_rmse(out_tree, "DecisionTree"),
  rf    = extract_optimal_config_rmse(out_rf, "RandomForest"),
  xgb   = extract_optimal_config_rmse_xgb(out_xgb_default, "XGBoost_default"),
  svm   = extract_optimal_config_rmse(out_svm, "SVM_RBF"),
  mars  = extract_optimal_config_rmse(out_mars, "MARS"),
  naive = extract_naive_cv_rmse("Naive_lag1")  # [NEW] Add Naive
)

# Consolidate in single dataframe
rmse_by_resample <- bind_rows(rmse_by_resample_list)

# Calculate descriptive statistics per model (mean, sd, CV IC)
rmse_cv_summary <- rmse_by_resample %>%
  group_by(model) %>%
  summarise(
    n_folds = n(),
    rmse_mean = mean(rmse, na.rm = TRUE),
    rmse_sd = sd(rmse, na.rm = TRUE),
    rmse_se = rmse_sd / sqrt(n_folds),
    # 95% IC for CV mean (assuming normality)
    cv_ci_low = rmse_mean - qt(0.975, df = n_folds - 1) * rmse_se,
    cv_ci_high = rmse_mean + qt(0.975, df = n_folds - 1) * rmse_se
  ) %>%
  ungroup()

# Combine with test IC (already calculated in performance_ci)
test_ic_summary <- perf_all %>%
  filter(metric == "rmse") %>%
  select(model, 
         test_estimate = estimate, 
         test_ci_low = ci_low, 
         test_ci_high = ci_high)

# Consolidated table: CV + Test
performance_summary <- rmse_cv_summary %>%
  left_join(test_ic_summary, by = "model") %>%
  select(model, 
         # CV
         n_folds, rmse_mean, rmse_sd, cv_ci_low, cv_ci_high,
         # Test
         test_estimate, test_ci_low, test_ci_high)

# Extract optimal configurations in readable format
optimal_configs <- tibble(
  model = c("Lasso", "Ridge", "DecisionTree", "RandomForest", 
            "XGBoost_default", "SVM_RBF", "MARS", "Naive_lag1"),  # [NEW] Add Naive
  config = list(
    out_lasso$best_params,
    out_ridge$best_params,
    out_tree$best_params,
    out_rf$best_params,
    out_xgb_default$best_params,
    out_svm$best_params,
    out_mars$best_params,
    tibble(note = "No hyperparameters (baseline)")  # [NEW] Naive has no hyperparameters
  )
) %>%
  unnest_wider(config)

# Save results
writexl::write_xlsx(
  list(
    optimal_configs = optimal_configs,
    rmse_by_fold = rmse_by_resample,
    performance_summary = performance_summary
  ),
  path = paste0("results/model_diagnostics_", workspace_suffix, ".xlsx")
)

writexl::write_xlsx(
  perf_all,
  path = paste0("results/leaderboard_", workspace_suffix, ".xlsx")
)

cat("\n=== Model diagnostics saved in:", 
    paste0("results/model_diagnostics_", workspace_suffix, ".xlsx"), "===\n")
cat("  - optimal_configs: Optimal hyperparameters\n")
cat("  - rmse_by_fold: RMSE per CV fold\n")
cat("  - performance_summary: CV (mean ± IC) + Test (estimate + bootstrap IC)\n\n")
cat("=== Leaderboard with IC saved in:", 
    paste0("results/leaderboard_", workspace_suffix, ".xlsx"), "===\n")

# Show summary table in console
cat("\n=== Performance summary (CV + Test) ===\n")
print(performance_summary, n = Inf)

# ---- 11) Final evaluation on test (holdout) ----
full_df <- bind_rows(train_df, test_df)

analysis_idx   <- which(full_df$year %in% train_years)
assessment_idx <- which(full_df$year %in% test_years)

final_split <- rsample::make_splits(
  list(analysis = analysis_idx, assessment = assessment_idx),
  data = full_df
)

best_rf <- select_best(out_rf$resamples, "rmse")
wf_rf   <- workflow() %>%
  add_recipe(recipes_list$rf) %>%  # Uses the recipe centralizada
  add_model(specs_list$rf) %>%
  finalize_workflow(best_rf)

final_fit_rf <- last_fit(wf_rf, split = final_split, metrics = metrics)
collect_metrics(final_fit_rf)
# collect_predictions(final_fit_rf)





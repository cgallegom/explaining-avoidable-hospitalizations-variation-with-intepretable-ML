# Trains and tunes Lasso, Ridge, decision tree, random forest, XGBoost, SVM-RBF and MARS.
# Run once with workspace_choice = 1 (full set) and once with 2 (selected set).
# Output: results/2_results_leaderboard_*.RData, results/leaderboard_*.xlsx,
#         results/model_diagnostics_*.xlsx

library(tidyverse)
library(tidymodels)
library(workflowsets)
library(glmnet)
library(rpart)
library(ranger)
library(xgboost)
library(kernlab)
library(doParallel)
library(earth)
library(tictoc)
library(beepr)

workspace_choice <- 1  # 1 = full feature set, 2 = selected set

switch(workspace_choice,
       "1" = data <-readRDS("data/0_1_filteredVars.RDS"),
       "2" = load("data/1_workspace_feat_selection_623Vars07-11-2025.RData"),
       stop("Opcion invalida: workspace_choice debe ser 1 o 2.")
)

set.seed(2025)

# The lag is built before the split, so 2023 keeps its 2022 value
data <- data %>%
  arrange(eap_anonym_cod, year) %>%
  group_by(eap_anonym_cod) %>%
  mutate(y_lag1 = dplyr::lag(acsc_100mil_hab, 1)) %>%
  ungroup()

# Temporal split by complete years
years <- sort(unique(data$year))
cut_idx <- floor(length(years) * 0.90)
train_years <- years[seq_len(cut_idx)]
test_years  <- years[(cut_idx + 1):length(years)]

train_df <- data %>% filter(year %in% train_years)
test_df  <- data %>% filter(year %in% test_years)

# Predictors
if (workspace_choice == 2) {
  all_cols   <- names(data)
  predictors <- intersect(sel_all, all_cols)
  predictors <- unique(c(predictors, "y_lag1"))
} else {
  all_cols   <- names(data)
  predictors <- unique(c(all_cols, "y_lag1"))
}

train_df <- train_df %>%
  select(all_of(c("acsc_100mil_hab","eap_anonym_cod","year", predictors)))
test_df  <- test_df  %>%
  select(all_of(c("acsc_100mil_hab","eap_anonym_cod","year", predictors)))

# Expanding-origin folds
train_years_avail <- sort(unique(train_df$year))

K <- min(5, length(train_years_avail) - 1)

val_years <- tail(train_years_avail[train_years_avail > min(train_years_avail)], K)

if (length(val_years) == 0) {
  stop("No hay años suficientes para CV después de filtrar por y_lag1.")
}

cv_splits <- purrr::map(val_years, function(y) {
  analysis_idx   <- which(train_df$year <= (y - 1))
  assessment_idx <- which(train_df$year == y)
  if (length(analysis_idx) == 0L) stop("Split sin filas de análisis para el año ", y, ".")
  if (length(assessment_idx) == 0L) stop("Split sin filas de validación para el año ", y, ".")
  rsample::make_splits(
    list(analysis = analysis_idx, assessment = assessment_idx),
    data = train_df
  )
})

cv_folds <- rsample::manual_rset(
  splits = cv_splits,
  ids    = paste0("year_", val_years)
)

metrics <- yardstick::metric_set(rmse, mae, rsq)
cl <- makeCluster(parallel::detectCores() - 1)
registerDoParallel(cl)
ctrl    <- control_grid(save_pred = TRUE, parallel_over = "resamples")

# Recipes

rec_linear_svm <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%
  step_impute_median(all_numeric_predictors()) %>%
  step_unknown(all_nominal_predictors()) %>%
  step_novel(all_nominal_predictors()) %>%
  step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%
  step_zv(all_predictors()) %>%
  step_normalize(all_numeric_predictors())

rec_tree_factors <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%
  step_impute_median(all_numeric_predictors()) %>%
  step_unknown(all_nominal_predictors()) %>%
  step_novel(all_nominal_predictors()) %>%
  step_other(all_nominal_predictors(), threshold = 0.01) %>%
  step_zv(all_predictors())

rec_xgb_numeric <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%
  step_impute_median(all_numeric_predictors()) %>%
  step_unknown(all_nominal_predictors()) %>%
  step_novel(all_nominal_predictors()) %>%
  step_other(all_nominal_predictors(), threshold = 0.01) %>%
  step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%
  step_zv(all_predictors())

rec_mars_scaled <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%
  step_impute_median(all_numeric_predictors()) %>%
  step_unknown(all_nominal_predictors()) %>%
  step_novel(all_nominal_predictors()) %>%
  step_other(all_nominal_predictors(), threshold = 0.01) %>%
  step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%
  step_normalize(all_numeric_predictors()) %>%
  step_zv(all_predictors())

# Model specifications

spec_lasso <- linear_reg(penalty = tune(), mixture = 1) %>%
  set_engine("glmnet", standardize = FALSE)

spec_ridge <- linear_reg(penalty = tune(), mixture = 0) %>%
  set_engine("glmnet", standardize = FALSE)

spec_tree <- decision_tree(
  cost_complexity = tune(), tree_depth = tune(), min_n = tune()
) %>% set_engine("rpart") %>% set_mode("regression")

spec_rf <- rand_forest(
  mtry = tune(),
  min_n = tune(),
  trees = 1000
) %>%
  set_engine("ranger", importance = "impurity") %>%
  set_mode("regression")

spec_xgb <- boost_tree(
  trees          = tune(),
  tree_depth     = tune(),
  learn_rate     = tune(),
  loss_reduction = tune(),
  min_n          = tune(),
  sample_size    = tune(),
  mtry           = tune()
) %>%
  set_engine("xgboost") %>%
  set_mode("regression")

spec_svm <- svm_rbf(cost = tune(), rbf_sigma = tune()) %>%
  set_engine("kernlab") %>% set_mode("regression")

spec_mars <- mars(
  num_terms   = tune(),
  prod_degree = tune(),
  prune_method = tune()
) %>% set_engine("earth") %>% set_mode("regression")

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

# Ranges that depend on the data

prep_recipe_for_finalize <- function(rec) {
  prep_rec <- prep(rec, training = train_df, retain = TRUE)
  x_all <- juice(prep_rec, all_predictors())
  x_num <- dplyr::select(x_all, where(is.numeric))
  list(x_all = x_all, x_num = x_num)
}

x_rf <- prep_recipe_for_finalize(recipes_list$rf)
params_rf <- tune::extract_parameter_set_dials(spec_rf) %>%
  finalize(x_rf$x_all)
grid_rf <- grid_latin_hypercube(params_rf, size = 40)

prep_rec_xgb <- prep(recipes_list$xgb, training = train_df, retain = TRUE)
x_xgb_baked <- bake(prep_rec_xgb, new_data = NULL, all_predictors())

params_xgb_default <- tune::extract_parameter_set_dials(spec_xgb) %>%
  finalize(x_xgb_baked)

grid_xgb_default <- grid_latin_hypercube(params_xgb_default, size = 200)

# Tuning, selection and test evaluation

# Bootstrap intervals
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
  prep_rec <- prep(rec, training = train_df, retain = TRUE)
  x_all <- juice(prep_rec, all_predictors())
  x_num <- dplyr::select(x_all, where(is.numeric))

  if (is.null(grid)) {
    params_default <- tryCatch(parameters(spec) %>% finalize(x_all),
                               error = function(e) parameters(spec))

    if (inherits(spec, "linear_reg")) {
      grid <- grid_regular(penalty(range = c(-6, 1)), levels = 20)

    } else if (inherits(spec, "decision_tree")) {
      grid <- grid_regular(cost_complexity(), tree_depth(), min_n(),
                           levels = c(6, 6, 6))

    } else if (inherits(spec, "rand_forest")) {
      grid <- grid_latin_hypercube(params_default, size = 25)

    } else if (inherits(spec, "boost_tree")) {
      grid <- grid_latin_hypercube(params_default, size = 40)

    } else if (inherits(spec, "svm_rbf")) {
      params_svm <- parameters(spec) %>%
        update(
          cost = cost(range = c(-5, 10), trans = log2_trans()),
          rbf_sigma = rbf_sigma(range = c(-4, -0.5), trans = log10_trans())
        ) %>%
        finalize(x_num)

      grid <- grid_regular(params_svm, levels = 20)

    } else if (inherits(spec, "mars")) {
      grid <- grid_regular(
        num_terms(range = c(5L, 60L)),
        prod_degree(range = c(1L, 2L)),
        prune_method(values = c("backward", "none")),
        levels = c(12, 2, 2)
      )

    } else {
      grid <- grid_latin_hypercube(params_default, size = 20)
    }
  }

  wf <- workflow() %>% add_model(spec) %>% add_recipe(rec)

  res <- tune_grid(
    wf, resamples = cv_folds,
    grid = grid, metrics = metrics, control = ctrl
  )

  best <- select_best(res, metric = "rmse")
  wf_final <- finalize_workflow(wf, best)

  fit_train <- fit(wf_final, train_df)

  preds <- predict(fit_train, test_df) %>%
    bind_cols(test_df %>% select(acsc_100mil_hab, y_lag1)) %>%
    transmute(
      truth = acsc_100mil_hab,
      pred  = .pred
    )

  test_metrics <- tibble(
    metric = c("rmse", "mae", "rsq"),
    estimate = c(
      rmse_vec(preds$truth, preds$pred),
      mae_vec(preds$truth, preds$pred),
      rsq_vec(preds$truth, preds$pred)
    )
  )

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
      performance_ci = perf_with_ci
    )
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
    verbose = TRUE,
    no_improve = 10,
    parallel_over = "resamples",
    save_pred = TRUE
  )

  res_bayes <- tune_bayes(
    wf,
    resamples = cv_folds,
    metrics = metrics,
    initial  = res_initial,
    iter     = iter_bayes,
    control  = ctrl_bayes
  )

  best <- select_best(res_bayes, metric = "rmse")

  wf_final <- finalize_workflow(wf, best)

  fit_train <- fit(wf_final, train_df)

  preds <- predict(fit_train, test_df) %>%
    bind_cols(test_df %>% select(acsc_100mil_hab, y_lag1)) %>%
    transmute(
      truth = acsc_100mil_hab,
      pred  = .pred
    )

  test_metrics <- tibble(
    metric = c("rmse", "mae", "rsq"),
    estimate = c(
      rmse_vec(preds$truth, preds$pred),
      mae_vec(preds$truth, preds$pred),
      rsq_vec(preds$truth, preds$pred)
    )
  )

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
      performance_ci    = perf_with_ci
    )
}

# Fit all models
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

# Leaderboard
baseline_preds <- test_df %>%
  transmute(
    truth = acsc_100mil_hab,
    pred  = y_lag1
  )

baseline_metrics <- tibble(
  metric = c("rmse", "mae", "rsq"),
  estimate = c(
    rmse_vec(baseline_preds$truth, baseline_preds$pred),
    mae_vec(baseline_preds$truth, baseline_preds$pred),
    rsq_vec(baseline_preds$truth, baseline_preds$pred)
  )
)

baseline_perf_ci <- model_performance_with_ci("Naive_lag1", baseline_preds, B = 1000)

out_naive <- list(
  leaderboard = tibble(
    model    = "Naive_lag1",
    metric   = baseline_metrics$metric,
    estimate = baseline_metrics$estimate
  ),
  resamples   = NULL,
  best_params = NULL,
  final_fit   = NULL,
  performance_ci = baseline_perf_ci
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
  filter(metric %in% c("rmse", "mae", "rsq")) %>%
  arrange(metric, estimate)

print(leaderboard, n=35)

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

print(perf_all, n = nrow(perf_all))

workspace_suffix <- switch(workspace_choice,
                           "1" = "full_623vars_dataset",
                           "2" = "reduced_dataset"
)

# Save results
dir.create("results", showWarnings = FALSE, recursive = TRUE)

objs <- ls(pattern = "^out_", envir = .GlobalEnv)

if (length(objs) == 0) stop("No hay objetos que empiecen por 'out_' en .GlobalEnv")

outfile <- sprintf("results/2_results_leaderboard_%s_%s.RData",
                   workspace_suffix, format(Sys.Date(), "%d-%m-%Y"))

save(list = objs, file = outfile)

# Best configurations and RMSE by fold

extract_optimal_config_rmse <- function(out_obj, model_name) {
  if (is.null(out_obj$resamples)) {
    return(NULL)
  }

  best_config <- out_obj$best_params

  cv_metrics <- collect_metrics(out_obj$resamples, summarize = FALSE)

  optimal_rmse <- cv_metrics %>%
    filter(.metric == "rmse") %>%
    inner_join(best_config, by = names(best_config)) %>%
    select(id, .estimate) %>%
    rename(resample = id, rmse = .estimate) %>%
    mutate(model = model_name)

  return(optimal_rmse)
}

extract_optimal_config_rmse_xgb <- function(out_obj, model_name) {
  best_config <- out_obj$best_params

  cv_metrics <- collect_metrics(out_obj$resamples_bayes, summarize = FALSE)

  optimal_rmse <- cv_metrics %>%
    filter(.metric == "rmse") %>%
    inner_join(best_config, by = names(best_config)) %>%
    select(id, .estimate) %>%
    rename(resample = id, rmse = .estimate) %>%
    mutate(model = model_name)

  return(optimal_rmse)
}

extract_naive_cv_rmse <- function(model_name = "Naive_lag1") {
  # Fold ids are taken from the rset
  purrr::map2_dfr(cv_folds$splits, cv_folds$id, function(split, fold_id) {
    val_data <- rsample::assessment(split)

    tibble(
      resample = fold_id,
      rmse     = rmse_vec(val_data$acsc_100mil_hab, val_data$y_lag1),
      model    = model_name
    )
  })
}

rmse_by_resample_list <- list(
  lasso = extract_optimal_config_rmse(out_lasso, "Lasso"),
  ridge = extract_optimal_config_rmse(out_ridge, "Ridge"),
  tree  = extract_optimal_config_rmse(out_tree, "DecisionTree"),
  rf    = extract_optimal_config_rmse(out_rf, "RandomForest"),
  xgb   = extract_optimal_config_rmse_xgb(out_xgb_default, "XGBoost_default"),
  svm   = extract_optimal_config_rmse(out_svm, "SVM_RBF"),
  mars  = extract_optimal_config_rmse(out_mars, "MARS"),
  naive = extract_naive_cv_rmse("Naive_lag1")
)

rmse_by_resample <- bind_rows(rmse_by_resample_list)

rmse_cv_summary <- rmse_by_resample %>%
  group_by(model) %>%
  summarise(
    n_folds = n(),
    rmse_mean = mean(rmse, na.rm = TRUE),
    rmse_sd = sd(rmse, na.rm = TRUE),
    rmse_se = rmse_sd / sqrt(n_folds),
    cv_ci_low = rmse_mean - qt(0.975, df = n_folds - 1) * rmse_se,
    cv_ci_high = rmse_mean + qt(0.975, df = n_folds - 1) * rmse_se
  ) %>%
  ungroup()

test_ic_summary <- perf_all %>%
  filter(metric == "rmse") %>%
  select(model,
         test_estimate = estimate,
         test_ci_low = ci_low,
         test_ci_high = ci_high)

performance_summary <- rmse_cv_summary %>%
  left_join(test_ic_summary, by = "model") %>%
  select(model,
         n_folds, rmse_mean, rmse_sd, cv_ci_low, cv_ci_high,
         test_estimate, test_ci_low, test_ci_high)

optimal_configs <- tibble(
  model = c("Lasso", "Ridge", "DecisionTree", "RandomForest",
            "XGBoost_default", "SVM_RBF", "MARS", "Naive_lag1"),
  config = list(
    out_lasso$best_params,
    out_ridge$best_params,
    out_tree$best_params,
    out_rf$best_params,
    out_xgb_default$best_params,
    out_svm$best_params,
    out_mars$best_params,
    tibble(note = "No hyperparameters (baseline)")
  )
) %>%
  unnest_wider(config)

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

cat("\n=== Diagnósticos de modelos guardados en:",
    paste0("results/model_diagnostics_", workspace_suffix, ".xlsx"), "===\n")
cat("  - optimal_configs: Hiperparámetros óptimos\n")
cat("  - rmse_by_fold: RMSE de cada fold de CV\n")
cat("  - performance_summary: CV (media ± IC) + Test (estimate + IC bootstrap)\n\n")
cat("=== Leaderboard con IC guardado en:",
    paste0("results/leaderboard_", workspace_suffix, ".xlsx"), "===\n")

cat("\n=== Resumen de performance (CV + Test) ===\n")
print(performance_summary, n = Inf)

# Holdout evaluation
full_df <- bind_rows(train_df, test_df)

analysis_idx   <- which(full_df$year %in% train_years)
assessment_idx <- which(full_df$year %in% test_years)

final_split <- rsample::make_splits(
  list(analysis = analysis_idx, assessment = assessment_idx),
  data = full_df
)

best_rf <- select_best(out_rf$resamples, metric = "rmse")
wf_rf   <- workflow() %>%
  add_recipe(recipes_list$rf) %>%
  add_model(specs_list$rf) %>%
  finalize_workflow(best_rf)

final_fit_rf <- last_fit(wf_rf, split = final_split, metrics = metrics)
collect_metrics(final_fit_rf)

stopCluster(cl)
registerDoSEQ()

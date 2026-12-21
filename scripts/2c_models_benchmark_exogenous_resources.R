# As 2b, adding the provider-resource covariates.
# Input:  data/0_1_filteredVars.RDS, variable_analysis.xlsx
# Output: data/2_results_leaderboard_benchmark-recursos.RData,
#         results/leaderboard_benchmark-recursos.xlsx, results/VarImp_benchmark-recursos.xlsx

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
library(readxl)

data <- readRDS("data/0_1_filteredVars.RDS")
variable_analysis <- read_excel("variable_analysis.xlsx")

variable_analysis <- variable_analysis %>%
  mutate(variable_group = case_when(
    variable_group %in% c("Accessibility indicators", "Longitudinality indicators") ~  "Quality indicators",
    variable_group %in% c("Referrals") ~  "Service utilization",
    TRUE ~ variable_group
  ))

table(variable_analysis$variable_group)

# Need-side covariates and provider resources
vars <- variable_analysis %>%
  filter(variable_group %in% c("ACSC outcomes",
                                "Administrative/Geographic",
                                "Medical history / clinical record",
                                "Provider resources",
                                "Population and socioeconomic characteristics"))

table(vars$variable_group)

vars <- vars %>%
  pull(cleaned_name) %>%
  unique()

data <- data %>%
  select(any_of(vars)) %>%
  select(-any_of("y_lag1"))

dir.create("data",    showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

set.seed(2025)

# Temporal split by complete years
years <- sort(unique(data$year))
cut_idx <- floor(length(years) * 0.90)
train_years <- years[seq_len(cut_idx)]
test_years  <- years[(cut_idx + 1):length(years)]

train_df <- data %>% filter(year %in% train_years)
test_df  <- data %>% filter(year %in% test_years)

# Predictors

# Expanding-origin folds
train_years_avail <- sort(unique(train_df$year))

K <- min(5, length(train_years_avail) - 1)

val_years <- tail(train_years_avail[train_years_avail > min(train_years_avail)], K)

if (length(val_years) == 0) {
  stop("No hay años suficientes para CV.")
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
  step_normalize(all_numeric_predictors()) %>%
  step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%
  step_zv(all_predictors())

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
  step_normalize(all_numeric_predictors()) %>%
  step_other(all_nominal_predictors(), threshold = 0.01) %>%
  step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%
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
  mtry = tune(), min_n = tune(), trees = 1000
) %>% set_engine("ranger", importance = "impurity") %>% set_mode("regression")

spec_xgb <- boost_tree(
  trees = tune(), tree_depth = tune(), learn_rate = tune(),
  loss_reduction = tune(), min_n = tune(),
  sample_size = tune(), mtry = tune()
) %>% set_engine("xgboost") %>% set_mode("regression")

spec_svm <- svm_rbf(cost = tune(), rbf_sigma = tune()) %>%
  set_engine("kernlab") %>% set_mode("regression")

spec_mars <- mars(
  num_terms   = tune(),
  prod_degree = tune(),
  prune_method = tune()
) %>% set_engine("earth") %>% set_mode("regression")

# Tuning, selection and test evaluation
tune_and_eval <- function(spec, name, rec, grid = NULL){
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
      params_svm <- tryCatch(parameters(spec) %>% finalize(x_num),
                             error = function(e) parameters(spec))
      grid <- grid_regular(params_svm, levels = 12)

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
    bind_cols(test_df %>% select(acsc_100mil_hab))

  test_metrics <- metrics(preds, truth = acsc_100mil_hab, estimate = .pred)

  tibble(
    model = name,
    metric = test_metrics$.metric,
    estimate = test_metrics$.estimate
  ) %>%
    list(
      leaderboard = .,
      resamples   = res,
      best_params = best,
      final_fit   = fit_train
    )
}

# Fit all models
tic(); out_lasso <- tune_and_eval(spec_lasso, "Lasso",   rec_linear_svm, grid = NULL); toc()
tic(); out_ridge <- tune_and_eval(spec_ridge, "Ridge",   rec_linear_svm, grid = NULL); toc()

tic(); out_svm   <- tune_and_eval(spec_svm,   "SVM_RBF", rec_linear_svm, grid = NULL); toc()
beep(3)

tic(); out_tree  <- tune_and_eval(spec_tree, "DecisionTree",  rec_tree_factors, grid = NULL); toc()

tic(); out_xgb   <- tune_and_eval(spec_xgb,  "XGBoost",       rec_xgb_numeric,  grid = NULL); toc()
tic(); out_mars  <- tune_and_eval(spec_mars, "MARS",          rec_mars_scaled,  grid = NULL); toc()

tic(); out_rf    <- tune_and_eval(spec_rf,   "RandomForest",  rec_tree_factors, grid = NULL); toc()
beep(3)

# Leaderboard
# No naive row: the lagged outcome is not used here
leaderboard <- bind_rows(
  out_lasso$leaderboard,
  out_ridge$leaderboard,
  out_tree$leaderboard,
  out_rf$leaderboard,
  out_xgb$leaderboard,
  out_svm$leaderboard,
  out_mars$leaderboard
) %>%
  filter(metric %in% c("rmse", "mae", "rsq")) %>%
  arrange(metric, estimate)

print(leaderboard, n = 35)

# Save results
save(
  out_lasso, out_ridge, out_tree, out_rf,
  out_xgb, out_svm, out_mars,
  leaderboard,
  file = paste0("data/2_results_leaderboard_", "benchmark-recursos", ".RData")
)

var_imp <- as.data.frame(out_rf[["final_fit"]][["fit"]][["fit"]][["fit"]][["variable.importance"]])

var_imp <- tibble(
  variable = rownames(var_imp),
  importance = var_imp[, 1]
) %>%
  arrange(desc(importance))

writexl::write_xlsx(var_imp,
                    path = paste0("results/VarImp_", "benchmark-recursos", ".xlsx"))

writexl::write_xlsx(leaderboard,
                    path = paste0("results/leaderboard_", "benchmark-recursos", ".xlsx"))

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
  add_recipe(rec_tree_factors) %>%
  add_model(spec_rf) %>%
  finalize_workflow(best_rf)

final_fit_rf <- last_fit(wf_rf, split = final_split, metrics = metrics)
collect_metrics(final_fit_rf)

stopCluster(cl)
registerDoSEQ()

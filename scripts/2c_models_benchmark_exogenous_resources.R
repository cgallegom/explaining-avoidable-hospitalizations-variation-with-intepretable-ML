# 2c_models_benchmark_exogenous_resources.R - exogenous covariates plus resources.
# As 2b, adding the provider-resources block, to separate the contribution of
# resource endowment from that of process and utilization covariates.
# Inputs:  data/0_1_filteredVars.RDS, variable_analysis.xlsx
# Outputs: data/2_results_leaderboard_benchmark-recursos.RData,
#          results/leaderboard_benchmark-recursos.xlsx,
#          results/VarImp_benchmark-recursos.xlsx

library(tidyverse)
library(tidymodels)    # recipes, parsnip, rsample, tune, yardstick
library(workflowsets)
library(glmnet)        # ridge
library(rpart)         # decision tree
library(ranger)        # random forest
library(xgboost)       # xgboost
library(kernlab)       # svm
library(doParallel)    # parallel processing
library(earth)         # MARS (Multivariate Adaptive Regression Splines)
library(tictoc)
library(beepr)
library(readxl)

# ---- Carga de workspace ----
# OBJETIVO: Crear modelos de BENCHMARK para EAP usando variables EXÓGENAS al
# rendimiento de los equipos más el bloque de recursos del proveedor. Estas
# variables sirven como predictores agnósticos al desempeño del EAP, permitiendo
# comparaciones justas entre equipos.
# Se excluyen variables endógenas (y_lag1, indicadores de calidad, utilización de servicios, etc.)

data <- readRDS("data/0_1_filteredVars.RDS")
variable_analysis <- read_excel("variable_analysis.xlsx")

variable_analysis <- variable_analysis %>%
  mutate(variable_group = case_when(
    variable_group %in% c("Accessibility indicators", "Longitudinality indicators") ~  "Quality indicators",
    variable_group %in% c("Referrals") ~  "Service utilization",
    TRUE ~ variable_group
  ))

table(variable_analysis$variable_group)

# Filtrar variables exógenas al rendimiento de los EAP, más recursos del proveedor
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
  # Excluir explícitamente y_lag1 (variable endógena de ACSC previa)
  select(-any_of("y_lag1"))

dir.create("data",    showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

set.seed(2025)

# ---- 1) Partición temporal por años completos, incluyendo todas las entidades ----
years <- sort(unique(data$year))
cut_idx <- floor(length(years) * 0.90)
train_years <- years[seq_len(cut_idx)]
test_years  <- years[(cut_idx + 1):length(years)]

train_df <- data %>% filter(year %in% train_years)
test_df  <- data %>% filter(year %in% test_years)

# ---- 2) Selección de predictores (ya filtrados por categorías exógenas) ----

# ---- 3) CV temporal por años completos dentro del train ----
train_years_avail <- sort(unique(train_df$year))

# nº de cortes: hasta 5 o (n_years - 1) si hay menos
K <- min(5, length(train_years_avail) - 1)

# Validaciones en años posteriores al mínimo disponible
val_years <- tail(train_years_avail[train_years_avail > min(train_years_avail)], K)

# Sanity check
if (length(val_years) == 0) {
  stop("No hay años suficientes para CV.")
}

cv_splits <- purrr::map(val_years, function(y) {
  analysis_idx   <- which(train_df$year <= (y - 1))     # ventana EXPANSIVA: todo hasta y-1
  assessment_idx <- which(train_df$year == y)           # validación en y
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

# ---- 4) Recipes según modelo (variables exógenas y recursos) ----

## Lineales (glmnet: Lasso/Ridge) y SVM (RBF)
rec_linear_svm <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%
  step_impute_median(all_numeric_predictors()) %>%
  step_unknown(all_nominal_predictors()) %>%
  step_novel(all_nominal_predictors()) %>%
  step_normalize(all_numeric_predictors()) %>%   # estandariza numéricas para glmnet y SVM
  step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%
  step_zv(all_predictors())

## Árboles y Random Forest
rec_tree_factors <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%
  step_impute_median(all_numeric_predictors()) %>%
  step_unknown(all_nominal_predictors()) %>%
  step_novel(all_nominal_predictors()) %>%
  step_other(all_nominal_predictors(), threshold = 0.01) %>%
  step_zv(all_predictors())

## XGBoost
rec_xgb_numeric <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%
  step_impute_median(all_numeric_predictors()) %>%
  step_unknown(all_nominal_predictors()) %>%
  step_novel(all_nominal_predictors()) %>%
  step_other(all_nominal_predictors(), threshold = 0.01) %>%
  step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%
  step_zv(all_predictors())

# MARS
rec_mars_scaled <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%
  step_impute_median(all_numeric_predictors()) %>%
  step_unknown(all_nominal_predictors()) %>%
  step_novel(all_nominal_predictors()) %>%
  step_normalize(all_numeric_predictors()) %>%
  step_other(all_nominal_predictors(), threshold = 0.01) %>%
  step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%
  step_zv(all_predictors())

# ---- 5) Especificaciones de modelos ----
# Los grids se generan dentro del helper, que los finaliza con la recipe de cada modelo.

# LASSO / Ridge (evitamos doble escalado: la recipe ya normaliza)
spec_lasso <- linear_reg(penalty = tune(), mixture = 1) %>%
  set_engine("glmnet", standardize = FALSE)

spec_ridge <- linear_reg(penalty = tune(), mixture = 0) %>%
  set_engine("glmnet", standardize = FALSE)

# Árbol de decisión (rpart)
spec_tree <- decision_tree(
  cost_complexity = tune(), tree_depth = tune(), min_n = tune()
) %>% set_engine("rpart") %>% set_mode("regression")

# Random Forest (ranger)
spec_rf <- rand_forest(
  mtry = tune(), min_n = tune(), trees = 1000
) %>% set_engine("ranger", importance = "impurity") %>% set_mode("regression")

# XGBoost
spec_xgb <- boost_tree(
  trees = tune(), tree_depth = tune(), learn_rate = tune(),
  loss_reduction = tune(), min_n = tune(),
  sample_size = tune(), mtry = tune()
) %>% set_engine("xgboost") %>% set_mode("regression")

# SVM RBF (kernlab)
spec_svm <- svm_rbf(cost = tune(), rbf_sigma = tune()) %>%
  set_engine("kernlab") %>% set_mode("regression")

# MARS/EARTH
spec_mars <- mars(
  num_terms   = tune(),
  prod_degree = tune(),
  prune_method = tune()
) %>% set_engine("earth") %>% set_mode("regression")

# ---- 6) Helper para tunear, seleccionar y evaluar en test ----
tune_and_eval <- function(spec, name, rec, grid = NULL){
  # Prepara la recipe para este modelo (sin fuga: solo con train_df)
  prep_rec <- prep(rec, training = train_df, retain = TRUE)
  # Solo predictores (excluye roles id); las numéricas se separan para SVM
  x_all <- juice(prep_rec, all_predictors())
  x_num <- dplyr::select(x_all, where(is.numeric))

  # Construye grid si no se proporciona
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
      # Finaliza con SOLO numéricas (rbf_sigma usa sigest -> requiere matriz numérica)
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

  # Evaluación en test (todas las filas: este benchmark no usa y_lag1)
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

# ---- 7) Ejecutar todos los modelos (cada uno con su recipe). ----
tic(); out_lasso <- tune_and_eval(spec_lasso, "Lasso",   rec_linear_svm, grid = NULL); toc()
tic(); out_ridge <- tune_and_eval(spec_ridge, "Ridge",   rec_linear_svm, grid = NULL); toc()

tic(); out_svm   <- tune_and_eval(spec_svm,   "SVM_RBF", rec_linear_svm, grid = NULL); toc()
beep(3)

tic(); out_tree  <- tune_and_eval(spec_tree, "DecisionTree",  rec_tree_factors, grid = NULL); toc()

tic(); out_xgb   <- tune_and_eval(spec_xgb,  "XGBoost",       rec_xgb_numeric,  grid = NULL); toc()
tic(); out_mars  <- tune_and_eval(spec_mars, "MARS",          rec_mars_scaled,  grid = NULL); toc()

tic(); out_rf    <- tune_and_eval(spec_rf,   "RandomForest",  rec_tree_factors, grid = NULL); toc()
beep(3)  # Sonido al finalizar

# ---- 8) Leaderboard final por RMSE (test) ----
# Sin baseline Naive: este benchmark excluye y_lag1 por construcción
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


# ---- 9) Guardar resultados ----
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

# ---- 10) Evaluación final en test (holdout) ----
full_df <- bind_rows(train_df, test_df)

analysis_idx   <- which(full_df$year %in% train_years)
assessment_idx <- which(full_df$year %in% test_years)

final_split <- rsample::make_splits(
  list(analysis = analysis_idx, assessment = assessment_idx),
  data = full_df
)

# La recipe corresponde al modelo elegido (RF -> rec_tree_factors)
best_rf <- select_best(out_rf$resamples, metric = "rmse")
wf_rf   <- workflow() %>%
  add_recipe(rec_tree_factors) %>%
  add_model(spec_rf) %>%
  finalize_workflow(best_rf)

final_fit_rf <- last_fit(wf_rf, split = final_split, metrics = metrics)
collect_metrics(final_fit_rf)

# ---- 11) Cierre del cluster paralelo ----
stopCluster(cl)
registerDoSEQ()

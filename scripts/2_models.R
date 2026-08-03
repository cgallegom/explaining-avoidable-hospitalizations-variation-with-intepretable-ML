# 2_models.R - model training, tuning and leaderboard.
# Trains Lasso, Ridge, decision tree, random forest, XGBoost, SVM-RBF and MARS, plus
# the naive lag-1 baseline, under expanding-origin temporal cross-validation.
# workspace_choice = 1 uses the full feature set; workspace_choice = 2 the selected set.
# Test metrics carry percentile bootstrap confidence intervals (B = 1,000).
# Outputs: results/2_results_leaderboard_*.RData, results/leaderboard_*.xlsx,
#          results/model_diagnostics_*.xlsx

library(tidyverse)      # Manipulación y visualización de datos
library(tidymodels)     # Ecosistema (recipes, parsnip, rsample, tune, yardstick)
library(workflowsets)   # Gestión de múltiples workflows
library(glmnet)         # Modelos penalizados (Lasso/Ridge)
library(rpart)          # Árboles de decisión
library(ranger)         # Random forest eficiente
library(xgboost)        # XGBoost optimizado
library(kernlab)        # SVM con diferentes kernels
library(doParallel)     # Back-end para paralelización
library(earth)          # MARS (splines adaptativos)
library(tictoc)         # Cronómetro para medir tiempos
library(beepr)          # Señales acústicas al finalizar bloques

# ---- Carga de workspace ----
# 1: filteredVars.RDS: dataset sin poda (623 vars)
## 2: filteredVars.RDS: dataset con variables filtradas (x vars)

workspace_choice <- 1 # Valor 1 = dataset completo; valor 2 = workspace con la selección previa de variables

switch(workspace_choice,
       "1" = data <-readRDS("data/0_1_filteredVars.RDS"),                    # Lee dataset completo en formato RDS
       "2" = load("data/1_workspace_feat_selection_623Vars07-11-2025.RData"),# Carga objetos R con selección de variables
       stop("Opcion invalida: workspace_choice debe ser 1 o 2.")             # Validación en caso de opción fuera de rango
)

set.seed(2025)  # Semilla global para reproducibilidad parcial (grids aleatorios, bootstrap, etc.)

# ---- 0) Señal autoregresiva (lag_1) ANTES del split ----
# Creamos y_lag1 por entidad; así el primer año del test tiene el lag del último año del train
data <- data %>%
  arrange(eap_anonym_cod, year) %>%                         # Ordena por entidad y año para mantener cronología
  group_by(eap_anonym_cod) %>%                              # Agrupa por EAP para computar lags independientes
  mutate(y_lag1 = dplyr::lag(acsc_100mil_hab, 1)) %>%       # Calcula la tasa ACSC del año previo como predictor autoregresivo
  ungroup()

# ---- 1) Partición temporal por años completos, incluyendo todas las entidades ----
years <- sort(unique(data$year))                            # Identifica todos los años disponibles
cut_idx <- floor(length(years) * 0.90)                      # Determina el punto de corte 90/10 para tren/test
train_years <- years[seq_len(cut_idx)]                      # Años asignados a entrenamiento
test_years  <- years[(cut_idx + 1):length(years)]           # Años asignados a evaluación

train_df <- data %>% filter(year %in% train_years)          # Subconjunto temporal de entrenamiento
test_df  <- data %>% filter(year %in% test_years)           # Subconjunto temporal de prueba

# ---- 2) Selección de predictores a partir de 'sel_all' (si existe) ----
if (workspace_choice == 2) {
  all_cols   <- names(data)                                 # Columnas disponibles en el workspace reducido
  predictors <- intersect(sel_all, all_cols)                # Toma sólo las variables seleccionadas previamente
  predictors <- unique(c(predictors, "y_lag1"))             # Asegura que el lag esté presente en los predictores
} else {
  all_cols   <- names(data)                                 # Todas las columnas del dataset completo
  predictors <- unique(c(all_cols, "y_lag1"))               # Incluye todas las columnas más y_lag1 (requiere vigilar duplicados de target)
}

train_df <- train_df %>%
  select(all_of(c("acsc_100mil_hab","eap_anonym_cod","year", predictors)))  # Conserva target, identificadores y predictores elegidos
test_df  <- test_df  %>%
  select(all_of(c("acsc_100mil_hab","eap_anonym_cod","year", predictors)))  # Igual estructura para el set de prueba

# Para entrenar con y_lag1 real (no imputado), quitamos NAs de y_lag1 en TRAIN
# train_df <- train_df %>% filter(!is.na(y_lag1))             # Elimina filas sin lag para que los modelos vean únicamente valores históricos válidos

# ---- 3) CV temporal por años completos dentro del train ----
train_years_avail <- sort(unique(train_df$year))            # Años realmente presentes después de descartar NAs en el lag

# nº de cortes: hasta 5 o (n_years - 1) si hay menos
K <- min(5, length(train_years_avail) - 1)                  # Número máximo de validaciones temporales

# Validaciones SOLO en años posteriores al mínimo disponible (garantiza análisis no vacío)
val_years <- tail(train_years_avail[train_years_avail > min(train_years_avail)], K)  # Años usados como “assessment” en CV

# Sanity check
if (length(val_years) == 0) {
  stop("No hay años suficientes para CV después de filtrar por y_lag1.") # Previene continuar sin folds válidos
}

cv_splits <- purrr::map(val_years, function(y) {
  analysis_idx   <- which(train_df$year <= (y - 1))     # ventana EXPANSIVA: todo hasta y-1
  assessment_idx <- which(train_df$year == y)           # validación en y
  if (length(analysis_idx) == 0L) stop("Split sin filas de análisis para el año ", y, ".")       # Control de calidad del split
  if (length(assessment_idx) == 0L) stop("Split sin filas de validación para el año ", y, ".")   # Garantiza que haya datos en cada fold
  rsample::make_splits(
    list(analysis = analysis_idx, assessment = assessment_idx),
    data = train_df
  )                                                     # Crea el objeto split manual con índices
})

cv_folds <- rsample::manual_rset(
  splits = cv_splits,
  ids    = paste0("year_", val_years)                    # Etiqueta cada fold con el año correspondiente
)

metrics <- yardstick::metric_set(rmse, mae, rsq)   # Conjunto de métricas que se usarán en tuning y evaluación final
cl <- makeCluster(parallel::detectCores() - 1)     # Inicializa cluster paralelo dejando un core libre
registerDoParallel(cl)                             # Registra el cluster para que tune_grid/tune_bayes lo utilicen
ctrl    <- control_grid(save_pred = TRUE, parallel_over = "resamples")  # Ajusta tune_grid para paralelizar por resample y guardar predicciones

# ---- 4) Recipes según modelo (todas ya incluyen y_lag1 como predictor numérico) ----

## Lineales (glmnet: Lasso/Ridge) y SVM (RBF)
rec_linear_svm <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%                # Marca identificadores para excluirlos del modelado
  step_impute_median(all_numeric_predictors()) %>%                      # Imputa valores faltantes numéricos con mediana
  step_unknown(all_nominal_predictors()) %>%                            # Asigna etiqueta "unknown" a niveles ausentes
  step_novel(all_nominal_predictors()) %>%                              # Permite manejar niveles nuevos en test
  step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%              # Codifica categorías en formato one-hot (requerido por glmnet/SVM)
  step_zv(all_predictors()) %>%                                         # Elimina columnas con varianza cero
  step_normalize(all_numeric_predictors())                              # Escala predictores numéricos para modelos sensibles a escala

## Árboles y Random Forest
rec_tree_factors <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%                # Excluye identificadores de los predictores
  step_impute_median(all_numeric_predictors()) %>%                      # Imputa numéricas con mediana
  step_unknown(all_nominal_predictors()) %>%                            # Gestiona niveles desconocidos en factores
  step_novel(all_nominal_predictors()) %>%                              # Prepara la aparición de niveles inéditos
  step_other(all_nominal_predictors(), threshold = 0.01) %>%            # Agrupa categorías minoritarias (umbral 1 %)
  step_zv(all_predictors())                                             # Elimina predictores redundantes (varianza cero)

## XGBoost / GBM
rec_xgb_numeric <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%                # Identificadores fuera del modelado
  step_impute_median(all_numeric_predictors()) %>%                      # Imputación de numéricas
  step_unknown(all_nominal_predictors()) %>%                            # Maneja NA en factores
  step_novel(all_nominal_predictors()) %>%                              # Permite niveles nuevos
  step_other(all_nominal_predictors(), threshold = 0.01) %>%            # Reduce cardinalidad de factores poco frecuentes
  step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%              # Convierte factores a dummies (requisito para xgboost)
  step_zv(all_predictors())                                             # Elimina columnas constantes tras el one-hot

# MARS
rec_mars_scaled <- recipe(acsc_100mil_hab ~ ., data = train_df) %>%
  update_role(eap_anonym_cod, year, new_role = "id") %>%
  step_impute_median(all_numeric_predictors()) %>%
  step_unknown(all_nominal_predictors()) %>%
  step_novel(all_nominal_predictors()) %>%
  step_other(all_nominal_predictors(), threshold = 0.01) %>%    # Agrupa categorías raras antes de dummificar
  step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%     # Dummifica (MARS necesita predictores numéricos)
  step_normalize(all_numeric_predictors()) %>%                 # Normaliza DESPUÉS de crear dummies (incluye dummies)
  step_zv(all_predictors())

# ---- 5) Especificaciones de modelos + grids (centralizadas) ----

# LASSO / Ridge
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
  mtry = tune(),
  min_n = tune(),
  trees = 1000
) %>%
  set_engine("ranger", importance = "impurity") %>%
  set_mode("regression")

# XGBoost
spec_xgb <- boost_tree(
  trees          = tune(),                                              # Número total de árboles
  tree_depth     = tune(),                                              # Profundidad máxima de cada árbol
  learn_rate     = tune(),      # eta                                    # Tasa de aprendizaje
  loss_reduction = tune(),      # gamma                                 # Reducción mínima de pérdida (gamma)
  min_n          = tune(),      # min_child_weight                       # Mínimo de muestras por hoja
  sample_size    = tune(),      # subsample                             # Porcentaje de filas por iteración
  mtry           = tune()       # colsample_bytree                      # Porcentaje de columnas por iteración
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

# ---- Centralización: listas de recipes y specs ----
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

# ---- Finalización de hiperparámetros usando la recipe apropiada ----

# Helper: prepara recipe y extrae predictores horneados
prep_recipe_for_finalize <- function(rec) {
  prep_rec <- prep(rec, training = train_df, retain = TRUE)
  x_all <- juice(prep_rec, all_predictors())
  x_num <- dplyr::select(x_all, where(is.numeric))
  list(x_all = x_all, x_num = x_num)
}

# Random Forest: finaliza mtry con rec_tree_factors
x_rf <- prep_recipe_for_finalize(recipes_list$rf)
params_rf <- tune::extract_parameter_set_dials(spec_rf) %>%
  finalize(x_rf$x_all)
grid_rf <- grid_latin_hypercube(params_rf, size = 40)

# XGBoost: finaliza con rec_xgb_numeric
prep_rec_xgb <- prep(recipes_list$xgb, training = train_df, retain = TRUE)
x_xgb_baked <- bake(prep_rec_xgb, new_data = NULL, all_predictors())  # Diseño horneado completo (equivalente a juice)

params_xgb_default <- tune::extract_parameter_set_dials(spec_xgb) %>%
  finalize(x_xgb_baked)  # Finaliza con el objeto horneado completo

grid_xgb_default <- grid_latin_hypercube(params_xgb_default, size = 200)

# ---- 6) Helper para tunear, seleccionar y evaluar en test ----

# Funciones auxiliares para bootstrap (movidas antes del helper principal)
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
  # Función general que prepara recipe, genera grid (si hace falta), ejecuta tune_grid, selecciona por RMSE y evalúa en test filtrado.
  prep_rec <- prep(rec, training = train_df, retain = TRUE)             # Prepara la recipe con train_df para obtener diseño procesado
  # Solo predictores (excluye roles id); las numéricas se separan para SVM
  x_all <- juice(prep_rec, all_predictors())                            # Data frame de predictores tras preprocesado
  x_num <- dplyr::select(x_all, where(is.numeric))                      # Subconjunto numérico (requerido para sigest de SVM)
  
  # Construye grid si no se proporciona
  if (is.null(grid)) {
    params_default <- tryCatch(parameters(spec) %>% finalize(x_all),
                               error = function(e) parameters(spec))    # Finaliza rangos con x_all; si falla, usa parámetros base
    
    if (inherits(spec, "linear_reg")) {
      grid <- grid_regular(penalty(range = c(-6, 1)), levels = 20)      # Rejilla logarítmica de 20 puntos para lambda
      
    } else if (inherits(spec, "decision_tree")) {
      grid <- grid_regular(cost_complexity(), tree_depth(), min_n(),
                           levels = c(6, 6, 6))                         # Reutiliza la rejilla extensa para árboles
      
    } else if (inherits(spec, "rand_forest")) {
      grid <- grid_latin_hypercube(params_default, size = 25)           # LHC para explorar mtry y min_n
      
    } else if (inherits(spec, "boost_tree")) {
      grid <- grid_latin_hypercube(params_default, size = 40)           # LHC moderado para boosting
      
    } else if (inherits(spec, "svm_rbf")) {
      # Rangos ampliados con update() y ajustados después con finalize()
      params_svm <- parameters(spec) %>%
        update(
          cost = cost(range = c(-5, 10), trans = log2_trans()),           # 2^-5 (0.03) a 2^10 (1024)
          rbf_sigma = rbf_sigma(range = c(-4, -0.5), trans = log10_trans())  # 10^-4 a 10^-0.5 (~0.316)
        ) %>%
        finalize(x_num)  # Ajusta sigma con sigest() dentro del rango ampliado
      
      grid <- grid_regular(params_svm, levels = 20)  # 400 combinaciones (20×20)
      
    } else if (inherits(spec, "mars")) {
      grid <- grid_regular(
        num_terms(range = c(5L, 60L)),
        prod_degree(range = c(1L, 2L)),
        prune_method(values = c("backward", "none")),
        levels = c(12, 2, 2)
      )
      
    } else {
      grid <- grid_latin_hypercube(params_default, size = 20)           # Opción por defecto para nuevos modelos
    }
  }
  
  wf <- workflow() %>% add_model(spec) %>% add_recipe(rec)              # Construye workflow con la especificación y la recipe apropiadas
  
  res <- tune_grid(
    wf, resamples = cv_folds,
    grid = grid, metrics = metrics, control = ctrl                      # Ejecuta CV manual con paralelización y métricas definidas
  )
  
  best <- select_best(res, metric = "rmse")                             # Selecciona hiperparámetros que minimizan RMSE
  wf_final <- finalize_workflow(wf, best)                               # Finaliza workflow con parámetros óptimos
  
  fit_train <- fit(wf_final, train_df)                                  # Ajusta modelo definitivo sobre todo el set de entrenamiento
  
  preds <- predict(fit_train, test_df) %>%
    bind_cols(test_df %>% select(acsc_100mil_hab, y_lag1)) %>%
    transmute(
      truth = acsc_100mil_hab,
      pred  = .pred
    )
  
  # Métricas de test sobre las columnas transformadas (truth, pred)
  test_metrics <- tibble(
    metric = c("rmse", "mae", "rsq"),
    estimate = c(
      rmse_vec(preds$truth, preds$pred),
      mae_vec(preds$truth, preds$pred),
      rsq_vec(preds$truth, preds$pred)
    )
  )
  
  # Calcular intervalos de confianza mediante bootstrap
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
      performance_ci = perf_with_ci  # Métricas con IC incluidas
    )                                                                  # Devuelve lista con resultados (ranking, resamples, parámetros, ajuste final)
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
    verbose = TRUE,                  # Muestra progreso en consola
    no_improve = 10,                 # Detiene si 10 iteraciones no mejoran
    parallel_over = "resamples",     # Paraleliza por resample usando el cluster activo
    save_pred = TRUE                 # Almacena predicciones de cada iteración
  )
  
  res_bayes <- tune_bayes(
    wf,
    resamples = cv_folds,
    metrics = metrics,
    initial  = res_initial,          # Usa resultados del grid como historial inicial
    iter     = iter_bayes,           # Número de iteraciones bayesianas (por defecto 30, se usa 40 en la ejecución)
    control  = ctrl_bayes
  )
  
  # Seleccionamos los hiperparámetros finales con métrica RMSE
  best <- select_best(res_bayes, metric = "rmse")                       # Elige la configuración con mejor RMSE
  
  wf_final <- finalize_workflow(wf, best)                               # Finaliza workflow con hiperparámetros seleccionados
  
  # Final fit on the complete training set
  fit_train <- fit(wf_final, train_df)                                  # Ajusta modelo final con todo el entrenamiento
  
  # Predicción en test y filtrado justo (solo filas con y_lag1 real)
  preds <- predict(fit_train, test_df) %>%
    bind_cols(test_df %>% select(acsc_100mil_hab, y_lag1)) %>%
    transmute(
      truth = acsc_100mil_hab,
      pred  = .pred
    )
  
  # Métricas de test sobre las columnas transformadas (truth, pred)
  test_metrics <- tibble(
    metric = c("rmse", "mae", "rsq"),
    estimate = c(
      rmse_vec(preds$truth, preds$pred),
      mae_vec(preds$truth, preds$pred),
      rsq_vec(preds$truth, preds$pred)
    )
  )
  
  # Calcular intervalos de confianza mediante bootstrap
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
      performance_ci    = perf_with_ci  # Métricas con IC incluidas
    )
}

# ---- 7) Ejecutar todos los modelos (usando listas centralizadas) ----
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

# ---- 8) Leaderboard final por RMSE (test) ----
# Baseline Naive usando y_lag1 real del TEST (mismo subconjunto)
baseline_preds <- test_df %>%
  transmute(
    truth = acsc_100mil_hab,
    pred  = y_lag1
  )

# Métricas del baseline sobre las columnas truth/pred
baseline_metrics <- tibble(
  metric = c("rmse", "mae", "rsq"),
  estimate = c(
    rmse_vec(baseline_preds$truth, baseline_preds$pred),
    mae_vec(baseline_preds$truth, baseline_preds$pred),
    rsq_vec(baseline_preds$truth, baseline_preds$pred)
  )
)

# Calcular IC para baseline naive
baseline_perf_ci <- model_performance_with_ci("Naive_lag1", baseline_preds, B = 1000)

out_naive <- list(
  leaderboard = tibble(
    model    = "Naive_lag1",
    metric   = baseline_metrics$metric,
    estimate = baseline_metrics$estimate
  ),
  resamples   = NULL,                                                   # Baseline no realiza CV
  best_params = NULL,
  final_fit   = NULL,                                                    # No hay ajuste que guardar
  performance_ci = baseline_perf_ci  # IC del baseline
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
  filter(metric %in% c("rmse", "mae", "rsq")) %>%                       # Filtra las tres métricas reportadas
  arrange(metric, estimate)                                             # Ordena por métrica y luego por valor

print(leaderboard, n=35)                                                # Muestra la tabla completa hasta 35 filas

# Consolidar tabla de performance con IC de todos los modelos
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

print(perf_all, n = nrow(perf_all))                                   # Muestra todas las filas con métricas e intervalos

workspace_suffix <- switch(workspace_choice,
                           "1" = "full_623vars_dataset",                # Sufijo para resultados del dataset completo
                           "2" = "reduced_dataset"                      # Sufijo para dataset reducido
)

# ---- 9) Guardar resultados ----
dir.create("results", showWarnings = FALSE, recursive = TRUE)           # Crea carpeta results si no existe

# seleccionar objetos que empiezan por 'out_' del entorno global
objs <- ls(pattern = "^out_", envir = .GlobalEnv)                        # Identifica todos los objetos de resultados

# si no hay, fallar explícitamente
if (length(objs) == 0) stop("No hay objetos que empiecen por 'out_' en .GlobalEnv")  # Evita guardar archivos vacíos

# guardar
outfile <- sprintf("results/2_results_leaderboard_%s_%s.RData",
                   workspace_suffix, format(Sys.Date(), "%d-%m-%Y"))    # Nombre dinámico con sufijo y fecha actual

save(list = objs, file = outfile)                                      # Persiste todos los objetos out_* para análisis posterior

# ---- 10) Extraer configuraciones óptimas y RMSE por resample ----

# Helper para extraer RMSE por resample de la configuración óptima
extract_optimal_config_rmse <- function(out_obj, model_name) {
  # Para naive que no tiene resamples
  if (is.null(out_obj$resamples)) {
    return(NULL)
  }
  
  # Identificar configuración óptima
  best_config <- out_obj$best_params
  
  # Extraer métricas de CV
  cv_metrics <- collect_metrics(out_obj$resamples, summarize = FALSE)
  
  # Filtrar por configuración óptima y RMSE
  optimal_rmse <- cv_metrics %>%
    filter(.metric == "rmse") %>%
    inner_join(best_config, by = names(best_config)) %>%
    select(id, .estimate) %>%
    rename(resample = id, rmse = .estimate) %>%
    mutate(model = model_name)
  
  return(optimal_rmse)
}

# Helper especial para XGBoost con Bayesian optimization
extract_optimal_config_rmse_xgb <- function(out_obj, model_name) {
  best_config <- out_obj$best_params
  
  # Usar resamples_bayes en lugar de resamples
  cv_metrics <- collect_metrics(out_obj$resamples_bayes, summarize = FALSE)
  
  optimal_rmse <- cv_metrics %>%
    filter(.metric == "rmse") %>%
    inner_join(best_config, by = names(best_config)) %>%
    select(id, .estimate) %>%
    rename(resample = id, rmse = .estimate) %>%
    mutate(model = model_name)
  
  return(optimal_rmse)
}

# Helper para calcular RMSE de Naive en cada fold de CV
extract_naive_cv_rmse <- function(model_name = "Naive_lag1") {
  # RMSE de y_lag1 en cada fold de validación; el id del fold viene del rset
  purrr::map2_dfr(cv_folds$splits, cv_folds$id, function(split, fold_id) {
    val_data <- rsample::assessment(split)

    tibble(
      resample = fold_id,
      rmse     = rmse_vec(val_data$acsc_100mil_hab, val_data$y_lag1),
      model    = model_name
    )
  })
}

# Extraer para cada modelo
rmse_by_resample_list <- list(
  lasso = extract_optimal_config_rmse(out_lasso, "Lasso"),
  ridge = extract_optimal_config_rmse(out_ridge, "Ridge"),
  tree  = extract_optimal_config_rmse(out_tree, "DecisionTree"),
  rf    = extract_optimal_config_rmse(out_rf, "RandomForest"),
  xgb   = extract_optimal_config_rmse_xgb(out_xgb_default, "XGBoost_default"),
  svm   = extract_optimal_config_rmse(out_svm, "SVM_RBF"),
  mars  = extract_optimal_config_rmse(out_mars, "MARS"),
  naive = extract_naive_cv_rmse("Naive_lag1")  # El baseline entra en la misma comparación
)

# Consolidar en un único dataframe
rmse_by_resample <- bind_rows(rmse_by_resample_list)

# Calcular estadísticas descriptivas por modelo (media, sd, IC del CV)
rmse_cv_summary <- rmse_by_resample %>%
  group_by(model) %>%
  summarise(
    n_folds = n(),
    rmse_mean = mean(rmse, na.rm = TRUE),
    rmse_sd = sd(rmse, na.rm = TRUE),
    rmse_se = rmse_sd / sqrt(n_folds),
    # IC 95% para la media del CV (asumiendo normalidad)
    cv_ci_low = rmse_mean - qt(0.975, df = n_folds - 1) * rmse_se,
    cv_ci_high = rmse_mean + qt(0.975, df = n_folds - 1) * rmse_se
  ) %>%
  ungroup()

# Combinar con IC del test (ya calculados en performance_ci)
test_ic_summary <- perf_all %>%
  filter(metric == "rmse") %>%
  select(model, 
         test_estimate = estimate, 
         test_ci_low = ci_low, 
         test_ci_high = ci_high)

# Tabla consolidada: CV + Test
performance_summary <- rmse_cv_summary %>%
  left_join(test_ic_summary, by = "model") %>%
  select(model, 
         # CV
         n_folds, rmse_mean, rmse_sd, cv_ci_low, cv_ci_high,
         # Test
         test_estimate, test_ci_low, test_ci_high)

# Extraer configuraciones óptimas en formato legible
optimal_configs <- tibble(
  model = c("Lasso", "Ridge", "DecisionTree", "RandomForest", 
            "XGBoost_default", "SVM_RBF", "MARS", "Naive_lag1"),  # Añadir Naive
  config = list(
    out_lasso$best_params,
    out_ridge$best_params,
    out_tree$best_params,
    out_rf$best_params,
    out_xgb_default$best_params,
    out_svm$best_params,
    out_mars$best_params,
    tibble(note = "No hyperparameters (baseline)")  # Naive no tiene hiperparámetros
  )
) %>%
  unnest_wider(config)

# Guardar resultados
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

# Mostrar tabla resumen en consola
cat("\n=== Resumen de performance (CV + Test) ===\n")
print(performance_summary, n = Inf)

# ---- 11) Evaluación final en test (holdout) ----
full_df <- bind_rows(train_df, test_df)

analysis_idx   <- which(full_df$year %in% train_years)
assessment_idx <- which(full_df$year %in% test_years)

final_split <- rsample::make_splits(
  list(analysis = analysis_idx, assessment = assessment_idx),
  data = full_df
)

best_rf <- select_best(out_rf$resamples, metric = "rmse")
wf_rf   <- workflow() %>%
  add_recipe(recipes_list$rf) %>%  # Recipe centralizada del Random Forest
  add_model(specs_list$rf) %>%
  finalize_workflow(best_rf)

final_fit_rf <- last_fit(wf_rf, split = final_split, metrics = metrics)
collect_metrics(final_fit_rf)

# ---- 12) Cierre del cluster paralelo ----
stopCluster(cl)
registerDoSEQ()


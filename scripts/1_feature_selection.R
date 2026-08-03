# 1_feature_selection.R - multi-signal covariate selection.
# Within each training fold, combines Boruta, Elastic Net at lambda.1se, and grouped
# SHAP from an XGBoost reference model. A covariate is retained if it is stable in at
# least 60% of folds under Boruta or Elastic Net, or if it falls in the top 90% of
# cumulative mean absolute SHAP.
# Input:   data/0_1_filteredVars.RDS
# Outputs: data/1_artefactos_feat_selection_*.rds,
#          data/1_workspace_feat_selection_*.RData

library(tidyverse)
library(tidymodels)
library(janitor)
library(Boruta)
library(xgboost)
library(glmnet)
library(lubridate)
library(yardstick)
library(rsample)
library(recipes)
library(tictoc)
library(beepr)

set.seed(2025)

# read data
data <- readRDS("data/0_1_filteredVars.RDS")

##### 1. Validaciones y limpieza ---------------------------------------------------------------------------------------------------------
stopifnot(all(c("year", "acsc_100mil_hab", "eap_anonym_cod") %in% names(data)))

df <- data %>%
  mutate(year = as.integer(year)) %>%
  arrange(year, eap_anonym_cod) %>%
  clean_names()

stopifnot(all(c("year", "acsc_100mil_hab", "eap_anonym_cod") %in% names(df)))

TARGET <- "acsc_100mil_hab"

##### 2. Split temporal por AÑOS completos (90/10) --------------------------------------------------------------------------------------
years <- sort(unique(df$year))
cut_idx <- floor(length(years) * 0.90)
train_years <- years[seq_len(cut_idx)]
test_years  <- years[(cut_idx + 1):length(years)]

train_df <- df %>% filter(year %in% train_years)
test_df  <- df %>% filter(year %in% test_years)

##### 3. Receta para SELECCIÓN (robusta a categóricas) ----------------------------------------------------------------------------------
# Predictores = todas menos target e IDs explícitas
predictor_names <- setdiff(names(train_df), c(TARGET, "year", "eap_anonym_cod"))
num_cols <- predictor_names[sapply(train_df[predictor_names], is.numeric)]
cat_cols <- setdiff(predictor_names, num_cols)

rec <- recipe(as.formula(paste(TARGET, "~ .")), data = train_df) %>%
  update_role(year, eap_anonym_cod, new_role = "id") %>%
  step_impute_median(all_of(num_cols)) %>%
  step_impute_mode(all_of(cat_cols)) %>%
  step_other(all_of(cat_cols), threshold = 0.005, other = "otros_nivel") %>%
  step_novel(all_of(cat_cols), new_level = "nivel_nuevo") %>%
  step_zv(all_predictors()) %>%
  step_dummy(all_nominal_predictors(), one_hot = FALSE)

# Helpers: mapeo dummies -> variable original -------------------------------------------------------
dummy_map_from_prep <- function(prepped, target = TARGET) {
  idx <- which(vapply(prepped$steps, inherits, logical(1), what = "step_dummy"))
  if (length(idx) == 0) return(tibble(output = character(), input = character()))
  baked <- juice(prepped)
  cn <- setdiff(colnames(baked), target)
  vars_dummy <- unique(unlist(purrr::map(idx, function(i) {
    tib <- tidy(prepped, number = i)
    tib$terms
  })))
  purrr::map_dfr(vars_dummy, function(v) {
    outs <- cn[startsWith(cn, paste0(v, "_"))]
    if (length(outs) == 0) return(tibble(output = character(), input = character()))
    tibble(output = outs, input = v)
  }) %>% distinct()
}

map_back_to_original <- function(selected_cols, prepped, target = TARGET) {
  dm <- dummy_map_from_prep(prepped, target = target)
  baked_cols <- setdiff(colnames(juice(prepped)), target)
  unchanged <- setdiff(baked_cols, dm$output)
  orig <- ifelse(selected_cols %in% dm$output,
                 dm$input[match(selected_cols, dm$output)],
                 selected_cols)
  unique(intersect(orig, union(unchanged, dm$input)))
}

##### 4. CV temporal de origen expansivo por AÑO -----------------------------------------------------------------------------------------
initial_years <- 3
posibles_val <- train_years[(initial_years + 1):length(train_years)]
val_years <- tail(posibles_val, min(2, length(posibles_val)))  # valida en los últimos 1–2 años

cv_splits <- purrr::map(val_years, function(y) {
  analysis_idx   <- which(train_df$year <= (y - 1))
  assessment_idx <- which(train_df$year == y)
  rsample::make_splits(
    list(analysis = analysis_idx, assessment = assessment_idx),
    data = train_df
  )
})

cv_folds <- rsample::manual_rset(
  splits = cv_splits,
  ids    = paste0("year_", val_years)
)

##### 5. Función por fold: Boruta + SHAP agrupado (XGB) + Elastic Net -------------------------------------------------------------------
run_fold <- function(split, rec, id) {
  analysis_dat    <- rsample::analysis(split)
  assessment_dat  <- rsample::assessment(split)
  
  # Preparar receta SOLO con analysis (sin fuga)
  prep_k <- prep(rec, training = analysis_dat, retain = TRUE)
  X_tr <- bake(prep_k, new_data = analysis_dat) %>% dplyr::select(-all_of(TARGET))
  y_tr <- analysis_dat[[TARGET]]
  X_va <- bake(prep_k, new_data = assessment_dat) %>% dplyr::select(-all_of(TARGET))
  y_va <- assessment_dat[[TARGET]]
  
  ## --- (A) Boruta sobre X_tr (matriz horneada) ---
  set.seed(42)
  bor <- Boruta(x = as.data.frame(X_tr), y = y_tr, doTrace = 0, maxRuns = 100, pValue = 0.01)
  sel_bor_dummy <- getSelectedAttributes(bor, withTentative = FALSE)
  if (length(sel_bor_dummy) == 0) sel_bor_dummy <- colnames(X_tr)
  sel_bor_orig <- map_back_to_original(sel_bor_dummy, prepped = prep_k, target = TARGET)
  
  ## --- (B) XGBoost para métrica y SHAP agrupado (entrena con TODAS las columnas baked) ---
  dtr <- xgb.DMatrix(data = data.matrix(as.data.frame(X_tr)), label = y_tr)
  dva <- xgb.DMatrix(data = data.matrix(as.data.frame(X_va)), label = y_va)
  
  params <- list(
    objective = "reg:squarederror", eval_metric = "rmse",
    eta = 0.05, max_depth = 6, subsample = 0.8, colsample_bytree = 0.8
  )
  
  set.seed(100)
  mdl <- xgb.train(params = params, data = dtr, nrounds = 500,
                   watchlist = list(train = dtr, valid = dva),
                   verbose = 0, early_stopping_rounds = 30)
  
  pred_va <- predict(mdl, dva)
  
  metrics_tbl <- tibble::tibble(
    fold_id = id,
    rmse = yardstick::rmse_vec(truth = y_va, estimate = pred_va),
    rsq  = yardstick::rsq_vec(truth = y_va, estimate = pred_va)
  )
  
  # ==== SHAP agrupado SIN nombres duplicados ====
  shap <- predict(mdl, dva, predcontrib = TRUE)
  shap <- shap[, -ncol(shap), drop = FALSE]  # quita BIAS
  cn   <- colnames(X_va)                     # nombres de columnas del diseño (val y train coinciden)
  
  # media de |SHAP| por COLUMNA
  col_mean_abs <- colMeans(abs(shap), na.rm = TRUE)
  shap_col <- tibble::tibble(col = cn, mean_abs_shap = as.numeric(col_mean_abs))
  
  # mapear cada columna a su variable ORIGINAL (dummies -> input)
  dm <- dummy_map_from_prep(prep_k, target = TARGET)
  orig <- ifelse(shap_col$col %in% dm$output,
                 dm$input[match(shap_col$col, dm$output)],
                 shap_col$col)
  
  # agregación por variable original (suma de contribuciones de sus dummies)
  shap_group <- shap_col %>%
    dplyr::mutate(var = orig) %>%
    dplyr::group_by(var) %>%
    dplyr::summarise(mean_abs_shap = sum(mean_abs_shap), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(mean_abs_shap)) %>%
    dplyr::mutate(fold_id = id)
  
  ## --- (C) Elastic Net (glmnet) con lambda.1se (sparse) ---
  rec_enet <- recipe(as.formula(paste(TARGET, "~ .")), data = analysis_dat) %>%
    update_role(year, eap_anonym_cod, new_role = "id") %>%
    step_impute_median(all_numeric_predictors()) %>%
    step_impute_mode(all_nominal_predictors()) %>%
    step_other(all_nominal_predictors(), threshold = 0.005) %>%
    step_novel(all_nominal_predictors()) %>%
    step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%
    step_normalize(all_numeric_predictors()) %>%
    step_zv(all_predictors())
  
  prep_en <- prep(rec_enet, training = analysis_dat, retain = TRUE)
  X_tr_en <- bake(prep_en, new_data = analysis_dat) %>% dplyr::select(-all_of(TARGET)) %>% as.matrix()
  y_tr_en <- y_tr
  
  set.seed(123)
  fit_cv <- glmnet::cv.glmnet(X_tr_en, y_tr_en, alpha = 0.5)
  coefs  <- coef(fit_cv, s = "lambda.1se")
  nz     <- rownames(coefs)[as.numeric(coefs) != 0]
  sel_en_dummy <- setdiff(nz, "(Intercept)")
  sel_en_orig  <- map_back_to_original(sel_en_dummy, prepped = prep_en, target = TARGET)
  
  # Devolver resultados del fold
  list(
    metrics      = metrics_tbl,
    boruta_orig  = sel_bor_orig,
    enet_orig    = sel_en_orig,
    shap_group   = shap_group
  )
}


##### 6. Ejecutar CV y consolidar señales ------------------------------------------------------------------------------------------------
tic("CV + selección por fold")
cv_out <- purrr::map2(cv_folds$splits, cv_folds$id, ~ run_fold(.x, rec = rec, id = .y))
toc()

# Métricas por fold
cv_metrics <- bind_rows(purrr::map(cv_out, "metrics"))
print(cv_metrics)

cv_summary <- cv_metrics %>%
  summarise(across(where(is.numeric), list(mean = mean, sd = sd), .names = "{.col}_{.fn}"))
print(cv_summary)

# Estabilidad Boruta y ENet (por variable ORIGINAL)
n_folds <- nrow(cv_folds)

boruta_stability <- tibble(var = unlist(purrr::map(cv_out, "boruta_orig"))) %>%
  count(var, name = "freq") %>%
  mutate(pct = freq / n_folds) %>%
  arrange(desc(pct), desc(freq), var)

enet_stability <- tibble(var = unlist(purrr::map(cv_out, "enet_orig"))) %>%
  count(var, name = "freq") %>%
  mutate(pct = freq / n_folds) %>%
  arrange(desc(pct), desc(freq), var)

# SHAP agrupado: media y sd por variable ORIGINAL
shap_all <- bind_rows(purrr::map(cv_out, "shap_group"))
shap_summary <- shap_all %>%
  group_by(var) %>%
  summarise(mean_shap = mean(mean_abs_shap), sd_shap = sd(mean_abs_shap), .groups = "drop") %>%
  arrange(desc(mean_shap)) %>%
  mutate(share = mean_shap / sum(mean_shap),
         cumshare = cumsum(share))

print(shap_summary %>% slice_head(n = 20))

##### 7. Construcción de sel_all (final) -------------------------------------------------------------------------------------------------
# Regla: estables (pct>=0.6 en Boruta o ENet) UNION top-SHAP hasta 90% de contribución (mín. 20 vars)
stable_vars <- union(
  boruta_stability %>% filter(pct >= 0.6) %>% pull(var),
  enet_stability %>% filter(pct >= 0.6) %>% pull(var)
) %>% unique()

shap_top <- shap_summary %>%
  arrange(desc(mean_shap)) %>%
  mutate(cumshare = cumsum(share)) %>%
  filter(cumshare <= 0.9) %>%
  pull(var)

if (length(shap_top) < 20) {
  shap_top <- shap_summary %>% slice_head(n = 20) %>% pull(var)
}

sel_all <- union(stable_vars, shap_top)
# Garantiza que están en el dataset original (por seguridad)
sel_all <- intersect(sel_all, predictor_names)

# Fallback si quedara vacío (muy improbable)
if (length(sel_all) == 0) {
  sel_all <- shap_summary %>% slice_head(n = min(20, nrow(shap_summary))) %>% pull(var)
}

cat("\nSelección final (sel_all) - n =", length(sel_all), "\n")
print(sel_all)

##### 8. Selección final en TODO el train + evaluación en TEST (opcional, referencia XGB) -----------------------------------------------
# Prepara receta en todo el train
prep_all <- prep(rec, training = train_df, retain = TRUE)
X_tr_all <- bake(prep_all, new_data = train_df) %>% dplyr::select(-all_of(TARGET))
y_tr_all <- train_df[[TARGET]]
X_te     <- bake(prep_all, new_data = test_df)  %>% dplyr::select(-all_of(TARGET))
y_te     <- test_df[[TARGET]]

# Para una métrica de referencia rápida con XGB se usan TODAS las columnas baked (no sólo sel_all_dummy)
dtr_all <- xgb.DMatrix(data = data.matrix(as.data.frame(X_tr_all)), label = y_tr_all)
dte     <- xgb.DMatrix(data = data.matrix(as.data.frame(X_te)),     label = y_te)

params_ref <- list(
  objective = "reg:squarederror", eval_metric = "rmse",
  eta = 0.05, max_depth = 6, subsample = 0.8, colsample_bytree = 0.8
)

set.seed(2024)
mdl_all <- xgb.train(params = params_ref, data = dtr_all, nrounds = 500,
                     watchlist = list(train = dtr_all), verbose = 0)

pred_test <- predict(mdl_all, dte)
test_rmse <- yardstick::rmse_vec(truth = y_te, estimate = pred_test)
test_r2   <- yardstick::rsq_vec(truth = y_te, estimate = pred_test)
cat(sprintf("\n[TEST - referencia XGB] RMSE=%.4f | R2=%.4f\n", test_rmse, test_r2))

##### 9. Guardar artefactos para el script de MODELOS -----------------------------------------------------------------------------------
artefactos <- list(
  cv_metrics        = cv_metrics,
  cv_summary        = cv_summary,
  boruta_stability  = boruta_stability,
  enet_stability    = enet_stability,
  shap_summary      = shap_summary,
  sel_all           = sel_all,
  train_years       = train_years,
  test_years        = test_years
)
beep(3)

write_rds(artefactos, paste0("data/1_artefactos_feat_selection_623Vars", format(Sys.Date(), "%d-%m-%Y"), ".rds"))

# Se conserva en memoria únicamente lo que el script de modelos espera:
# data, train_df, test_df, prep_all, sel_all, train_years, test_years
rm(list = setdiff(ls(), c("data","train_df","test_df","prep_all","sel_all","train_years","test_years")))

save.image(paste0("data/1_workspace_feat_selection_623Vars", format(Sys.Date(), "%d-%m-%Y"), ".RData"))


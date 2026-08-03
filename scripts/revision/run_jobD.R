# run_jobD.R — r05 (métricas ponderadas) + r08 (significado práctico) + r09 (SHAP dominios ± lag).
# Carga UNA sola vez el archivo de resultados del conjunto reducido y reconstruye
# train/test exactamente como 3_shap_analysis.R y 2_models.R.
# Outputs en revision/analysis y revision/tables.

# Los boosters guardados se serializaron con xgboost 1.7.11.1 y xgboost 3.x no puede leer
# ese formato. Si la variable de entorno XGB_COMPAT_LIB apunta a una librería con la
# versión 1.7.11.1, esa ruta se antepone a .libPaths().
compat_lib <- Sys.getenv("XGB_COMPAT_LIB", unset = "")   # librería R con xgboost 1.7.11.1
if (dir.exists(file.path(compat_lib, "xgboost"))) .libPaths(c(compat_lib, .libPaths()))
suppressPackageStartupMessages({
  library(xgboost)
  library(tidyverse); library(workflows); library(recipes); library(parsnip)
  library(yardstick)
})
cat("xgboost cargado:", as.character(packageVersion("xgboost")), "\n")
source("scripts/revision/utils_folds.R")
source("scripts/revision/utils_eval.R")
source("scripts/revision/domain_map.R")

cat("== JOB D: cargando leaderboard RData...\n")
load("results/2_results_leaderboard_reduced_dataset_09-11-2025.RData")
load("data/1_workspace_feat_selection_623Vars07-11-2025.RData")  # data, sel_all
set.seed(2025)

# ---- Reconstrucción idéntica a la de 3_shap_analysis.R ----
data <- data |>
  arrange(eap_anonym_cod, year) |>
  group_by(eap_anonym_cod) |>
  mutate(y_lag1 = dplyr::lag(acsc_100mil_hab, 1)) |>
  ungroup()
years <- sort(unique(data$year))
cut_idx <- floor(length(years) * 0.90)
train_years <- years[seq_len(cut_idx)]
test_years  <- years[(cut_idx + 1):length(years)]
train_df <- data |> filter(year %in% train_years)
test_df  <- data |> filter(year %in% test_years)
predictors <- unique(c(intersect(sel_all, names(data)), "y_lag1"))
train_df <- train_df |> select(all_of(c("acsc_100mil_hab","eap_anonym_cod","year", predictors)))
test_df  <- test_df  |> select(all_of(c("acsc_100mil_hab","eap_anonym_cod","year", predictors)))
cat("test_df:", nrow(test_df), "x", ncol(test_df), "\n")

dir.create("revision/analysis", showWarnings = FALSE, recursive = TRUE)
dir.create("revision/tables",   showWarnings = FALSE, recursive = TRUE)

# ---- Predicciones de todos los modelos guardados sobre test 2023 ----
fits <- list(
  Lasso           = out_lasso$final_fit,
  Ridge           = out_ridge$final_fit,
  DecisionTree    = out_tree$final_fit,
  RandomForest    = out_rf$final_fit,
  XGBoost_default = out_xgb_default$final_fit,
  SVM_RBF         = out_svm$final_fit,
  MARS            = out_mars$final_fit
)
preds_all <- imap(fits, function(f, nm) {
  tryCatch({
    p <- predict(f, test_df)$.pred
    tibble(model = nm, eap = test_df$eap_anonym_cod,
           truth = test_df$acsc_100mil_hab, pred = p)
  }, error = function(e) {
    cat("  [predict", nm, "FALLÓ]:", conditionMessage(e), "\n"); NULL
  })
})
preds_all <- compact(preds_all)
preds_all$Naive_lag1 <- tibble(model = "Naive_lag1", eap = test_df$eap_anonym_cod,
                               truth = test_df$acsc_100mil_hab, pred = test_df$y_lag1)
preds_df <- bind_rows(preds_all)
write_csv(preds_df, "revision/analysis/test_predictions_all_models.csv")
cat("Predicciones test guardadas (", nrow(preds_df), "filas )\n")

# ================= r05 — Métricas ponderadas por población =================
cat("\n== r05: métricas ponderadas ==\n")
w_var <- if ("assigned_pop" %in% names(test_df)) "assigned_pop" else "poblacio_assignada_i_atesa"
cat("Peso usado:", w_var, "| NAs:", sum(is.na(test_df[[w_var]])), "\n")
w_vec <- test_df[[w_var]]
w_vec[is.na(w_vec)] <- median(w_vec, na.rm = TRUE)
summary(w_vec) |> print()

set.seed(2025)
perf_w <- map_dfr(names(preds_all), function(nm) {
  df <- preds_all[[nm]] |> mutate(w = w_vec) |> filter(!is.na(pred))
  model_performance_weighted(nm, df, B = 1000)
})
print(perf_w, n = 30)
write_csv(perf_w, "revision/analysis/weighted_metrics.csv")

# tabla comparativa RMSE no ponderado vs ponderado
unw <- map_dfr(names(preds_all), function(nm) {
  df <- preds_all[[nm]] |> filter(!is.na(pred))
  point_metrics(df) |> mutate(model = nm)
}) |> filter(metric == "rmse") |> select(model, rmse_unweighted = estimate)
cmp <- perf_w |> filter(metric == "rmse_w") |>
  select(model, rmse_weighted = estimate, ci_low, ci_high) |>
  left_join(unw, by = "model") |>
  arrange(rmse_weighted)
print(cmp)
tab5 <- cmp |> transmute(
  Model = model,
  `RMSE (unweighted)` = sprintf("%.1f", rmse_unweighted),
  `RMSE (pop.-weighted)` = sprintf("%.1f (%.1f--%.1f)", rmse_weighted, ci_low, ci_high))
write_booktabs(tab5, "revision/tables/tab_weighted_metrics.tex",
  caption = "Population-weighted test-set error (weights: assigned population; 95\\% bootstrap CIs, B=1{,}000) compared with unweighted RMSE",
  label = "tab:weighted_metrics", digits = 1)
cat("== r05 DONE ==\n")

# ================= r08 — Significado práctico del 19% =================
cat("\n== r08: significado práctico ==\n")
best_nm <- "Lasso"   # mejor RMSE test publicado; XGB usado para interpretabilidad
top_q <- 0.20

practical <- map_dfr(c(best_nm, "XGBoost_default", "Naive_lag1"), function(nm) {
  df <- preds_all[[nm]] |> filter(!is.na(pred))
  thr_true <- quantile(df$truth, 1 - top_q)
  thr_pred <- quantile(df$pred,  1 - top_q)
  high_true <- df$truth >= thr_true
  high_pred <- df$pred  >= thr_pred
  tibble(
    model = nm,
    n = nrow(df),
    sens_top20 = sum(high_true & high_pred) / sum(high_true),
    ppv_top20  = sum(high_true & high_pred) / sum(high_pred),
    spearman   = cor(df$truth, df$pred, method = "spearman"),
    mae        = mae_vec(df$truth, df$pred),
    rmse       = rmse_vec(df$truth, df$pred)
  )
})
print(practical)

med_pop <- median(w_vec)
practical <- practical |>
  mutate(mae_admissions_median_pct = mae / 1e5 * med_pop)
cat("Población mediana EAP:", med_pop,
    "-> MAE en nº de hospitalizaciones para el EAP mediano:\n")
print(practical |> select(model, mae, mae_admissions_median_pct))

write_csv(practical, "revision/analysis/practical_significance.csv")
tab8 <- practical |> transmute(
  Model = model,
  `Sens. top-20\\%` = sprintf("%.2f", sens_top20),
  `PPV top-20\\%`  = sprintf("%.2f", ppv_top20),
  `Spearman $\\rho$` = sprintf("%.2f", spearman),
  `MAE (rate)` = sprintf("%.1f", mae),
  `MAE (admissions, median PCT)` = sprintf("%.1f", mae_admissions_median_pct))
write_booktabs(tab8, "revision/tables/tab_practical_significance.tex",
  caption = "Practical planning value of the predictive gain: identification of the top-20\\% burden quintile, rank stability, and mean absolute error translated into annual admissions for the median-population PCT (test year 2023)",
  label = "tab:practical_significance", digits = 2)
cat("== r08 DONE ==\n")

# ================= r09 — SHAP por dominios con/sin y_lag1 + grouped importance =================
cat("\n== r09: SHAP dominios ± lag ==\n")
wf   <- out_xgb_default$final_fit
rx   <- workflows::extract_recipe(wf)
fitp <- workflows::extract_fit_parsnip(wf)
bst  <- parsnip::extract_fit_engine(fitp)
mold <- workflows::extract_mold(wf)
pred_cols <- colnames(mold$predictors)

X_eval <- bake(rx, new_data = test_df, composition = "data.frame")[, pred_cols, drop = FALSE]
dm_x   <- xgb.DMatrix(data.matrix(X_eval))
Sh <- predict(bst, newdata = dm_x, predcontrib = TRUE)
bias_name <- intersect(colnames(Sh), c("BIAS", "BASE_VALUE"))[1]
S <- Sh[, setdiff(colnames(Sh), bias_name), drop = FALSE]
cat("Matriz SHAP:", nrow(S), "x", ncol(S), "\n")

# columnas post-dummy -> variable original: prefijo más largo que matchea un predictor original
orig_vars <- setdiff(predictors, character(0))
match_orig <- function(col) {
  hits <- orig_vars[startsWith(col, orig_vars)]
  if (length(hits) == 0) return(col)
  hits[which.max(nchar(hits))]
}
col_map <- tibble(shap_col = colnames(S)) |>
  mutate(variable = vapply(shap_col, match_orig, character(1)))

mean_abs <- tibble(shap_col = colnames(S),
                   mean_abs_shap = colMeans(abs(S), na.rm = TRUE)) |>
  left_join(col_map, by = "shap_col") |>
  group_by(variable) |>
  summarise(mean_abs_shap = sum(mean_abs_shap), .groups = "drop")  # suma sobre dummies

dm_map <- map_domains(mean_abs$variable)
shap_dom <- mean_abs |>
  left_join(dm_map |> select(variable, domain), by = "variable") |>
  mutate(domain = coalesce(domain, "UNMAPPED"))

shares <- function(df) df |>
  group_by(domain) |>
  summarise(total_abs_shap = sum(mean_abs_shap), .groups = "drop") |>
  mutate(share = total_abs_shap / sum(total_abs_shap) * 100) |>
  arrange(desc(share))

sh_incl <- shares(shap_dom)                                        |> mutate(version = "including y_lag1")
sh_excl <- shares(shap_dom |> filter(variable != "y_lag1"))        |> mutate(version = "excluding y_lag1")
dom_shares <- bind_rows(sh_incl, sh_excl)
print(dom_shares, n = 30)
write_csv(dom_shares, "revision/analysis/domain_shares_lag.csv")
write_csv(shap_dom |> arrange(desc(mean_abs_shap)),
          "revision/analysis/shap_by_variable_r09.csv")

wide <- dom_shares |>
  select(domain, share, version) |>
  pivot_wider(names_from = version, values_from = share) |>
  arrange(desc(`excluding y_lag1`))
tab9 <- wide |> transmute(
  Domain = domain,
  `Share incl. lag (\\%)` = sprintf("%.1f", `including y_lag1`),
  `Share excl. lag (\\%)` = sprintf("%.1f", `excluding y_lag1`))
write_booktabs(tab9, "revision/tables/tab_domain_shares_lag.tex",
  caption = "Domain-level decomposition of mean absolute SHAP contributions (XGBoost, test year 2023), including and excluding the autoregressive term",
  label = "tab:domain_shares_lag", digits = 1)

# correlaciones entre variables top (transparencia sobre SHAP bajo correlación)
top10 <- mean_abs |> arrange(desc(mean_abs_shap)) |> slice_head(n = 10) |> pull(variable)
top10_num <- intersect(top10, names(test_df)[sapply(test_df, is.numeric)])
ct <- cor(test_df[, top10_num], use = "pairwise.complete.obs", method = "spearman")
write.csv(round(ct, 2), "revision/analysis/top10_shap_correlations.csv")
cat("Correlaciones Spearman top-10 guardadas. Máx |rho| off-diagonal:",
    max(abs(ct[upper.tri(ct)])), "\n")
cat("== r09 DONE ==\n")
cat("\n== JOB D COMPLETO ==\n")

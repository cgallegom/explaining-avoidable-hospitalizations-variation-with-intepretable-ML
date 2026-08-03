# r04_stronger_baselines.R - conventional statistical baselines.
# Three comparators under the same temporal protocol and bootstrap as 2_models.R:
#   B1: linear autoregression          acsc ~ y_lag1
#   B2: linear AR + core covariates    acsc ~ y_lag1 + assigned_pop + socioeconomic + rural/urban
#   B3: entity fixed-effects panel AR  feols(acsc ~ y_lag1 | eap)
# No year fixed effects: the test year would not be estimable.
# Missing predictors are imputed with the training median, mirroring the
# step_impute_median used in the modelling recipes.
# Outputs: revision/analysis/baselines_leaderboard.csv, revision/tables/tab_baselines.tex

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(purrr); library(fixest)
})
source("scripts/revision/utils_folds.R")
source("scripts/revision/utils_eval.R")

filt <- readRDS("data/0_1_filteredVars.RDS")
set.seed(2025)

d  <- add_lag(filt)
sp <- temporal_split(d)

# ---- covariables núcleo (interpretables, disponibles) ----
core_candidates <- c("assigned_pop", "socioeconomic_index", "caract_eap_eaptipus2")
core <- intersect(core_candidates, names(d))
cat("== r04: covariables núcleo disponibles:", paste(core, collapse = ", "), "==\n")

vars_needed <- c("acsc_100mil_hab", "eap_anonym_cod", "year", "y_lag1", core)
tr <- sp$train_df |> select(all_of(vars_needed))
te <- sp$test_df  |> select(all_of(vars_needed))

# Imputación mediana (numéricas) y moda (categóricas) aprendida en train
imp_num <- tr |> summarise(across(where(is.numeric), \(x) median(x, na.rm = TRUE)))
impute_df <- function(df) {
  for (v in names(df)) {
    if (v %in% c("eap_anonym_cod", "year")) next
    if (is.numeric(df[[v]]) && v %in% names(imp_num)) {
      df[[v]][is.na(df[[v]])] <- imp_num[[v]]
    } else if (!is.numeric(df[[v]])) {
      mode_v <- names(sort(table(tr[[v]]), decreasing = TRUE))[1]
      df[[v]][is.na(df[[v]])] <- mode_v
    }
  }
  df
}
tr_i <- impute_df(tr); te_i <- impute_df(te)
# el target del train no se imputa; filas train sin y_lag1 real se mantienen (ya imputadas):
# espejo exacto del tratamiento de los modelos ML (recipes imputan y_lag1 del primer año).

# ---- Definición de los tres baselines ----
fit_b1 <- function(df) lm(acsc_100mil_hab ~ y_lag1, data = df)
fit_b2 <- function(df) {
  f <- reformulate(c("y_lag1", core), response = "acsc_100mil_hab")
  lm(f, data = df)
}
fit_b3 <- function(df) feols(acsc_100mil_hab ~ y_lag1 | eap_anonym_cod, data = df)

predict_b3 <- function(m, newdata, train_data) {
  # beta*y_lag1 + FE de entidad; entidades no vistas -> media de los FE (documentado)
  fe <- fixef(m)$eap_anonym_cod
  beta <- coef(m)[["y_lag1"]]
  fe_val <- fe[as.character(newdata$eap_anonym_cod)]
  n_unseen <- sum(is.na(fe_val))
  if (n_unseen > 0) fe_val[is.na(fe_val)] <- mean(fe)
  attr(fe_val, "n_unseen") <- n_unseen
  list(pred = beta * newdata$y_lag1 + unname(fe_val), n_unseen = n_unseen)
}

baselines <- list(
  OLS_AR       = list(fit = fit_b1, type = "lm"),
  OLS_AR_core  = list(fit = fit_b2, type = "lm"),
  FE_panel_AR  = list(fit = fit_b3, type = "fixest")
)

# ---- CV por folds (mismos 4 folds) ----
folds <- make_cv_folds(tr_i)
# tryCatch por fold: en el fold 1 (train=2018) y_lag1 imputado es constante -> AR no estimable
# (los modelos ML del leaderboard afrontan el mismo fold vía step_zv; aquí se reporta NA y se anota)
cv_rmse <- imap_dfr(baselines, function(b, nm) {
  map2_dfr(folds$splits, folds$id, function(s, id) {
    an <- rsample::analysis(s); as_ <- rsample::assessment(s)
    r <- tryCatch({
      m <- b$fit(an)
      p <- if (b$type == "lm") predict(m, newdata = as_) else predict_b3(m, as_, an)$pred
      rmse_vec(as_$acsc_100mil_hab, p)
    }, error = function(e) { cat("  [fold", id, nm, "no estimable]:", conditionMessage(e), "\n"); NA_real_ })
    tibble(model = nm, resample = id, rmse = r)
  })
})
cat("\nRMSE por fold:\n"); print(cv_rmse |> tidyr::pivot_wider(names_from = model, values_from = rmse))

# ---- Ajuste final en train completo + test 2023 + bootstrap CI ----
set.seed(2025)
results <- imap(baselines, function(b, nm) {
  m <- b$fit(tr_i)
  if (b$type == "lm") {
    p <- predict(m, newdata = te_i); n_unseen <- NA_integer_
  } else {
    pr <- predict_b3(m, te_i, tr_i); p <- pr$pred; n_unseen <- pr$n_unseen
  }
  preds <- tibble(truth = te_i$acsc_100mil_hab, pred = p,
                  eap = te_i$eap_anonym_cod)
  perf  <- model_performance_with_ci(nm, preds |> filter(!is.na(pred)), B = 1000)
  list(model = m, preds = preds, perf = perf, n_unseen = n_unseen)
})

perf_all <- bind_rows(map(results, "perf"))
cat("\n== Performance test 2023 (con IC bootstrap B=1000) ==\n")
print(perf_all, n = 20)
if (!is.na(results$FE_panel_AR$n_unseen))
  cat("FE_panel_AR: entidades de test sin FE estimado (media global usada):",
      results$FE_panel_AR$n_unseen, "\n")

# ---- Outputs ----
dir.create("revision/analysis", showWarnings = FALSE, recursive = TRUE)
dir.create("revision/tables",   showWarnings = FALSE, recursive = TRUE)
write_csv(perf_all, "revision/analysis/baselines_leaderboard.csv")
write_csv(cv_rmse,  "revision/analysis/baselines_cv_rmse.csv")
saveRDS(map(results, "preds"), "revision/analysis/baseline_preds.rds")

tab <- perf_all |>
  tidyr::pivot_wider(names_from = metric, values_from = c(estimate, ci_low, ci_high)) |>
  transmute(Model = model,
            RMSE = sprintf("%.1f (%.1f--%.1f)", estimate_rmse, ci_low_rmse, ci_high_rmse),
            MAE  = sprintf("%.1f (%.1f--%.1f)", estimate_mae,  ci_low_mae,  ci_high_mae),
            `R$^2$` = sprintf("%.2f (%.2f--%.2f)", estimate_rsq, ci_low_rsq, ci_high_rsq))
write_booktabs(tab, "revision/tables/tab_baselines.tex",
               caption = "Conventional statistical baselines evaluated under the identical temporal protocol (train 2018--2022, test 2023; 95\\% bootstrap CIs, B=1{,}000)",
               label = "tab:baselines", digits = 1)

writeLines(c(
  "# r04 — Baselines estadísticos (test 2023)", "",
  paste(capture.output(print(as.data.frame(perf_all))), collapse = "\n"), "",
  "",
  "Núcleo B2:", paste(core, collapse = ", ")
), "revision/analysis/r04_notes.md")
cat("== r04 DONE ==\n")

# r07_ridge_diagnostic.R - diagnostic of the Ridge fit on the full feature set.
# Loads the full-feature results archive and inspects the selected penalty against
# the tuning grid, the scale of the predictions, and the decomposition of the error.
# Memory-heavy: the full-feature archive is loaded whole, so this script is meant to
# run on its own rather than alongside other large R jobs.
# Outputs: revision/analysis/ridge_diagnostic.md,
#          revision/analysis/ridge_diagnostic_data.csv

suppressPackageStartupMessages({
  library(tidyverse); library(workflows); library(recipes); library(parsnip); library(glmnet)
})

cat("== r07: cargando RData full (240MB)...\n")
load("results/2_results_leaderboard_full_623vars_dataset_10-11-2025.RData")
data <- readRDS("data/0_1_filteredVars.RDS")
set.seed(2025)

data <- data |>
  arrange(eap_anonym_cod, year) |>
  group_by(eap_anonym_cod) |>
  mutate(y_lag1 = dplyr::lag(acsc_100mil_hab, 1)) |>
  ungroup()
years <- sort(unique(data$year))
cut_idx <- floor(length(years) * 0.90)
test_df  <- data |> filter(year %in% years[(cut_idx + 1):length(years)])
train_df <- data |> filter(year %in% years[seq_len(cut_idx)])

# ---- 1) Hiperparámetro seleccionado vs grid ----
cat("\nbest_params Ridge:\n"); print(out_ridge$best_params)
cv_res <- tryCatch(tune::collect_metrics(out_ridge$resamples), error = function(e) NULL)
if (!is.null(cv_res)) {
  rr <- cv_res |> filter(.metric == "rmse") |> arrange(penalty)
  cat("\nRMSE de CV por penalty (grid completo):\n")
  print(rr |> select(penalty, mean, std_err), n = 25)
  cat("\n¿Lambda óptimo en el borde del grid?:",
      out_ridge$best_params$penalty %in% range(rr$penalty), "\n")
}

# ---- 2) Escala de las predicciones en test ----
p <- predict(out_ridge$final_fit, test_df)$.pred
tr <- test_df$acsc_100mil_hab
cat("\nDistribución truth: "); print(summary(tr))
cat("Distribución pred Ridge full: "); print(summary(p))
cat("N |pred| > 3x max(truth):", sum(abs(p) > 3 * max(tr)), "de", length(p), "\n")

# top outliers de error
err <- tibble(eap = test_df$eap_anonym_cod, truth = tr, pred = p,
              abs_err = abs(tr - p)) |> arrange(desc(abs_err))
cat("\nTop-10 errores absolutos:\n"); print(head(err, 10))
rmse_all <- sqrt(mean((tr - p)^2))
rmse_trim <- sqrt(mean((err$truth[-(1:10)] - err$pred[-(1:10)])^2))
cat("\nRMSE completo:", round(rmse_all, 1),
    "| RMSE sin top-10 outliers:", round(rmse_trim, 1), "\n")

# ---- 3) Comparación con Lasso full (mismo preprocesado, penalización L1) ----
p_lasso <- predict(out_lasso$final_fit, test_df)$.pred
cat("\nRMSE Lasso full:", round(sqrt(mean((tr - p_lasso)^2)), 1), "\n")

dir.create("revision/analysis", showWarnings = FALSE, recursive = TRUE)
write_csv(err, "revision/analysis/ridge_diagnostic_data.csv")

notes <- c(
  "# r07 — Diagnóstico Ridge full-feature", "",
  sprintf("- Lambda seleccionado: %s (¿borde del grid?: ver log).",
          paste(round(out_ridge$best_params$penalty, 6), collapse = ", ")),
  sprintf("- RMSE test completo: %.1f | sin top-10 outliers: %.1f", rmse_all, rmse_trim),
  sprintf("- Predicciones fuera de escala (>3x max truth): %d de %d", sum(abs(p) > 3 * max(tr)), length(p)),
  sprintf("- Lasso full con el mismo preprocesado: RMSE %.1f", sqrt(mean((tr - p_lasso)^2))),
  "",
  "Interpretación preliminar: con p(~623 con dummies) frente a n_train=1867 y bloques de",
  "predictores casi colineales, Ridge con lambda infra-seleccionado no controla la varianza:",
  "coeficientes grandes en direcciones mal condicionadas -> predicciones fuera de rango al",
  "extrapolar en el año de test. La penalización L1 (Lasso) anula esas direcciones y no lo sufre.",
  "Ver log del script para el grid completo de CV."
)
writeLines(notes, "revision/analysis/ridge_diagnostic.md")
cat("== r07 DONE ==\n")

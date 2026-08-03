# r06_threshold_sensitivity.R - sensitivity of the selected covariate set to the
# selection thresholds. Sweeps the rule
#   sel_all = {stability >= s under Boruta or Elastic Net} UNION {cumulative SHAP <= c}
# over s in {0.5, 0.6, 0.7, 1.0} and c in {0.80, 0.85, 0.90, 0.95}, reporting set size
# and Jaccard similarity against the published 251-covariate set.
# Runs on the stored selection artefacts: Boruta is not re-executed.
# NOTE: the original selection used two folds, so observed fold shares take only the
# values 0.5 and 1.0; thresholds of 0.6 and above mean 'selected in both folds'.
# Outputs: revision/analysis/threshold_sensitivity.csv,
#          revision/tables/tab_threshold_sensitivity.tex

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(purrr)
})
source("scripts/revision/utils_eval.R")

art <- readRDS("data/1_artefactos_feat_selection_623Vars07-11-2025.rds")
boruta_stability <- art$boruta_stability
enet_stability   <- art$enet_stability
shap_summary     <- art$shap_summary
sel_all          <- art$sel_all
# universo de predictores evaluados = variables con SHAP o estabilidad registrada
predictor_names <- unique(c(shap_summary$var, boruta_stability$var, enet_stability$var))

cat("== r06: artefactos cargados ==\n")
cat("boruta_stability:", nrow(boruta_stability), "vars | pct únicos:",
    paste(sort(unique(boruta_stability$pct)), collapse = ","), "\n")
cat("enet_stability  :", nrow(enet_stability), "vars | pct únicos:",
    paste(sort(unique(enet_stability$pct)), collapse = ","), "\n")
cat("shap_summary    :", nrow(shap_summary), "vars\n")
cat("sel_all publicado:", length(sel_all), "\n\n")

build_sel <- function(s_thr, c_thr) {
  stable <- union(
    boruta_stability |> filter(pct >= s_thr) |> pull(var),
    enet_stability   |> filter(pct >= s_thr) |> pull(var)
  )
  shap_top <- shap_summary |>
    arrange(desc(mean_shap)) |>
    mutate(cumshare = cumsum(mean_shap / sum(mean_shap))) |>
    filter(cumshare <= c_thr) |>
    pull(var)
  if (length(shap_top) < 20) shap_top <- shap_summary |> arrange(desc(mean_shap)) |>
      slice_head(n = 20) |> pull(var)
  intersect(union(stable, shap_top), predictor_names)
}

jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

grid <- expand_grid(stability = c(0.5, 0.6, 0.7, 1.0),
                    shap_cum  = c(0.80, 0.85, 0.90, 0.95))

sens <- grid |>
  mutate(sel = map2(stability, shap_cum, build_sel),
         n_selected = map_int(sel, length),
         jaccard_vs_251 = map_dbl(sel, ~ jaccard(.x, sel_all)),
         overlap_n = map_int(sel, ~ length(intersect(.x, sel_all)))) |>
  select(-sel)

print(sens, n = 20)

# Verificación: la celda (0.6, 0.90) debe reproducir las 251 publicadas
check <- sens |> filter(stability == 0.6, shap_cum == 0.90)
cat("\nCheck reproducción regla publicada (0.6, 0.90): n =", check$n_selected,
    "| Jaccard =", round(check$jaccard_vs_251, 3), "(esperado n=251, J=1)\n")

dir.create("revision/analysis", showWarnings = FALSE, recursive = TRUE)
dir.create("revision/tables",   showWarnings = FALSE, recursive = TRUE)
write_csv(sens, "revision/analysis/threshold_sensitivity.csv")

tab <- sens |>
  transmute(`Stability thr.` = stability, `Cum. SHAP thr.` = shap_cum,
            `Set size` = n_selected, `Overlap with 251` = overlap_n,
            Jaccard = round(jaccard_vs_251, 2))
write_booktabs(tab, "revision/tables/tab_threshold_sensitivity.tex",
               caption = "Sensitivity of the selected feature set to the multi-signal ensemble thresholds. The published rule (stability $\\geq$0.6, cumulative SHAP $\\leq$0.90) yields 251 covariates",
               label = "tab:threshold_sensitivity", digits = 2)
cat("== r06 DONE ==\n")

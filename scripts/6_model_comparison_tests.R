# 6_model_comparison_tests.R - full versus reduced feature set.
# Paired t-test and Wilcoxon signed-rank test on the cross-validation RMSE of each
# algorithm, comparing the 623-column feature set against the 251 selected
# covariates.
# Outputs: results/model_comparison_full_vs_reduced_*.xlsx

# ---- Paquetes ----
library(tidyverse)
library(writexl)
library(readxl)

# ---- Configuración ----
results_dir <- "results"
output_file <- paste0(results_dir, "/model_comparison_full_vs_reduced_", 
                     format(Sys.Date(), "%d-%m-%Y"), ".xlsx")

# Archivos de diagnósticos producidos por 2_models.R con cada valor de workspace_choice
file_full <- list.files(results_dir, pattern = "model_diagnostics_full_623vars_dataset.*\\.xlsx$",
                       full.names = TRUE) %>% tail(1)
file_reduced <- list.files(results_dir, pattern = "model_diagnostics_reduced_dataset.*\\.xlsx$",
                          full.names = TRUE) %>% tail(1)

# Validar que existen los archivos
if (length(file_full) == 0 | length(file_reduced) == 0) {
  stop("No se encontraron los archivos de diagnosticos: 2_models.R debe haberse ejecutado con workspace_choice 1 y 2.")
}

cat("=== Archivos encontrados ===\n")
cat("Full dataset:", file_full, "\n")
cat("Reduced dataset:", file_reduced, "\n\n")

# ---- Cargar datos ----
rmse_full <- read_excel(file_full, sheet = "rmse_by_fold")
rmse_reduced <- read_excel(file_reduced, sheet = "rmse_by_fold")

# Verificar modelos disponibles en ambos archivos
models_full <- unique(rmse_full$model)
models_reduced <- unique(rmse_reduced$model)
models_common <- intersect(models_full, models_reduced)

cat("=== Modelos disponibles para comparación ===\n")
print(models_common)
cat("\n")

# ---- Función para realizar tests pareados ----
paired_comparison <- function(model_name, df_full, df_reduced) {
  # Filtrar RMSE del modelo
  rmse_f <- df_full %>% filter(model == model_name) %>% arrange(resample)
  rmse_r <- df_reduced %>% filter(model == model_name) %>% arrange(resample)
  
  # Validar que tienen los mismos folds
  if (!identical(rmse_f$resample, rmse_r$resample)) {
    warning(paste("Los folds no coinciden para el modelo:", model_name))
    return(NULL)
  }
  
  n_folds <- nrow(rmse_f)
  
  # Extraer vectores de RMSE
  rmse_full_vec <- rmse_f$rmse
  rmse_reduced_vec <- rmse_r$rmse
  
  # Calcular diferencias (REDUCED - FULL)
  # Diferencia negativa = Reduced es mejor (menor RMSE)
  diff_vec <- rmse_reduced_vec - rmse_full_vec
  diff_mean <- mean(diff_vec)
  diff_sd <- sd(diff_vec)
  
  # Test t pareado (H1: reduced < full, es decir, reduced mejora)
  t_test <- t.test(rmse_reduced_vec, rmse_full_vec, 
                   paired = TRUE, 
                   alternative = "less")  # H1: mu_reduced < mu_full
  
  # Test de Wilcoxon pareado (no paramétrico)
  w_test <- wilcox.test(rmse_reduced_vec, rmse_full_vec, 
                        paired = TRUE, 
                        alternative = "less",  # H1: reduced < full
                        exact = FALSE)
  
  # Tamaño del efecto (Cohen's d para muestras pareadas)
  # Negativo = Reduced tiene menor RMSE (mejor)
  cohens_d <- diff_mean / diff_sd
  
  # Clasificación del efecto
  effect_size <- case_when(
    abs(cohens_d) < 0.2 ~ "trivial",
    abs(cohens_d) < 0.5 ~ "small",
    abs(cohens_d) < 0.8 ~ "medium",
    TRUE ~ "large"
  )
  
  # IC 95% de la diferencia (del test t)
  ci_diff <- t_test$conf.int
  
  # Resultados consolidados
  tibble(
    model = model_name,
    n_folds = n_folds,
    # Estadísticas descriptivas
    rmse_full_mean = mean(rmse_full_vec),
    rmse_full_sd = sd(rmse_full_vec),
    rmse_reduced_mean = mean(rmse_reduced_vec),
    rmse_reduced_sd = sd(rmse_reduced_vec),
    diff_mean = diff_mean,  # Reduced - Full (negativo = Reduced mejor)
    diff_sd = diff_sd,
    diff_ci_low = ci_diff[1],
    diff_ci_high = ci_diff[2],
    # Test t pareado
    t_statistic = t_test$statistic,
    t_df = t_test$parameter,
    t_pvalue = t_test$p.value,
    # Test de Wilcoxon
    w_statistic = w_test$statistic,
    w_pvalue = w_test$p.value,
    # Tamaño del efecto
    cohens_d = cohens_d,
    effect_size = effect_size,
    # Interpretación
    significant_t = t_pvalue < 0.05,
    significant_w = w_pvalue < 0.05,
    reduced_better = diff_mean < 0  # TRUE si Reduced tiene menor RMSE
  )
}

# ---- Ejecutar comparaciones para todos los modelos ----
cat("=== Ejecutando tests pareados ===\n")

comparison_results <- map_dfr(models_common, function(m) {
  cat("Procesando:", m, "\n")
  paired_comparison(m, rmse_full, rmse_reduced)
})

# Ordenar por p-value del test t
comparison_results <- comparison_results %>%
  arrange(t_pvalue)

# ---- Tabla de RMSE por fold (formato wide para inspección visual) ----
rmse_comparison_wide <- rmse_full %>%
  select(model, resample, rmse_full = rmse) %>%
  left_join(
    rmse_reduced %>% select(model, resample, rmse_reduced = rmse),
    by = c("model", "resample")
  ) %>%
  mutate(diff = rmse_reduced - rmse_full) %>%  # Reduced - Full (negativo = Reduced mejor)
  arrange(model, resample)

# ---- Resumen ejecutivo ----
summary_stats <- comparison_results %>%
  summarise(
    total_models = n(),
    significant_t = sum(significant_t, na.rm = TRUE),
    significant_w = sum(significant_w, na.rm = TRUE),
    mean_cohens_d = mean(cohens_d, na.rm = TRUE),
    median_cohens_d = median(cohens_d, na.rm = TRUE)
  )

# ---- Visualización: Boxplot de diferencias por modelo ----
plot_data <- rmse_comparison_wide %>%
  select(model, resample, diff)

p_boxplot <- ggplot(plot_data, aes(x = reorder(model, diff, FUN = median), y = diff)) +
  geom_boxplot(fill = "steelblue", alpha = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = 1) +
  coord_flip() +
  labs(
    title = "Diferencia de RMSE por modelo (Reduced - Full)",
    subtitle = "Valores negativos indican que el dataset reducido tiene MEJOR rendimiento",
    x = "Modelo",
    y = "Diferencia RMSE (Reduced - Full)"
  ) +
  theme_minimal(base_size = 12)

# Guardar plot
ggsave(paste0(results_dir, "/boxplot_rmse_differences_",
              format(Sys.Date(), "%d-%m-%Y"), ".png"),
       plot = p_boxplot, width = 10, height = 6, dpi = 300)

# ---- Visualización: Líneas pareadas (Slope chart) ----
plot_paired <- rmse_comparison_wide %>%
  pivot_longer(cols = c(rmse_full, rmse_reduced), 
               names_to = "dataset", 
               values_to = "rmse") %>%
  mutate(dataset = recode(dataset, 
                         rmse_full = "Full (623 vars)",
                         rmse_reduced = "Reduced"))

p_slopes <- ggplot(plot_paired, aes(x = dataset, y = rmse, group = model, color = model)) +
  geom_line(alpha = 0.7, linewidth = 1) +
  geom_point(size = 3) +
  facet_wrap(~resample, ncol = 2) +
  labs(
    title = "RMSE por fold: Full vs. Reduced dataset",
    subtitle = "Cada línea representa un modelo",
    x = NULL,
    y = "RMSE"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave(paste0(results_dir, "/slopechart_rmse_by_fold_",
              format(Sys.Date(), "%d-%m-%Y"), ".png"),
       plot = p_slopes, width = 12, height = 8, dpi = 300)

# ---- Guardar resultados en Excel ----
write_xlsx(
  list(
    summary = summary_stats,
    comparison_results = comparison_results,
    rmse_by_fold_wide = rmse_comparison_wide,
    interpretation_guide = tibble(
      field = c("diff_mean", "t_pvalue", "w_pvalue", "cohens_d", "effect_size", "reduced_better"),
      description = c(
        "Diferencia media de RMSE (Reduced - Full). Negativo = Reduced es mejor",
        "p-value del test t pareado (H1: Reduced < Full). < 0.05 = significativo",
        "p-value del test de Wilcoxon (no paramétrico). < 0.05 = significativo",
        "Tamaño del efecto (Cohen's d). Negativo = Reduced mejor. |d|: 0.2=small, 0.5=medium, 0.8=large",
        "Clasificación del tamaño del efecto: trivial/small/medium/large",
        "TRUE si el dataset reducido tiene menor RMSE (mejor rendimiento)"
      )
    )
  ),
  path = output_file
)

# ---- Mostrar resultados en consola ----
cat("\n" ,rep("=", 80), "\n", sep = "")
cat("RESUMEN EJECUTIVO\n")
cat(rep("=", 80), "\n", sep = "")
cat("Total de modelos comparados:", summary_stats$total_models, "\n")
cat("Modelos con mejora significativa (test t, p<0.05):", summary_stats$significant_t, "\n")
cat("Modelos con mejora significativa (Wilcoxon, p<0.05):", summary_stats$significant_w, "\n")
cat("Cohen's d promedio:", round(summary_stats$mean_cohens_d, 3), "\n")
cat("Cohen's d mediana:", round(summary_stats$median_cohens_d, 3), "\n\n")

cat(rep("=", 80), "\n", sep = "")
cat("RESULTADOS DETALLADOS POR MODELO\n")
cat(rep("=", 80), "\n", sep = "")
print(comparison_results %>% 
        select(model, diff_mean, t_pvalue, w_pvalue, cohens_d, effect_size, 
               significant_t, significant_w), 
      n = Inf)

cat("\n", rep("=", 80), "\n", sep = "")
cat("INTERPRETACIÓN\n")
cat(rep("=", 80), "\n", sep = "")
cat("- diff_mean negativo: El dataset REDUCIDO tiene MENOR RMSE (mejor)\n")
cat("- diff_mean positivo: El dataset COMPLETO tiene MENOR RMSE (mejor)\n")
cat("- p-value < 0.05: Diferencia estadísticamente significativa (H1: Reduced < Full)\n")
cat("- Cohen's d negativo: Reduced mejor | positivo: Full mejor\n")
cat("- |d| < 0.5 (pequeño), 0.5-0.8 (mediano), > 0.8 (grande)\n")
cat("- IC no incluye 0: Diferencia significativa al 95% de confianza\n")
cat("- reduced_better = TRUE: Dataset reducido ganó para ese modelo\n\n")

cat("Archivos generados:\n")
cat("1. Excel:", output_file, "\n")
cat("2. Boxplot:", paste0(results_dir, "/boxplot_rmse_differences_", 
                          format(Sys.Date(), "%d-%m-%Y"), ".png"), "\n")
cat("3. Slope chart:", paste0(results_dir, "/slopechart_rmse_by_fold_", 
                             format(Sys.Date(), "%d-%m-%Y"), ".png"), "\n")

# ---- Tabla final para paper (LaTeX-ready) ----
# El IC de cada media se construye con la SD de ESE conjunto de folds (no con la SD de
# la diferencia pareada) y con el cuantil t de n_folds - 1 grados de libertad.
paper_table <- comparison_results %>%
  mutate(
    t_crit = qt(0.975, df = n_folds - 1),
    full_hw = t_crit * rmse_full_sd / sqrt(n_folds),
    reduced_hw = t_crit * rmse_reduced_sd / sqrt(n_folds),
    rmse_full_ci = paste0(round(rmse_full_mean, 2), " (",
                         round(rmse_full_mean - full_hw, 2), "–",
                         round(rmse_full_mean + full_hw, 2), ")"),
    rmse_reduced_ci = paste0(round(rmse_reduced_mean, 2), " (",
                            round(rmse_reduced_mean - reduced_hw, 2), "–",
                            round(rmse_reduced_mean + reduced_hw, 2), ")"),
    p_value_formatted = ifelse(t_pvalue < 0.001, "< 0.001",
                              sprintf("%.3f", t_pvalue)),
    significance = case_when(
      t_pvalue < 0.001 ~ "***",
      t_pvalue < 0.01 ~ "**",
      t_pvalue < 0.05 ~ "*",
      TRUE ~ ""
    ),
    winner = ifelse(reduced_better, "Reduced", "Full")  # Añade columna de ganador
  ) %>%
  select(model, rmse_full_ci, rmse_reduced_ci, 
         diff_mean, cohens_d, effect_size, p_value_formatted, significance, winner)

cat("\n", rep("=", 80), "\n", sep = "")
cat("TABLA PARA PUBLICACIÓN\n")
cat(rep("=", 80), "\n", sep = "")
print(paper_table, n = Inf)

# Guardar también en Excel
write_xlsx(
  list(
    paper_table = paper_table,
    notes = tibble(
      note = c(
        "* p < 0.05, ** p < 0.01, *** p < 0.001",
        "RMSE values: mean across CV folds (95% CI, t quantile with n_folds - 1 df)",
        "diff_mean: Reduced - Full (negative = Reduced is better)",
        "Cohen's d: effect size (negative = Reduced better; 0.2=small, 0.5=medium, 0.8=large)",
        "Winner: Model with lower RMSE (better performance)"
      )
    )
  ),
  path = paste0(results_dir, "/paper_table_", format(Sys.Date(), "%d-%m-%Y"), ".xlsx")
)

cat("\nTabla para paper guardada en:", 
    paste0(results_dir, "/paper_table_", format(Sys.Date(), "%d-%m-%Y"), ".xlsx"), "\n")

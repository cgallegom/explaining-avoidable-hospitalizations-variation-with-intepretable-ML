# utils_eval.R — Métricas e IC bootstrap idénticos a los de scripts/2_models.R, más
# las variantes ponderadas por población y un escritor de tablas booktabs.
# df_preds: tibble con columnas truth, pred (y opcionalmente w = peso poblacional).
# Semilla: los scripts que llaman a estas funciones fijan set.seed(2025) antes del
# bootstrap, igual que 2_models.R.

suppressPackageStartupMessages({
  library(dplyr)
  library(yardstick)
})

point_metrics <- function(df) {
  tibble(
    metric   = c("rmse", "mae", "rsq"),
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
    c(
      rmse = rmse_vec(df$truth[idx], df$pred[idx]),
      mae  = mae_vec(df$truth[idx], df$pred[idx]),
      rsq  = rsq_vec(df$truth[idx], df$pred[idx])
    )
  })
  boot_stats <- t(boot_stats) |> as.data.frame()
  tibble(
    metric  = c("rmse", "mae", "rsq"),
    ci_low  = sapply(c("rmse", "mae", "rsq"),
                     \(m) quantile(boot_stats[[m]], alpha_low, na.rm = TRUE)),
    ci_high = sapply(c("rmse", "mae", "rsq"),
                     \(m) quantile(boot_stats[[m]], alpha_high, na.rm = TRUE))
  )
}

model_performance_with_ci <- function(name, df_preds, B = 1000, conf = 0.95) {
  left_join(point_metrics(df_preds), bootstrap_ci(df_preds, B, conf), by = "metric") |>
    mutate(model = name) |>
    select(model, metric, estimate, ci_low, ci_high)
}

# ---- Population-weighted variants ----
# RMSE_w = sqrt( sum(w*(t-p)^2)/sum(w) );  MAE_w = sum(w*|t-p|)/sum(w)
# R2_w   = 1 - sum(w*(t-p)^2)/sum(w*(t-mean_w(t))^2)

point_metrics_weighted <- function(df) {
  stopifnot("w" %in% names(df))
  w <- df$w; e <- df$truth - df$pred
  mw <- sum(w * df$truth) / sum(w)
  tibble(
    metric   = c("rmse_w", "mae_w", "rsq_w"),
    estimate = c(
      sqrt(sum(w * e^2) / sum(w)),
      sum(w * abs(e)) / sum(w),
      1 - sum(w * e^2) / sum(w * (df$truth - mw)^2)
    )
  )
}

bootstrap_ci_weighted <- function(df, B = 1000, conf = 0.95) {
  n <- nrow(df)
  alpha_low  <- (1 - conf) / 2
  alpha_high <- 1 - alpha_low
  boot_stats <- replicate(B, {
    idx <- sample.int(n, size = n, replace = TRUE)
    point_metrics_weighted(df[idx, ])$estimate |>
      setNames(c("rmse_w", "mae_w", "rsq_w"))
  })
  boot_stats <- t(boot_stats) |> as.data.frame()
  tibble(
    metric  = c("rmse_w", "mae_w", "rsq_w"),
    ci_low  = sapply(c("rmse_w", "mae_w", "rsq_w"),
                     \(m) quantile(boot_stats[[m]], alpha_low, na.rm = TRUE)),
    ci_high = sapply(c("rmse_w", "mae_w", "rsq_w"),
                     \(m) quantile(boot_stats[[m]], alpha_high, na.rm = TRUE))
  )
}

model_performance_weighted <- function(name, df_preds, B = 1000, conf = 0.95) {
  left_join(point_metrics_weighted(df_preds),
            bootstrap_ci_weighted(df_preds, B, conf), by = "metric") |>
    mutate(model = name) |>
    select(model, metric, estimate, ci_low, ci_high)
}

# ---- Escritura de tablas booktabs sencillas ----
write_booktabs <- function(df, path, caption = "", label = "", digits = 2,
                           align = NULL) {
  df_f <- df |> mutate(across(where(is.numeric), \(x) formatC(x, format = "f", digits = digits, big.mark = ",")))
  body <- apply(df_f, 1, paste, collapse = " & ")
  if (is.null(align)) align <- paste0("l", strrep("r", ncol(df) - 1))
  lines <- c(
    "\\begin{table}[htbp]", "\\centering",
    sprintf("\\caption{%s}", caption),
    sprintf("\\label{%s}", label),
    sprintf("\\begin{tabular}{%s}", align),
    "\\toprule",
    paste(paste(gsub("_", "\\\\_", names(df)), collapse = " & "), "\\\\"),
    "\\midrule",
    paste0(body, " \\\\"),
    "\\bottomrule", "\\end{tabular}", "\\end{table}"
  )
  writeLines(lines, path)
  invisible(path)
}

# Leaderboards of the models trained in 2b and 2c.
# Output: revision/analysis/benchmark_leaderboards.csv

suppressPackageStartupMessages({ library(dplyr); library(purrr); library(readr) })

extract_perf <- function(path, label) {
  cat("Cargando", path, "...\n")
  e <- new.env()
  load(path, envir = e)
  outs <- ls(e, pattern = "^out_")
  cat("  objetos:", paste(outs, collapse = ", "), "\n")
  map_dfr(outs, function(o) {
    obj <- e[[o]]
    if (!is.null(obj$performance_ci)) {
      obj$performance_ci |> mutate(benchmark = label)
    } else if (!is.null(obj$leaderboard)) {
      obj$leaderboard |> mutate(ci_low = NA, ci_high = NA, benchmark = label)
    } else NULL
  })
}

perf <- bind_rows(
  extract_perf("data/2_results_leaderboard_benchmark.RData",          "exogenous_only"),
  extract_perf("data/2_results_leaderboard_benchmark-recursos.RData", "exogenous_plus_resources")
)
print(perf |> filter(metric == "rmse") |> arrange(benchmark, estimate), n = 40)

dir.create("revision/analysis", showWarnings = FALSE, recursive = TRUE)
write_csv(perf, "revision/analysis/benchmark_leaderboards.csv")

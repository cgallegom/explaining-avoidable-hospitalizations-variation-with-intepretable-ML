# utils_folds.R — Réplica exacta del esquema temporal de scripts/2_models.R.
# Los análisis de revision/ que necesitan folds parten de estas funciones, de modo que
# los resultados son comparables con el leaderboard publicado (semilla global: 2025).

suppressPackageStartupMessages({
  library(dplyr)
  library(rsample)
})

# y_lag1 por entidad, calculado ANTES del split temporal
add_lag <- function(data) {
  data |>
    arrange(eap_anonym_cod, year) |>
    group_by(eap_anonym_cod) |>
    mutate(y_lag1 = dplyr::lag(acsc_100mil_hab, 1)) |>
    ungroup()
}

# Partición temporal 90/10 por años completos
temporal_split <- function(data) {
  years   <- sort(unique(data$year))
  cut_idx <- floor(length(years) * 0.90)
  list(
    train_years = years[seq_len(cut_idx)],
    test_years  = years[(cut_idx + 1):length(years)],
    train_df    = filter(data, year %in% years[seq_len(cut_idx)]),
    test_df     = filter(data, year %in% years[(cut_idx + 1):length(years)])
  )
}

# CV expanding-origin: K = min(5, n_años_train - 1); validación en los últimos K años
# posteriores al mínimo; ventana de análisis = todo hasta y-1
make_cv_folds <- function(train_df) {
  train_years_avail <- sort(unique(train_df$year))
  K <- min(5, length(train_years_avail) - 1)
  val_years <- tail(train_years_avail[train_years_avail > min(train_years_avail)], K)
  stopifnot(length(val_years) > 0)

  cv_splits <- purrr::map(val_years, function(y) {
    analysis_idx   <- which(train_df$year <= (y - 1))
    assessment_idx <- which(train_df$year == y)
    stopifnot(length(analysis_idx) > 0, length(assessment_idx) > 0)
    rsample::make_splits(
      list(analysis = analysis_idx, assessment = assessment_idx),
      data = train_df
    )
  })

  rsample::manual_rset(splits = cv_splits, ids = paste0("year_", val_years))
}

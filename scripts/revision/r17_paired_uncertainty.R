# Paired bootstrap of the error differences between models, mean signed error, and
# sensitivity of the baselines to the imputed lag and to the socioeconomic index.
# Uses the stored predictions (run_jobD.R and r04).
# Output: revision/analysis/r17_*.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(purrr)
  library(fixest)
})
source("scripts/revision/utils_folds.R")
B <- 10000
rmse_ <- function(e) sqrt(mean(e^2, na.rm = TRUE))

ml <- read_csv("revision/analysis/test_predictions_all_models.csv", show_col_types = FALSE) |>
  select(model, eap, truth, pred)
bl <- imap_dfr(readRDS("revision/analysis/baseline_preds.rds"), \(d, n) mutate(d, model = n)) |>
  select(model, eap, truth, pred)
w <- bind_rows(ml, bl) |> pivot_wider(names_from = model, values_from = pred)
models <- setdiff(names(w), c("eap", "truth"))

# Level error
level <- map_dfr(models, \(m) {
  e <- w[[m]] - w$truth
  tibble(
    model = m, n = sum(!is.na(e)), mean_signed_error = mean(e, na.rm = TRUE), rmse = rmse_(e),
    rmse_net_of_mean_error = rmse_(e - mean(e, na.rm = TRUE)),
    pearson = cor(w[[m]], w$truth, use = "complete.obs"),
    spearman = cor(w[[m]], w$truth, use = "complete.obs", method = "spearman")
  )
}) |> arrange(rmse)
write_csv(level, "revision/analysis/r17_level_error.csv")
print(as.data.frame(level), digits = 4)

# Paired differences
set.seed(2025)
pair <- function(a, b) {
  d <- w |> filter(!is.na(.data[[a]]), !is.na(.data[[b]]))
  n <- nrow(d)
  ea <- d[[a]] - d$truth
  eb <- d[[b]] - d$truth
  bs <- replicate(B, {
    i <- sample.int(n, n, TRUE)
    c(
      rmse_(ea[i]) - rmse_(eb[i]),
      100 * (rmse_(ea[i]) / rmse_(eb[i]) - 1),
      mean(abs(ea[i])) - mean(abs(eb[i]))
    )
  })
  q <- apply(bs, 1, quantile, c(.025, .975))
  tibble(
    comparison = paste(a, "-", b), n = n,
    d_rmse = rmse_(ea) - rmse_(eb), d_rmse_lo = q[1, 1], d_rmse_hi = q[2, 1],
    pct = 100 * (rmse_(ea) / rmse_(eb) - 1), pct_lo = q[1, 2], pct_hi = q[2, 2],
    d_mae = mean(abs(ea)) - mean(abs(eb)), d_mae_lo = q[1, 3], d_mae_hi = q[2, 3]
  )
}
paired <- bind_rows(
  pair("Lasso", "FE_panel_AR"), pair("XGBoost_default", "FE_panel_AR"),
  pair("RandomForest", "FE_panel_AR"), pair("Lasso", "Naive_lag1"),
  pair("XGBoost_default", "Naive_lag1"), pair("FE_panel_AR", "Naive_lag1"),
  pair("Lasso", "XGBoost_default")
)
write_csv(paired, "revision/analysis/r17_paired_differences.csv")
print(as.data.frame(paired), digits = 3)

# Baselines with imputed or observed lag
d <- add_lag(readRDS("data/0_1_filteredVars.RDS"))
sp <- temporal_split(d)
tr <- sp$train_df
te <- sp$test_df
med <- \(v) median(tr[[v]], na.rm = TRUE)
imp <- function(x) {
  for (v in c("y_lag1", "assigned_pop", "caract_eap_indaquas")) x[[v]][is.na(x[[v]])] <- med(v)
  x
}
sets <- list(imputed_as_published = imp(tr), observed_lag_only = imp(filter(tr, !is.na(y_lag1))))
tei <- imp(te)
ev <- function(p) {
  e <- p - tei$acsc_100mil_hab
  tibble(rmse = rmse_(e), mean_signed_error = mean(e), rmse_net = rmse_(e - mean(e)))
}
pfe <- function(m) {
  fe <- fixef(m)[[1]]
  v <- fe[as.character(tei$eap_anonym_cod)]
  v[is.na(v)] <- mean(fe)
  coef(m)[["y_lag1"]] * tei$y_lag1 + unname(v)
}
sens <- imap_dfr(sets, \(D, nm) bind_rows(
  AR = ev(predict(lm(acsc_100mil_hab ~ y_lag1, D), tei)),
  AR_core = ev(predict(lm(acsc_100mil_hab ~ y_lag1 + assigned_pop + caract_eap_eaptipus2, D), tei)),
  AR_core_index = ev(predict(
    lm(acsc_100mil_hab ~ y_lag1 + assigned_pop + caract_eap_eaptipus2 + caract_eap_indaquas, D),
    tei
  )),
  FE_AR = ev(pfe(feols(acsc_100mil_hab ~ y_lag1 | eap_anonym_cod, D, notes = FALSE))),
  .id = "baseline"
) |> mutate(training_rows = nm, n_train = nrow(D)))
write_csv(sens, "revision/analysis/r17_baseline_sensitivity.csv")
print(as.data.frame(sens), digits = 4)
cat(
  "Filas de train sin rezago:",
  sum(is.na(tr$y_lag1)),
  "de",
  nrow(tr),
  "| test:",
  sum(is.na(te$y_lag1)),
  "\n"
)
print(d |>
  group_by(year) |>
  summarise(n = n(), sin_rezago = sum(is.na(y_lag1)), tasa_media = mean(acsc_100mil_hab)))
print(as.data.frame(filter(w, is.na(Naive_lag1))), digits = 5)

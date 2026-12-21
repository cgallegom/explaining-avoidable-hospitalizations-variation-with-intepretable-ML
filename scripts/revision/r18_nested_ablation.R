# Nested models that keep the lagged outcome and add need and supply-side covariates.
#   S1 lag; S2 lag + need; S3 lag + need + resources; S4 all 251 covariates;
#   S5 lag + supply-side covariates, without need
# The Lasso penalty is chosen again for each set. XGBoost keeps the published
# hyperparameters, tuned for S4, and averages five seeds.
# Output: revision/analysis/r18_*.csv

if (nzchar(Sys.getenv("XGB_COMPAT_LIB"))) .libPaths(c(Sys.getenv("XGB_COMPAT_LIB"), .libPaths()))
suppressPackageStartupMessages({
  library(xgboost)
  library(dplyr)
  library(readr)
  library(purrr)
  library(tidyr)
  library(recipes)
  library(glmnet)
})
source("scripts/revision/utils_folds.R")
source("scripts/revision/domain_map.R")
rmse_ <- function(e) sqrt(mean(e^2))

d <- add_lag(readRDS("data/0_1_filteredVars.RDS"))
sp <- temporal_split(d)
sel <- readRDS("data/1_artefactos_feat_selection_623Vars07-11-2025.rds")$sel_all
dm <- map_domains(sel)
stopifnot(!anyNA(dm$domain))
of <- \(...) dm$variable[dm$domain %in% c(...)]
N <- of("Clinical complexity and morbidity", "Population and socioeconomic characteristics")
K <- of("Provider resources")
PU <- of("Quality indicators", "Service utilization", "Ownership")
specs <- list(
  S1_lag = character(), S2_lag_need = N, S3_lag_need_resources = c(N, K),
  S4_full = c(N, K, PU), S5_lag_supply = c(K, PU)
)
print(sapply(specs, length))

base_rec <- function(df) {
  recipe(acsc_100mil_hab ~ ., data = df) |>
    update_role(eap_anonym_cod, year, new_role = "id") |>
    step_impute_median(all_numeric_predictors())
}
rec_lin <- function(df) {
  base_rec(df) |>
    step_unknown(all_nominal_predictors()) |>
    step_novel(all_nominal_predictors()) |>
    step_dummy(all_nominal_predictors(), one_hot = TRUE) |>
    step_zv(all_predictors()) |>
    step_normalize(all_numeric_predictors())
}
rec_xgb <- function(df) {
  base_rec(df) |>
    step_unknown(all_nominal_predictors()) |>
    step_novel(all_nominal_predictors()) |>
    step_other(all_nominal_predictors(), threshold = 0.01) |>
    step_dummy(all_nominal_predictors(), one_hot = TRUE) |>
    step_zv(all_predictors())
}
mat <- function(rec_fun, an, as_) {
  suppressWarnings({
    p <- prep(rec_fun(an), training = an)
    f <- \(x) as.matrix(bake(p, new_data = x, all_predictors()))
    list(tr = f(an), te = f(as_))
  })
}
cols <- function(v) c("acsc_100mil_hab", "eap_anonym_cod", "year", v, "y_lag1")

# Lasso
grids <- list(
  published = 10^seq(-6, 1, length.out = 20),
  extended = 10^seq(-1, 2.4, length.out = 35)
)
fit_predict <- function(X, y, Xn, s) {
  if (ncol(X) == 0) {
    return(matrix(mean(y), nrow(Xn), length(s)))
  }
  if (ncol(X) == 1) { # glmnet needs two columns; with one, the solution is closed form
    g1 <- mean(X[, 1] * (y - mean(y)))
    return(sapply(s, \(l) mean(y) + sign(g1) * max(abs(g1) - l, 0) / mean(X[, 1]^2) * Xn[, 1]))
  }
  predict(glmnet(X, y, alpha = 1, standardize = FALSE), Xn, s = s)
}
folds <- make_cv_folds(sp$train_df)
yte <- sp$test_df$acsc_100mil_hab
lasso <- list()
preds <- list()
for (s in names(specs)) {
  tr <- sp$train_df[cols(specs[[s]])]
  te <- sp$test_df[cols(specs[[s]])]
  fm <- map(folds$splits, \(f) {
    a <- rsample::analysis(f)[cols(specs[[s]])]
    b <- rsample::assessment(f)[cols(specs[[s]])]
    c(mat(rec_lin, a, b), list(ya = a$acsc_100mil_hab, yb = b$acsc_100mil_hab))
  })
  full <- mat(rec_lin, tr, te)
  for (g in names(grids)) {
    cv <- sapply(fm, \(m) apply(fit_predict(m$tr, m$ya, m$te, grids[[g]]), 2, \(p) rmse_(p - m$yb)))
    lam <- grids[[g]][which.min(rowMeans(cv))]
    p <- as.numeric(fit_predict(full$tr, tr$acsc_100mil_hab, full$te, lam))
    lasso[[paste(s, g)]] <- tibble(
      model = "Lasso", grid = g, spec = s, n_cov = length(specs[[s]]), n_columns = ncol(full$tr), lambda = lam,
      at_edge = lam %in% range(grids[[g]]), cv_rmse = min(rowMeans(cv)), rmse = rmse_(p - yte), mae = mean(abs(p - yte)),
      mean_signed_error = mean(p - yte), rmse_net = rmse_(p - yte - mean(p - yte)), spearman = cor(p, yte, method = "spearman")
    )
    preds[[paste("Lasso", g, s)]] <- p
  }
}
lasso <- bind_rows(lasso)
print(as.data.frame(lasso), digits = 4)

# XGBoost (mtry is colsample_bynode in parsnip)
h <- readxl::read_excel("results/model_diagnostics_reduced_dataset.xlsx", "optimal_configs") |>
  filter(model == "XGBoost_default")
xgb_s <- list()
for (s in names(specs)) {
  tr <- sp$train_df[cols(specs[[s]])]
  te <- sp$test_df[cols(specs[[s]])]
  m <- mat(rec_xgb, tr, te)
  pr <- list(
    eta = h$learn_rate, max_depth = h$tree_depth, gamma = h$loss_reduction, min_child_weight = h$min_n,
    subsample = h$sample_size, colsample_bytree = 1, colsample_bynode = h$mtry / 303, objective = "reg:squarederror"
  )
  P <- sapply(2025:2029, \(sd) {
    set.seed(sd)
    predict(
      xgb.train(pr, xgb.DMatrix(m$tr, label = tr$acsc_100mil_hab), nrounds = h$trees, verbose = 0),
      m$te
    )
  })
  p <- rowMeans(P)
  preds[[paste("XGBoost published", s)]] <- p
  r <- apply(P, 2, \(q) rmse_(q - yte))
  xgb_s[[s]] <- tibble(
    model = "XGBoost", grid = "published", spec = s, n_cov = length(specs[[s]]), n_columns = ncol(m$tr),
    rmse = mean(r), rmse_sd_seeds = sd(r), rmse_seed_avg = rmse_(p - yte), mae = mean(apply(P, 2, \(q) mean(abs(q - yte)))),
    mean_signed_error = mean(p - yte), rmse_net = rmse_(p - yte - mean(p - yte)), spearman = cor(p, yte, method = "spearman")
  )
  cat(s, round(mean(r), 1), "\n")
}
xgb_s <- bind_rows(xgb_s)
print(as.data.frame(xgb_s), digits = 4)
res <- bind_rows(lasso, xgb_s)
write_csv(res, "revision/analysis/r18_ablation_performance.csv")
write_csv(
  bind_cols(tibble(eap = sp$test_df$eap_anonym_cod, truth = yte), as_tibble(preds)),
  "revision/analysis/r18_ablation_predictions.csv"
)

# Paired differences
fe <- readRDS("revision/analysis/baseline_preds.rds")$FE_panel_AR
fe <- fe$pred[match(sp$test_df$eap_anonym_cod, fe$eap)]
set.seed(2025)
idx <- replicate(5000, sample.int(length(yte), replace = TRUE))
pd <- function(a, b, lab) {
  ea <- a - yte
  eb <- b - yte
  bs <- apply(idx, 2, \(i) rmse_(ea[i]) - rmse_(eb[i]))
  tibble(
    contrast = lab,
    d_rmse = rmse_(ea) - rmse_(eb),
    lo = quantile(bs, .025),
    hi = quantile(bs, .975)
  )
}
ctr <- map_dfr(c("Lasso published", "Lasso extended", "XGBoost published"), \(m) {
  g <- \(s) preds[[paste(m, s)]]
  bind_rows(
    pd(g("S2_lag_need"), g("S1_lag"), "+ need | lag"), pd(
      g("S3_lag_need_resources"),
      g("S2_lag_need"),
      "+ resources | lag, need"
    ),
    pd(
      g("S4_full"),
      g("S3_lag_need_resources"),
      "+ process, utilization, ownership | lag, need, resources"
    ),
    pd(
      g("S4_full"),
      g("S2_lag_need"),
      "+ all supply-side | lag, need"
    ), pd(g("S5_lag_supply"), g("S1_lag"), "+ all supply-side | lag"),
    pd(g("S4_full"), g("S5_lag_supply"), "+ need | lag, supply-side"),
    pd(g("S4_full"), fe, "full vs FE panel"), pd(g("S1_lag"), fe, "lag only vs FE panel"),
    pd(g("S2_lag_need"), fe, "lag+need vs FE panel"), pd(
      g("S5_lag_supply"),
      fe,
      "lag+supply vs FE panel"
    )
  ) |> mutate(model = m, .before = 1)
})
write_csv(ctr, "revision/analysis/r18_ablation_contrasts.csv")
print(as.data.frame(ctr), digits = 3)

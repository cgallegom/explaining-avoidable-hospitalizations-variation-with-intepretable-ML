# The specifications of r18 evaluated on the 2020, 2021 and 2022 validation years.
# Added once the 2023 results were known. The 251 covariates were selected with the 2021
# and 2022 folds. The 2019 fold is left out because 2018 has no lag.
# Output: revision/analysis/r18b_ablation_by_year.csv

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

h <- readxl::read_excel("results/model_diagnostics_reduced_dataset.xlsx", "optimal_configs") |>
  filter(model == "XGBoost_default")
lam <- read_csv("revision/analysis/r18_ablation_performance.csv", show_col_types = FALSE) |>
  filter(model == "Lasso", grid == "extended") |>
  select(spec, lambda) |>
  tibble::deframe()
folds <- make_cv_folds(sp$train_df)
out <- list()
for (k in 2:4) {
  for (s in names(specs)) {
    a <- rsample::analysis(folds$splits[[k]])[cols(specs[[s]])]
    b <- rsample::assessment(folds$splits[[k]])[cols(specs[[s]])]
    ya <- a$acsc_100mil_hab
    yb <- b$acsc_100mil_hab
    yr <- unique(b$year)
    m <- mat(rec_lin, a, b)
    pl <- if (ncol(m$tr) == 1) {
      g1 <- mean(m$tr[, 1] * (ya - mean(ya)))
      mean(ya) + sign(g1) * max(abs(g1) - lam[[s]], 0) / mean(m$tr[, 1]^2) * m$te[, 1]
    } else {
      as.numeric(predict(glmnet(m$tr, ya, alpha = 1, standardize = FALSE), m$te, s = lam[[s]]))
    }
    m <- mat(rec_xgb, a, b)
    pr <- list(
      eta = h$learn_rate,
      max_depth = h$tree_depth,
      gamma = h$loss_reduction,
      min_child_weight = h$min_n,
      subsample = h$sample_size,
      colsample_bynode = h$mtry / 303,
      objective = "reg:squarederror"
    )
    px <- rowMeans(sapply(2025:2027, \(sd) {
      set.seed(sd)
      predict(xgb.train(pr, xgb.DMatrix(m$tr, label = ya), nrounds = h$trees, verbose = 0), m$te)
    }))
    for (z in list(list("Lasso", pl), list("XGBoost", px))) {
      e <- z[[2]] - yb
      out[[length(out) + 1]] <- tibble(model = z[[1]], val_year = yr, spec = s, rmse = rmse_(e), mean_signed_error = mean(e), rmse_net = rmse_(e - mean(e)))
    }
  }
}
out <- bind_rows(out)
nv <- map_dfr(2:4, \(k) {
  b <- rsample::assessment(folds$splits[[k]])
  e <- (b$y_lag1 - b$acsc_100mil_hab)
  e <- e[!is.na(e)]
  tibble(
    model = "Persistence",
    val_year = unique(b$year),
    spec = "naive",
    rmse = rmse_(e),
    mean_signed_error = mean(e),
    rmse_net = rmse_(e - mean(e))
  )
})
out <- bind_rows(out, nv)
write_csv(out, "revision/analysis/r18b_ablation_by_year.csv")
for (v in c("rmse", "mean_signed_error", "rmse_net")) {
  cat("\n", v, "\n")
  print(
    as.data.frame(pivot_wider(
      select(out, model, spec, val_year, all_of(v)),
      names_from = val_year,
      values_from = all_of(v)
    )),
    digits = 4
  )
}

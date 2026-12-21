# Ridge and Lasso tuned on the published penalty grid and on a wider one, with test
# covariates as recorded and limited to their training range.
# Output: revision/analysis/r19_*.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(purrr)
  library(recipes)
  library(glmnet)
})
source("scripts/revision/utils_folds.R")
rmse_ <- function(e) sqrt(mean(e^2))
d <- add_lag(readRDS("data/0_1_filteredVars.RDS"))
sp <- temporal_split(d)
sel <- readRDS("data/1_artefactos_feat_selection_623Vars07-11-2025.rds")$sel_all
id <- c("acsc_100mil_hab", "eap_anonym_cod", "year")
sets <- list(full = setdiff(names(d), id), reduced = c(sel, "y_lag1"))
rec <- function(df) {
  recipe(acsc_100mil_hab ~ ., data = df) |>
    update_role(eap_anonym_cod, year, new_role = "id") |>
    step_impute_median(all_numeric_predictors()) |>
    step_unknown(all_nominal_predictors()) |>
    step_novel(all_nominal_predictors()) |>
    step_dummy(all_nominal_predictors(), one_hot = TRUE) |>
    step_zv(all_predictors()) |>
    step_normalize(all_numeric_predictors())
}
mat <- function(an, as_) {
  suppressWarnings({
    p <- prep(rec(an), training = an)
    f <- \(x) as.matrix(bake(p, new_data = x, all_predictors()))
    tr <- f(an)
    te <- f(as_)
    lo <- apply(tr, 2, min)
    hi <- apply(tr, 2, max)
    list(
      tr = tr,
      te = te,
      te_clip = t(pmin(pmax(t(te), lo), hi)),
      ya = an$acsc_100mil_hab,
      yb = as_$acsc_100mil_hab
    )
  })
}
pub <- 10^seq(-6, 1, length.out = 20)
ext <- list(Ridge = 10^seq(1, 5.5, length.out = 46), Lasso = 10^seq(-1, 2.4, length.out = 35))
folds <- make_cv_folds(sp$train_df)
out <- list()
curves <- list()
worst <- list()
for (st in names(sets)) {
  v <- c(id, sets[[st]])
  fm <- map(folds$splits, \(f) mat(rsample::analysis(f)[v], rsample::assessment(f)[v]))
  F <- mat(sp$train_df[v], sp$test_df[v])
  cat(
    st,
    "| p por fold:",
    sapply(fm, \(m) ncol(m$tr)),
    "| n por fold:",
    sapply(fm, \(m) nrow(m$tr)),
    "| final p =",
    ncol(F$tr),
    "n =",
    nrow(F$tr),
    "\n"
  )
  for (md in c("Ridge", "Lasso")) {
    for (gr in c("published", "extended")) {
      g <- if (gr == "published") pub else ext[[md]]
      a <- as.integer(md == "Lasso")
      # Published grid: default glmnet path, as in parsnip
      fit <- \(X, y) if (gr == "published") {
        glmnet(X, y, alpha = a, standardize = FALSE)
      } else {
        glmnet(
          X,
          y,
          alpha = a,
          standardize = FALSE,
          lambda = rev(g)
        )
      }
      fits <- map(fm, \(m) fit(m$tr, m$ya))
      for (cl in c("as_is", "clipped")) {
        cv <- sapply(seq_along(fm), \(k) apply(predict(fits[[k]], if (cl == "as_is") fm[[k]]$te else fm[[k]]$te_clip, s = g), 2, \(p) rmse_(p - fm[[k]]$yb)))
        lam <- g[which.min(rowMeans(cv))]
        ff <- fit(F$tr, F$ya)
        e <- as.numeric(predict(ff, if (cl == "as_is") F$te else F$te_clip, s = lam)) - F$yb
        key <- paste(st, md, gr, cl)
        out[[key]] <- tibble(
          set = st, model = md, grid = gr, test_values = cl, grid_min = min(g), grid_max = max(g), path_min = min(ff$lambda), path_max = max(ff$lambda),
          lambda_selected = lam, lambda_effective = max(lam, min(ff$lambda)), at_grid_edge = lam %in% range(g), cv_range = diff(range(rowMeans(cv))), cv_rmse = min(rowMeans(cv)),
          test_rmse = rmse_(e), test_rmse_excl_worst = rmse_(e[-which.max(abs(e))]), worst_team = sp$test_df$eap_anonym_cod[which.max(abs(e))], worst_error = e[which.max(abs(e))]
        )
        curves[[key]] <- tibble(key = key, lambda = g, cv_rmse = rowMeans(cv))
      }
    }
  }
  zmax <- apply(abs(F$te), 2, max)
  o <- order(-zmax)[1:10]
  worst[[st]] <- tibble(
    set = st,
    variable = colnames(F$te)[o],
    max_abs_z_test = zmax[o],
    max_abs_z_train = apply(abs(F$tr), 2, max)[o],
    team = sp$test_df$eap_anonym_cod[apply(abs(F$te[, o]), 2, which.max)]
  )
}
out <- bind_rows(out)
write_csv(out, "revision/analysis/r19_linear_tuning.csv")
write_csv(bind_rows(curves), "revision/analysis/r19_cv_curves.csv")
write_csv(bind_rows(worst), "revision/analysis/r19_out_of_range_test_values.csv")
print(as.data.frame(out |> select(-grid_min, -grid_max)), digits = 4)
print(as.data.frame(bind_rows(worst)), digits = 4)
print(as.data.frame(d |> group_by(year) |> summarise(
  min = min(eqpf_if832, na.rm = TRUE),
  max = max(eqpf_if832, na.rm = TRUE)
)))

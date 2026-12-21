# Exact SHAP interaction values for the covariates of Figure 3, and grouped permutation
# importance by domain, for the published XGBoost model.
# predinteraction is too slow with 303 columns, so interactions are computed tree by tree on
# the columns each tree uses and then added up. 'validate' checks the sum against the full
# model for four teams.
# Usage:  Rscript r20_shap_interactions.R [count|interactions|validate|permutation]
# Output: revision/analysis/r20_*.csv

if (nzchar(Sys.getenv("XGB_COMPAT_LIB"))) .libPaths(c(Sys.getenv("XGB_COMPAT_LIB"), .libPaths()))
suppressPackageStartupMessages({
  library(xgboost)
  library(dplyr)
  library(readr)
  library(purrr)
  library(tidyr)
  library(workflows)
  library(recipes)
})
source("scripts/revision/utils_folds.R")
source("scripts/revision/domain_map.R")
part <- commandArgs(TRUE)[1]
if (is.na(part)) part <- "count"
rmse_ <- function(e) sqrt(mean(e^2))
GP <- "tipprof1_acc5d"
FIG3 <- c(
  "assigned_pop",
  "poblacio_assignada_i_atesa",
  "tipprof4_acc5d",
  "agendes_agend02",
  "agendes_agend09",
  "caract_eap_indaquas"
)
stopifnot(as.character(packageVersion("xgboost")) == "1.7.11.1")

# Published model and test matrix
e <- new.env()
load("results/2_results_leaderboard_reduced_dataset_09-11-2025.RData", envir = e)
wf <- e$out_xgb_default$final_fit
rm(e)
invisible(gc())
rx <- extract_recipe(wf)
bst <- extract_fit_engine(wf)
pc <- colnames(extract_mold(wf)$predictors)
d <- add_lag(readRDS("data/0_1_filteredVars.RDS"))
te <- temporal_split(d)$test_df
Xr <- bake(rx, new_data = te, composition = "data.frame")
X <- data.matrix(Xr[, pc, drop = FALSE])
storage.mode(X) <- "double"
y <- te$acsc_100mil_hab
p0 <- predict(bst, xgb.DMatrix(X))
pub <- read_csv("revision/analysis/test_predictions_all_models.csv", show_col_types = FALSE) |>
  filter(model == "XGBoost_default")
stopifnot(max(abs(p0 - pub$pred[match(te$eap_anonym_cod, pub$eap)])) < 1e-3)
cat("Predicciones publicadas reproducidas. X:", dim(X), "| RMSE", round(rmse_(p0 - y), 2), "\n")

if (part %in% c("count", "interactions", "validate")) {
  tg <- c(GP, FIG3)
  stopifnot(!anyNA(match(tg, pc)))
  # Edit the JSON as text to keep the numeric precision
  js <- rawToChar(xgb.save.raw(bst, raw_format = "json"))
  a <- regexpr('"trees":[', js, fixed = TRUE)
  z <- regexpr('"name":"gbtree"', js, fixed = TRUE)
  head_ <- substr(js, 1, a + 8)
  mid <- substr(js, a + 9, z - 1)
  tail_ <- substr(js, z, nchar(js))
  cut <- regexpr('],"tree_info":', mid, fixed = TRUE)
  if (cut < 0) {
    cut <- nchar(mid) - regexpr(
      "]",
      paste(rev(strsplit(mid, "")[[1]]),
        collapse = ""
      ),
      fixed = TRUE
    ) +
      1
  }
  after <- substr(mid, cut, nchar(mid))
  body <- substr(mid, 1, cut - 1)
  tj <- strsplit(body, '},{"base_weights"', fixed = TRUE)[[1]]
  nT <- length(tj)
  tj <- paste0(c("", rep('{"base_weights"', nT - 1)), tj, c(rep("}", nT - 1), ""))
  stopifnot(nT == 679)
  arr <- function(s, k) {
    as.integer(strsplit(
      sub(paste0('.*"', k, '":\\[([^]]*)\\].*'), "\\1", s),
      ","
    )[[1]])
  }
  si <- map(tj, arr, "split_indices")
  lc <- map(tj, arr, "left_children")
  used <- map2(si, lc, \(s, l) sort(unique(s[l != -1])))
  has <- sapply(tg, \(v) map_lgl(used, \(u) (match(v, pc) - 1L) %in% u))
  cat("Árboles con cada covariable:\n")
  print(colSums(has))
  cat("Árboles con cada covariable Y GP:\n")
  print(colSums(has[, FIG3] & has[, GP]))
  cat(
    "Árboles con alguna:",
    sum(rowSums(has) > 0),
    "de",
    nT,
    "| variables por árbol (mediana, máx):",
    median(lengths(used)),
    max(lengths(used)),
    "\n"
  )

  # Booster with a single tree and its own columns
  one <- function(t) {
    u <- used[[t]]
    new_si <- match(si[[t]], u) - 1L
    new_si[is.na(new_si)] <- 0L
    s <- sub('"split_indices":\\[[^]]*\\]', paste0(
      '"split_indices":[',
      paste(new_si, collapse = ","),
      "]"
    ), tj[[t]])
    s <- sub('"id":[0-9]+', '"id":0', s)
    s <- sub('"num_feature":"[0-9]+"', sprintf('"num_feature":"%d"', length(u)), s)
    all <- paste0(head_, s, after, tail_)
    all <- sub('"tree_info":\\[[^]]*\\]', '"tree_info":[0]', all)
    all <- sub('"num_trees":"[0-9]+"', '"num_trees":"1"', all)
    all <- sub('"feature_names":\\[[^]]*\\]', '"feature_names":[]', all)
    all <- sub('"feature_types":\\[[^]]*\\]', '"feature_types":[]', all)
    all <- sub(
      '("learner_model_param":\\{[^}]*"num_feature":")[0-9]+"',
      sprintf('\\1%d"', length(u)),
      all
    )
    b <- xgb.load.raw(charToRaw(all), as_booster = TRUE)
    xgb.parameters(b) <- list(nthread = 6)
    b
  }
  tree_int <- function(t, rows) {
    u <- used[[t]]
    dm <- xgb.DMatrix(unname(X[rows, u + 1, drop = FALSE]))
    A <- predict(one(t), dm, predinteraction = TRUE)
    A <- array(A, c(length(rows), length(u) + 1, length(u) + 1))
    list(tgt = intersect(match(tg, pc), u + 1), u = u + 1, A = A)
  }
  accumulate_int <- function(ts, rows, verbose = TRUE) {
    L <- array(0, c(length(rows), length(tg), length(pc)), list(NULL, tg, pc))
    t0 <- Sys.time()
    for (k in seq_along(ts)) {
      r <- tree_int(ts[k], rows)
      for (v in r$tgt) L[, pc[v], r$u] <- L[, pc[v], r$u] + r$A[, match(v, r$u), seq_along(r$u)]
      if (verbose && k %% 50 == 0) cat(format(Sys.time(), "%H:%M:%S"), k, "/", length(ts), "\n")
    }
    cat("Tiempo:", format(Sys.time() - t0), "\n")
    L
  }
  anyt <- which(rowSums(has) > 0)
  full_phi <- predict(bst, xgb.DMatrix(X), predcontrib = TRUE)[, tg]
}

if (part == "count") {
  L <- accumulate_int(anyt[1:10], seq_len(nrow(X)))
  cat("Estimación total:", length(anyt) / 10, "x lo anterior\n")
}

if (part == "validate") {
  rows <- c(1, 100, 200, 300)
  L <- accumulate_int(anyt, rows, FALSE)
  F <- predict(bst, xgb.DMatrix(X[rows, ]), predinteraction = TRUE)
  cat(
    "Máx |por árbol - modelo completo|:",
    max(abs(L - F[, match(tg, pc), seq_along(pc)])),
    "| escala: máx |phi_ij| =",
    max(abs(L)),
    "\n"
  )
}

if (part == "interactions") {
  L <- accumulate_int(anyt, seq_len(nrow(X)))
  saveRDS(L, "revision/analysis/r20_interaction_array.rds")
  gap <- sapply(tg, \(v) max(abs(rowSums(L[, v, ]) - full_phi[, v])))
  cat("Máx |sum_j phi_ij - phi_i| (por 100.000):\n")
  print(signif(gap, 3))
  cat(
    "Asimetría máx |phi_ij - phi_ji|:",
    max(sapply(FIG3, \(v) max(abs(L[, v, GP] - L[, GP, v])))),
    "\n"
  )
  stopifnot(max(gap) < 0.05)
  vals <- X[, tg]
  tab <- map_dfr(tg, \(v) {
    off <- L[, v, setdiff(pc, v)]
    m <- colMeans(abs(off)) * 2
    o <- order(-m)[1]
    tibble(
      covariate = v, mean_abs_shap = mean(abs(full_phi[, v])), mean_abs_main = mean(abs(L[, v, v])),
      mean_abs_total_interaction = mean(abs(rowSums(off))), rho_value_shap = cor(
        vals[, v],
        full_phi[, v],
        method = "spearman"
      ), rho_value_main = cor(vals[, v], L[, v, v], method = "spearman"),
      mean_abs_interaction_GP = if (v == GP) NA else 2 * mean(abs(L[, v, GP])), max_abs_interaction_GP = if (v == GP) NA else 2 * max(abs(L[, v, GP])),
      rank_GP_among_partners = if (v == GP) NA else rank(-m)[[GP]], top_partner = names(m)[o], top_partner_mean_abs = m[[o]]
    )
  })
  write_csv(tab, "revision/analysis/r20_interactions_fig3.csv")
  print(as.data.frame(tab), digits = 3)
  # Mean interaction above and below the medians
  quad <- map_dfr(FIG3, \(v) {
    hv <- vals[, v] > median(vals[, v])
    hg <- vals[, GP] > median(vals[, GP])
    tibble(
      covariate = v,
      high_cov = hv,
      high_GP = hg,
      int = 2 * L[, v, GP],
      phi = full_phi[, v],
      phi_gp = full_phi[, GP]
    ) |>
      group_by(covariate, high_cov, high_GP) |>
      summarise(
        n = n(),
        mean_interaction = mean(int),
        mean_shap_cov = mean(phi),
        mean_shap_GP = mean(phi_gp),
        .groups = "drop"
      )
  })
  write_csv(quad, "revision/analysis/r20_interactions_quadrants.csv")
  print(as.data.frame(quad), digits = 3)
  write_csv(bind_cols(
    tibble(eap = te$eap_anonym_cod), setNames(as_tibble(vals), paste0("x_", tg)), setNames(as_tibble(full_phi), paste0("phi_", tg)),
    setNames(as_tibble(2 * L[, FIG3, GP]), paste0("int_GP_", FIG3))
  ), "revision/analysis/r20_interactions_by_team.csv")
}

if (part == "permutation") {
  orig <- setdiff(names(d), c("acsc_100mil_hab", "eap_anonym_cod", "year"))
  mo <- \(c) {
    h <- orig[startsWith(c, orig)]
    h[which.max(nchar(h))]
  }
  col <- tibble(col = pc, variable = map_chr(pc, mo)) |>
    left_join(map_domains(unique(map_chr(pc, mo))) |> select(variable, domain), by = "variable")
  stopifnot(!anyNA(col$domain))
  print(count(col, domain))
  g <- split(col$col, col$domain)
  sup <- c("Quality indicators", "Service utilization", "Provider resources", "Ownership")
  g[["Supply-side block"]] <- col$col[col$domain %in% sup]
  g[["Need-side block"]] <- col$col[!col$domain %in% c(sup, "Autoregressive term (y_lag1)")]
  g[["Quality without prescriptions per person"]] <- setdiff(g[["Quality indicators"]], "receptes_per_persona")
  g[["Prescriptions per person"]] <- "receptes_per_persona"
  set.seed(2025)
  R <- 200
  ix <- replicate(R, sample(nrow(X)))
  res <- imap_dfr(g, \(cc, nm) {
    r <- apply(ix, 2, \(i) {
      Z <- X
      Z[, cc] <- X[i, cc]
      rmse_(predict(bst, xgb.DMatrix(Z)) - y)
    }) - rmse_(p0 - y)
    tibble(
      group = nm,
      n_columns = length(cc),
      d_rmse = mean(r),
      sd = sd(r),
      p2.5 = quantile(r, .025),
      p97.5 = quantile(r, .975)
    )
  }) |> arrange(desc(d_rmse))
  write_csv(res, "revision/analysis/r20_grouped_permutation.csv")
  print(as.data.frame(res), digits = 3)
}

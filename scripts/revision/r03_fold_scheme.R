# r03_fold_scheme.R - explicit expanding-origin cross-validation scheme.
# Reconstructs the exact folds used in 2_models.R and tabulates the training
# window, validation year and observation count per fold.
# Outputs: revision/analysis/fold_scheme.csv, revision/tables/tab_fold_scheme.tex

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(purrr)
})
source("scripts/revision/utils_folds.R")
source("scripts/revision/utils_eval.R")

filt <- readRDS("data/0_1_filteredVars.RDS")
set.seed(2025)

d  <- add_lag(filt)
sp <- temporal_split(d)
cat("== r03: train years:", paste(sp$train_years, collapse = ","),
    "| test years:", paste(sp$test_years, collapse = ","), "==\n")

folds <- make_cv_folds(sp$train_df)

scheme <- map2_dfr(folds$splits, folds$id, function(s, id) {
  an <- rsample::analysis(s); as <- rsample::assessment(s)
  tibble(
    fold          = id,
    train_years   = paste(range(an$year), collapse = "--"),
    val_year      = unique(as$year),
    n_train       = nrow(an),
    n_val         = nrow(as),
    n_train_teams = n_distinct(an$eap_anonym_cod),
    n_val_teams   = n_distinct(as$eap_anonym_cod)
  )
})
scheme <- bind_rows(
  scheme,
  tibble(fold = "final_test",
         train_years = paste(range(sp$train_df$year), collapse = "--"),
         val_year = unique(sp$test_df$year),
         n_train = nrow(sp$train_df), n_val = nrow(sp$test_df),
         n_train_teams = n_distinct(sp$train_df$eap_anonym_cod),
         n_val_teams = n_distinct(sp$test_df$eap_anonym_cod))
)
print(scheme)

dir.create("revision/analysis", showWarnings = FALSE, recursive = TRUE)
dir.create("revision/tables",   showWarnings = FALSE, recursive = TRUE)
write_csv(scheme, "revision/analysis/fold_scheme.csv")

tab <- scheme |>
  transmute(Fold = fold, `Training years` = train_years, `Validation year` = val_year,
            `N train` = n_train, `N validation` = n_val)
write_booktabs(tab, "revision/tables/tab_fold_scheme.tex",
               caption = "Expanding-origin temporal cross-validation scheme: training window, validation year, and observations per fold. The final row shows the held-out test evaluation",
               label = "tab:fold_scheme", digits = 0)
cat("== r03 DONE ==\n")

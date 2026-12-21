# Final workbooks of Supplemental Materials 1, 3 and 4, and LaTeX tables of 4, 5 and 7.
# Run after r12 and r17 to r21.
# Output: supplementary/*.xlsx, revision/tables/sm*.tex

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(stringr)
})
source("scripts/revision/domain_map.R")
A <- "revision/analysis/"
TT <- "revision/tables/"
IN <- "revision/supplements/"
OUT <- "supplementary/"
dir.create(TT, FALSE, TRUE)
dir.create(OUT, FALSE, TRUE)
rd <- function(f) read_csv(paste0(A, f, ".csv"), show_col_types = FALSE)
n_ <- function(x, d = 1) {
  s <- formatC(abs(x), format = "f", digits = d, big.mark = "{,}")
  z <- as.numeric(formatC(abs(x), format = "f", digits = d)) == 0
  ifelse(is.na(x), "---", ifelse(x < 0 & !z, paste0("$-$", s), s))
}
ci <- function(e, l, h, d = 1) paste0(n_(e, d), " (", n_(l, d), " to ", n_(h, d), ")")
tex <- function(file, align, head, rows) {
  writeLines(
    c(
      paste0("\\begin{tabular}{", align, "}"),
      "\\toprule",
      head,
      "\\midrule",
      rows,
      "\\bottomrule",
      "\\end{tabular}"
    ),
    paste0(TT, file, ".tex")
  )
}
row <- function(...) paste0(paste(..., sep = " & "), " \\\\")

# SM5
nm <- c(
  Naive_lag1 = "Naïve lag-1",
  OLS_AR = "Linear autoregression",
  OLS_AR_core = "Linear AR + core covariates",
  FE_panel_AR = "Entity fixed-effects panel AR",
  XGBoost_default = "XGBoost",
  Lasso = "Lasso"
)
lv <- rd("r17_level_error") |> slice(match(names(nm), model))
tex(
  "sm5_level",
  "lrrr",
  row("Model", "Mean signed error", "RMSE", "RMSE net of mean error"),
  row(nm[lv$model], n_(lv$mean_signed_error), n_(lv$rmse), n_(lv$rmse_net_of_mean_error))
)
pd <- rd("r17_paired_differences") |>
  filter(!str_detect(comparison, "RandomForest")) |>
  separate(comparison, c("a", "b"), " - ")
tex(
  "sm5_paired",
  "lrr",
  row("Comparison", "RMSE difference", "MAE difference"),
  row(
    paste(nm[pd$a], "minus", str_replace(nm[pd$b], "^(Naïve|Entity)", tolower)),
    ci(pd$d_rmse, pd$d_rmse_lo, pd$d_rmse_hi),
    ci(pd$d_mae, pd$d_mae_lo, pd$d_mae_hi)
  )
)
bl <- rd("r17_baseline_sensitivity") |>
  select(baseline, training_rows, rmse) |>
  pivot_wider(names_from = training_rows, values_from = rmse)
bn <- c(
  AR = "Linear autoregression",
  AR_core = "Linear AR + core covariates",
  AR_core_index = "Linear AR + core covariates + socioeconomic index",
  FE_AR = "Entity fixed-effects panel AR"
)
tex(
  "sm5_lag",
  "lrr",
  row("Model", "Missing lag imputed", "Observed lag only"),
  row(bn[bl$baseline], n_(bl$imputed_as_published), n_(bl$observed_lag_only))
)
tu <- rd("r19_linear_tuning") |>
  transmute(set, model, k = paste(grid, test_values), test_rmse) |>
  pivot_wider(names_from = k, values_from = test_rmse) |>
  arrange(desc(model), set)
tex(
  "sm5_tuning", "llrrrr", c(
    "& & \\multicolumn{2}{c}{Published grid} & \\multicolumn{2}{c}{Wider grid} \\\\",
    "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}",
    row("Model", "Covariate set", "As recorded", "Limited", "As recorded", "Limited")
  ),
  row(
    tu$model,
    ifelse(tu$set == "full", "Full", "Selected (251)"),
    n_(tu$`published as_is`),
    n_(tu$`published clipped`),
    n_(tu$`extended as_is`),
    n_(tu$`extended clipped`)
  )
)

# SM7
sp <- c(
  S1_lag = "Lagged outcome only",
  S2_lag_need = "\\quad + need",
  S3_lag_need_resources = "\\quad + need, resources",
  S4_full = "\\quad + need, all supply-side blocks (full set)",
  S5_lag_supply = "\\quad + all supply-side blocks, without need"
)
pf <- rd("r18_ablation_performance") |> filter(grid == "published")
L <- pf |> filter(model == "Lasso")
X <- pf |> filter(model == "XGBoost")
stopifnot(identical(L$spec, X$spec), identical(L$spec, names(sp)))
tex(
  "sm7_nested", "lrrrrr", c(
    "& & \\multicolumn{2}{c}{Lasso} & \\multicolumn{2}{c}{XGBoost} \\\\",
    "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}",
    row("Specification", "Covariates", "RMSE", "Mean error", "RMSE", "Mean error")
  ),
  row(
    sp[L$spec],
    L$n_cov,
    n_(L$rmse),
    n_(L$mean_signed_error),
    n_(X$rmse_seed_avg),
    n_(X$mean_signed_error)
  )
)
cn <- c(
  "+ need | lag" = "Need, given the lag", "+ resources | lag, need" = "Resources, given lag and need", "+ process, utilization, ownership | lag, need, resources" = "Quality, utilization, ownership, given the rest",
  "+ all supply-side | lag, need" = "All supply-side, given lag and need", "+ all supply-side | lag" = "All supply-side, given the lag", "+ need | lag, supply-side" = "Need, given lag and supply-side"
)
ct <- rd("r18_ablation_contrasts") |>
  filter(contrast %in% names(cn)) |>
  mutate(v = ci(d_rmse, lo, hi)) |>
  select(model, contrast, v) |>
  pivot_wider(names_from = model, values_from = v) |>
  slice(match(names(cn), contrast))
tex(
  "sm7_contrasts",
  "lrrr",
  row("Block added", "Lasso", "Lasso, wider grid", "XGBoost"),
  row(cn[ct$contrast], ct$`Lasso published`, ct$`Lasso extended`, ct$`XGBoost published`)
)
by <- rd("r18b_ablation_by_year") |>
  filter(model != "Persistence") |>
  select(model, val_year, spec, rmse) |>
  bind_rows(transmute(pf, model, val_year = 2023, spec, rmse = coalesce(rmse_seed_avg, rmse))) |>
  pivot_wider(names_from = spec, values_from = rmse) |>
  transmute(model, val_year, need = S2_lag_need - S1_lag, supply = S4_full - S2_lag_need)
stopifnot(
  sum(by$need < -1.5) == 7,
  sum(by$supply < -1.5) == 3,
  sum(abs(by$supply) <= 1.5) == 2,
  sum(by$supply > 1.5) == 3
)
bw <- by |>
  pivot_longer(c(need, supply)) |>
  pivot_wider(names_from = val_year, values_from = value) |>
  arrange(name, model)
tex(
  "sm7_years",
  "llrrrr",
  row("Block added", "Model", "2020", "2021", "2022", "2023"),
  row(
    ifelse(bw$name == "need", "Need, given the lag", "All supply-side, given lag and need"),
    bw$model,
    n_(bw$`2020`),
    n_(bw$`2021`),
    n_(bw$`2022`),
    n_(bw$`2023`)
  )
)
gp <- rd("r20_grouped_permutation")
ord <- c(
  "Autoregressive term (y_lag1)",
  "Need-side block",
  "Clinical complexity and morbidity",
  "Population and socioeconomic characteristics",
  "Supply-side block",
  "Service utilization",
  "Quality indicators",
  "Provider resources",
  "Ownership"
)
gp <- gp |> slice(match(ord, group))
lab <- ifelse(gp$group %in% ord[c(3, 4, 6:9)], paste0("\\quad ", gp$group), gp$group) |>
  str_replace("Autoregressive term \\(y_lag1\\)", "Autoregressive term $Y_{i,t-1}$") |>
  str_replace("-side block", "-side blocks, jointly")
tex(
  "sm7_permutation",
  "lr",
  row("Block permuted", "Increase in RMSE"),
  row(lab, ci(gp$d_rmse, gp$p2.5, gp$p97.5))
)

# SM4
cv <- c(
  agendes_agend02 = "Schedule adherence",
  assigned_pop = "Assigned population",
  poblacio_assignada_i_atesa = "Assigned population attended (\\%)",
  tipprof4_acc5d = "Nurse accessibility within 5 days",
  agendes_agend09 = "Visit supply",
  caract_eap_indaquas = "Socioeconomic index"
)
it <- rd("r20_interactions_fig3") |> slice(match(names(cv), covariate))
tex(
  "sm4_interactions", "lrrrrr", c(
    "& \\multicolumn{2}{c}{Total contribution} & \\multicolumn{2}{c}{Interaction with GP} & Interaction with lag \\\\",
    "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
    row(
      "Covariate",
      "Mean absolute",
      "$\\rho$ with value",
      "Mean absolute",
      "Maximum",
      "Mean absolute"
    )
  ),
  row(
    cv[it$covariate],
    n_(it$mean_abs_shap, 2),
    n_(it$rho_value_shap, 2),
    n_(it$mean_abs_interaction_GP, 2),
    n_(it$max_abs_interaction_GP, 2),
    n_(it$top_partner_mean_abs, 2)
  )
)
stopifnot(all(it$top_partner == "y_lag1"))

# Workbooks
f <- readRDS("data/0_1_filteredVars.RDS")
va <- readxl::read_excel("variable_analysis.xlsx")
MAN <- "caract_eap_pobtip"
src <- setNames(va$Origen, va$cleaned_name)
sm1 <- readxl::read_excel(paste0(IN, "Supp_Mat_1_variables.xlsx"), "all_variables") |>
  mutate(
    source = case_when(
      role == "Identifier" ~ "Compiled for this study",
      src[variable] == "Central Resultats" ~ "Results Centre",
      src[variable] == "own" ~ "Compiled for this study",
      TRUE ~ "SISAP"
    ),
    excluded_manually = variable == MAN, dropped_missingness = dropped_missingness & variable != MAN
  ) |>
  relocate(source, .after = raw_group) |>
  relocate(excluded_manually, .after = dropped_missingness)
stopifnot(sum(sm1$dropped_missingness) == 142, sum(sm1$excluded_manually) == 1)
cs <- table(sm1$source[sm1$role == "Covariate"])
print(cs)
stopifnot(cs[["SISAP"]] == 711, cs[["Results Centre"]] == 49, cs[["Compiled for this study"]] == 3)
ex <- rd("r21_exclusions_by_domain") |>
  mutate(excluded_manually = as.integer(domain == sm1$domain[sm1$variable == MAN])) |>
  transmute(
    domain,
    initial_covariates = initial,
    excluded_by_filter = excluded - excluded_manually,
    excluded_manually,
    excluded_pct = round(pct_excluded, 1),
    of_which_first_recorded_in_2023 = only_recorded_2023,
    of_which_visit_counts_by_professional_and_type = visit_block
  )
stopifnot(sum(ex$excluded_by_filter) == 142, sum(ex$excluded_manually) == 1)
cd <- rd("r21_coverage_by_domain") |>
  transmute(
    domain,
    retained_covariates = n,
    mean_missing_pct_ICS_teams = round(mean_na_ics, 1),
    mean_missing_pct_other_teams = round(mean_na_other, 1),
    recorded_almost_only_for_ICS = ics_only,
    selected_covariates = selected,
    selected_recorded_almost_only_for_ICS = selected_ics_only
  )
si <- intersect(sm1$variable[sm1$source == "SISAP" & sm1$role == "Covariate"], names(f))
ics <- f$tit_des == "Institut Català de la Salut"
cy <- tibble(year = f$year, m = rowMeans(is.na(f[si])) > .95, ics) |>
  group_by(year) |>
  summarise(
    teams = n(),
    teams_with_SISAP_indicators_almost_entirely_missing = sum(m),
    of_which_ICS = sum(m & ics)
  )
print(as.data.frame(cy))
fr <- rd("r21_missingness_rule_comparison") |>
  transmute(
    rule = str_replace(rule, "^published", "applied in the paper"),
    covariates_excluded = dropped,
    excluded_only_by_this_rule = dropped_only_here,
    excluded_only_by_the_rule_in_the_paper = dropped_only_published,
    affected_among_the_251_selected = selected_251_affected
  )
rm1 <- readxl::read_excel(paste0(IN, "Supp_Mat_1_variables.xlsx"), "readme") |>
  mutate(meaning = str_replace(
    meaning,
    "^TRUE for the 143 variables",
    "TRUE for the 142 variables"
  )) |>
  add_row(
    field = "source",
    meaning = "Data source: SISAP, the Results Centre of AQuAS, or compiled for this study.",
    .before = 6
  ) |>
  add_row(
    field = "excluded_manually",
    meaning = "TRUE for the one descriptor (type of population served) excluded manually, not by the missingness filter.",
    .before = 9
  ) |>
  add_row(
    field = c(
      "sheet excluded_by_domain",
      "sheet coverage_by_domain",
      "sheet coverage_by_year",
      "sheet filter_check"
    ),
    meaning = c(
      "Covariates excluded from the initial 763, by domain: 142 by the missingness filter and one manually. 105 of the 108 service-utilization exclusions are visit counts by professional and visit type, first recorded in 2023.",
      "Mean percentage of missing team-years among retained covariates, for teams managed by the Catalan Health Institute (ICS) and for the rest. 'Recorded almost only for ICS' marks covariates that are essentially absent for other providers.",
      "Teams for which more than 95% of the retained SISAP covariates are missing, by year.",
      "The filter applied to all six study years, compared with the same thresholds applied to the training years (2018-2022) only."
    )
  )
stopifnot(any(str_detect(rm1$meaning, "142 variables")))
writexl::write_xlsx(
  list(all_variables = sm1, dropped_missingness = sm1 |>
    filter(dropped_missingness) |>
    select(
      variable,
      english_description,
      domain,
      raw_group,
      source
    ), excluded_by_domain = ex, coverage_by_domain = cd, coverage_by_year = cy, filter_check = fr, readme = rm1),
  paste0(OUT, "Supp_Mat_1_variables.xlsx")
)

p4 <- paste0(IN, "Supp_Mat_4_correlation_structure.xlsx")
invisible(file.copy(paste0(IN, "Supp_Mat_3_threshold_sensitivity.xlsx"), OUT, overwrite = TRUE))
w4 <- lapply(setNames(nm = readxl::excel_sheets(p4)), \(x) readxl::read_excel(p4, x))
d_ <- function(v) unname(str_remove_all(cv[v], "\\\\"))
rm4 <- w4$readme
w4$readme <- NULL
w4$interactions_GP <- it |>
  transmute(
    variable = covariate,
    description = d_(covariate),
    mean_abs_contribution = mean_abs_shap,
    rho_value_contribution = rho_value_shap,
    mean_abs_interaction_with_GP = mean_abs_interaction_GP,
    max_abs_interaction_with_GP = max_abs_interaction_GP,
    rank_of_GP_among_partners = rank_GP_among_partners,
    strongest_partner = top_partner,
    mean_abs_interaction_with_strongest_partner = top_partner_mean_abs
  )
w4$interactions_by_group <- rd("r20_interactions_quadrants") |>
  transmute(
    variable = covariate,
    description = d_(covariate),
    covariate_above_median = high_cov,
    GP_accessibility_above_median = high_GP,
    teams = n,
    mean_interaction,
    mean_contribution_covariate = mean_shap_cov,
    mean_contribution_GP = mean_shap_GP
  )
w4$readme <- bind_rows(
  rm4,
  setNames(
    tibble(
      a = c("interactions_GP", "interactions_by_group"),
      b = c(
        "SHAP interaction values between GP accessibility and the covariates of Figure 3 (published XGBoost model, 374 teams, 2023 test year). Each value adds the two symmetric halves of the interaction matrix, in admissions per 100,000.",
        "The same interaction values and the two separate contributions, averaged over teams above or below the median of each covariate."
      )
    ),
    names(rm4)
  )
)
writexl::write_xlsx(w4, paste0(OUT, "Supp_Mat_4_correlation_structure.xlsx"))

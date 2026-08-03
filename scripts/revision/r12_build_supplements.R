# r12_build_supplements.R - builds the supplementary material files.
#
#   SM1  variable -> description, domain, and status at each pipeline stage,
#        including the list of variables removed by the missingness filter.
#   SM3  full sensitivity grid for the selection thresholds.
#   SM4  correlation structure of the top predictors.
#
# Reads stored artefacts only: no model is retrained and Boruta is not re-executed.
# Outputs: the Supplemental Material workbooks and the SM4 correlation figure.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble)
})
source("scripts/revision/domain_map.R")

OUT <- "supplementary"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

id_cols <- c("acsc_100mil_hab", "eap_anonym_cod", "year")

# ---------------------------------------------------------------- SM1 ------
raw     <- readRDS("data/input_0_0_data.RDS")
filt    <- readRDS("data/0_1_filteredVars.RDS")
art     <- readRDS("data/1_artefactos_feat_selection_623Vars07-11-2025.rds")
sel_all <- art$sel_all
dropped <- read_csv("data/0_1_droppedVars.csv", show_col_types = FALSE)[[1]]

stopifnot(length(sel_all) == 251)
cat("== r12: raw =", ncol(raw), "cols | filt =", ncol(filt),
    "cols | dropped =", length(dropped), "| sel_all =", length(sel_all), "\n")

dm <- get_domain_map()

sm1 <- map_domains(names(raw), dm) |>
  mutate(
    role = case_when(
      variable == "acsc_100mil_hab"                ~ "Outcome",
      variable %in% c("eap_anonym_cod", "year")    ~ "Identifier",
      TRUE                                         ~ "Covariate"
    ),
    dropped_missingness   = variable %in% dropped,
    retained_in_final_623 = variable %in% names(filt),
    selected_in_251       = variable %in% sel_all,
    domain                = coalesce(domain, "Unclassified")
  ) |>
  transmute(
    variable,
    # centraletes_centlf02/02a/02b no figuran en variable_analysis.xlsx; el dominio lo
    # fija el override de domain_map.R y aquí se etiquetan sin inventar el contenido
    # del indicador.
    english_description = if_else(
      variable %in% CENTRALETES_SERVICE_UTIL,
      "Telephone switchboard indicator (not documented in the variable dictionary)",
      english_description
    ),
    domain,
    raw_group,
    role,
    dropped_missingness,
    retained_in_final_623,
    selected_in_251
  ) |>
  arrange(desc(selected_in_251), domain, variable)

# Hard checks against the figures reported in the paper
stopifnot(sum(sm1$dropped_missingness) == 143)
stopifnot(sum(sm1$retained_in_final_623) == ncol(filt))
stopifnot(sum(sm1$selected_in_251) == length(intersect(sel_all, names(raw))))
cat("   SM1: ", nrow(sm1), " variables | eliminadas ", sum(sm1$dropped_missingness),
    " | retenidas ", sum(sm1$retained_in_final_623),
    " | seleccionadas ", sum(sm1$selected_in_251), "\n", sep = "")

sm1_dropped <- sm1 |>
  filter(dropped_missingness) |>
  select(variable, english_description, domain, raw_group)

sm1_readme <- tribble(
  ~field, ~meaning,
  "variable", "Variable name as it appears in the analysis dataset.",
  "english_description", "Human-readable description (source: variable_analysis.xlsx).",
  "domain", "Conceptual domain used for the SHAP decomposition. One domain per variable; accessibility and longitudinality indicators are folded into Quality indicators and referrals into Service utilization.",
  "raw_group", "Original grouping label before the canonical recoding.",
  "role", "Outcome, Identifier or Covariate.",
  "dropped_missingness", "TRUE for the 143 variables removed by the missingness filter (>50% missing in every study year, or >45% missing in more than four of the six years).",
  "retained_in_final_623", "TRUE for the columns of the final 2,241 x 623 analysis dataset.",
  "selected_in_251", "TRUE for the 251 covariates retained by the multi-signal selection ensemble."
)

writexl::write_xlsx(
  list(all_variables      = sm1,
       dropped_missingness = sm1_dropped,
       readme             = sm1_readme),
  file.path(OUT, "Supp_Mat_1_variables.xlsx")
)

# ---------------------------------------------------------------- SM3 ------
sens <- read_csv("revision/analysis/threshold_sensitivity.csv", show_col_types = FALSE) |>
  transmute(
    stability_threshold      = stability,
    cumulative_shap_threshold = shap_cum,
    n_selected,
    overlap_with_published_251 = overlap_n,
    jaccard_vs_published_251   = round(jaccard_vs_251, 4),
    published_rule             = stability == 0.6 & shap_cum == 0.90
  ) |>
  arrange(stability_threshold, cumulative_shap_threshold)

sm3_readme <- tribble(
  ~field, ~meaning,
  "stability_threshold", "Minimum share of cross-validation folds in which a covariate must be retained by Boruta or by the Elastic Net to count as stable.",
  "cumulative_shap_threshold", "Cumulative share of mean absolute SHAP importance used to define the top-ranked covariates added to the stable set.",
  "n_selected", "Size of the resulting covariate set.",
  "overlap_with_published_251", "Number of covariates shared with the published 251-covariate set.",
  "jaccard_vs_published_251", "Jaccard similarity between the resulting set and the published 251-covariate set.",
  "published_rule", "TRUE for the rule used in the manuscript (stability >= 0.60, cumulative SHAP <= 0.90).",
  "", "",
  "Provenance", "Recomputed from the stored per-fold selection artefacts (1_artefactos_feat_selection_623Vars07-11-2025.rds) by scripts/revision/r06_threshold_sensitivity.R. Boruta was not re-run.",
  "Note", "The original selection used two folds, so observed fold shares take the values 0.5 and 1.0; thresholds of 0.6 and 0.7 are therefore equivalent to 'selected in both folds'."
)

writexl::write_xlsx(
  list(sensitivity_grid = sens, readme = sm3_readme),
  file.path(OUT, "Supp_Mat_3_threshold_sensitivity.xlsx")
)
cat("   SM3: ", nrow(sens), " combinaciones de umbrales\n", sep = "")

# ---------------------------------------------------------------- SM4 ------
cormat <- read_csv("revision/analysis/top10_shap_correlations.csv", show_col_types = FALSE) |>
  rename(variable = 1)

cor_long <- cormat |>
  pivot_longer(-variable, names_to = "variable_2", values_to = "spearman_rho") |>
  filter(variable < variable_2) |>
  rename(variable_1 = variable) |>
  arrange(desc(abs(spearman_rho)))

cor_dom <- map_domains(cormat$variable, dm) |>
  transmute(variable,
            english_description = if_else(variable == "y_lag1",
                                          "ACSC rate, lag 1 (outcome)",
                                          english_description),
            domain = coalesce(domain, "Unclassified"))

# GP versus nurse accessibility, reported separately in SM4.
# These two covariates are not part of the top-predictor block, so their correlation
# is computed here on the final analysis dataset.
#
acc_vars <- c(GP = "tipprof1_acc5d", Nurse = "tipprof4_acc5d")
stopifnot(all(acc_vars %in% names(filt)))
acc_rho <- function(df) {
  suppressWarnings(cor(df[[acc_vars[["GP"]]]], df[[acc_vars[["Nurse"]]]],
                       method = "spearman", use = "complete.obs"))
}
acc_pair <- tibble(
  subset        = c("Test year (2023)", "Full panel (2018-2023)"),
  variable_1    = acc_vars[["GP"]],
  variable_2    = acc_vars[["Nurse"]],
  description_1 = "Accessibility within 5 days - General Practitioner",
  description_2 = "Accessibility within 5 days - Nurse",
  n_complete    = c(sum(complete.cases(filt[filt$year == 2023, acc_vars])),
                    sum(complete.cases(filt[, acc_vars]))),
  spearman_rho  = round(c(acc_rho(filt[filt$year == 2023, ]), acc_rho(filt)), 3)
)
print(as.data.frame(acc_pair[, c("subset", "n_complete", "spearman_rho")]))

sm4_readme <- tribble(
  ~field, ~meaning,
  "spearman_matrix", "Pairwise Spearman rank correlations among the covariates with the largest mean absolute SHAP contribution, computed on the 2023 test year.",
  "pairs_long", "The same information as an ordered list of unique pairs, sorted by absolute correlation.",
  "variable_domains", "Description and conceptual domain of each covariate in the matrix.",
  "accessibility_pair", "Spearman correlation between GP and nurse accessibility within 5 days, the pair discussed in the Results. These two covariates are not part of the top-predictor block above, so their correlation is reported separately.",
  "", "",
  "Purpose", "Documents the dependence among top predictors. Because SHAP attributions can be split arbitrarily among strongly correlated near-substitutes, the manuscript treats the domain-level decomposition, not individual rankings, as the primary aggregate result.",
  "Provenance", "revision/analysis/top10_shap_correlations.csv and data/0_1_filteredVars.RDS; figure fig_sm4_top_predictor_correlations.pdf."
)

writexl::write_xlsx(
  list(spearman_matrix    = cormat,
       pairs_long         = cor_long,
       variable_domains   = cor_dom,
       accessibility_pair = acc_pair,
       readme             = sm4_readme),
  file.path(OUT, "Supp_Mat_4_correlation_structure.xlsx")
)
cat("   SM4: matriz ", nrow(cormat), "x", ncol(cormat) - 1,
    " | max |rho| fuera de la diagonal = ", max(abs(cor_long$spearman_rho)), "\n", sep = "")

# Heatmap del bloque de correlacion para el PDF de SM4 (mismo estilo que r11_figures.R)
suppressPackageStartupMessages({ library(ggplot2); library(forcats) })

lab <- setNames(cor_dom$english_description, cor_dom$variable)
lab[is.na(lab)] <- names(lab)[is.na(lab)]
lab["y_lag1"] <- "ACSC rate, lag 1 (outcome)"

heat_df <- cormat |>
  pivot_longer(-variable, names_to = "variable_2", values_to = "rho") |>
  mutate(v1 = factor(lab[variable],   levels = rev(lab[cormat$variable])),
         v2 = factor(lab[variable_2], levels = lab[cormat$variable]))

p_cor <- ggplot(heat_df, aes(v2, v1, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 2.9,
            colour = ifelse(abs(heat_df$rho) > 0.6, "white", "grey20")) +
  scale_fill_gradient2(low = "#3B7EA1", mid = "white", high = "#C1553B",
                       midpoint = 0, limits = c(-1, 1), name = "Spearman rho") +
  scale_x_discrete(position = "top", labels = function(x) stringr::str_wrap(x, 18)) +
  scale_y_discrete(labels = function(x) stringr::str_wrap(x, 30)) +
  labs(x = NULL, y = NULL,
       caption = "Spearman rank correlations, 2023 test year. Covariates ordered by mean absolute SHAP contribution.") +
  theme_minimal(base_size = 9) +
  theme(plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        axis.text.x = element_text(angle = 45, hjust = 0, size = 7.5, colour = "grey20"),
        axis.text.y = element_text(size = 7.5, colour = "grey20"),
        panel.grid = element_blank(),
        legend.position = "bottom",
        legend.title = element_text(size = 8, colour = "grey30",
                                    vjust = 0.9),
        legend.key.width = unit(1.6, "cm"),
        plot.caption = element_text(colour = "grey50", size = 7, hjust = 0))

dir.create("revision/figures", showWarnings = FALSE, recursive = TRUE)
ggsave("revision/figures/fig_sm4_top_predictor_correlations.pdf", p_cor,
       width = 8.5, height = 8, device = cairo_pdf, bg = "white")
ggsave("revision/figures/fig_sm4_top_predictor_correlations.png", p_cor,
       width = 8.5, height = 8, dpi = 300, bg = "white")
cat("   SM4: figura fig_sm4_top_predictor_correlations.(pdf|png)\n")

cat("== r12 DONE ==\n")

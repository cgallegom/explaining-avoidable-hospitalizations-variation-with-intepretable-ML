# r02_domain_recount.R - covariate counts per conceptual domain.
# Recomputes the variable -> domain counts at three pipeline stages: the initial
# feature space, the 623-column final set, and the 251 selected covariates. Also
# emits the complete variable-level mapping.
# Outputs: revision/analysis/domain_counts.csv,
#          revision/analysis/variable_domain_mapping.xlsx,
#          revision/tables/tab_domain_counts.tex

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr)
})
source("scripts/revision/domain_map.R")

raw  <- readRDS("data/input_0_0_data.RDS")
filt <- readRDS("data/0_1_filteredVars.RDS")
load("data/1_workspace_feat_selection_623Vars07-11-2025.RData")  # aporta sel_all (251)

stopifnot(exists("sel_all"))
cat("== r02: sel_all tiene", length(sel_all), "variables ==\n")
cat("¿y_lag1 en sel_all?:", "y_lag1" %in% sel_all, "\n\n")

dm <- get_domain_map()
cat("Grupos crudos en variable_analysis.xlsx:\n")
print(dm |> count(raw_group, sort = TRUE), n = 30)
cat("\nDominios canónicos tras recodificación:\n")
print(dm |> count(domain, sort = TRUE), n = 20)

id_cols <- c("acsc_100mil_hab", "eap_anonym_cod", "year")

count_domains <- function(vars, label) {
  m <- map_domains(setdiff(vars, id_cols), dm)
  unmapped <- m |> filter(is.na(domain))
  if (nrow(unmapped) > 0) {
    cat(sprintf("\n[%s] variables SIN mapear (%d):\n", label, nrow(unmapped)))
    print(head(unmapped$variable, 30))
  }
  m |>
    mutate(domain = coalesce(domain, "UNMAPPED")) |>
    count(domain, name = label)
}

c_raw <- count_domains(names(raw),  "initial_space")
c_623 <- count_domains(names(filt), "final_623")
c_251 <- count_domains(sel_all,     "selected_251")

counts <- full_join(c_raw, c_623, by = "domain") |>
  full_join(c_251, by = "domain") |>
  mutate(across(where(is.numeric), \(x) replace_na(x, 0L))) |>
  arrange(desc(final_623))
print(counts, n = 20)
cat("\nTotales: initial =", sum(counts$initial_space),
    "| final_623 =", sum(counts$final_623),
    "| selected =", sum(counts$selected_251), "\n")
cat("\n")

# ---- Mapeo completo por variable (apéndice / supplementary) ----
full_mapping <- map_domains(setdiff(names(filt), id_cols), dm) |>
  mutate(
    in_selected_251 = variable %in% sel_all,
    domain = coalesce(domain, "UNMAPPED")
  ) |>
  arrange(domain, variable)

dir.create("revision/analysis", showWarnings = FALSE, recursive = TRUE)
dir.create("revision/tables",   showWarnings = FALSE, recursive = TRUE)
write_csv(counts, "revision/analysis/domain_counts.csv")
writexl::write_xlsx(
  list(domain_counts = counts, variable_mapping = full_mapping),
  "revision/analysis/variable_domain_mapping.xlsx"
)

source("scripts/revision/utils_eval.R")
tab <- counts |>
  transmute(Domain = domain,
            `Initial space` = initial_space,
            `Final set` = final_623,
            `Selected set` = selected_251)
write_booktabs(tab, "revision/tables/tab_domain_counts.tex",
               caption = "Number of covariates per domain in the initial feature space, the final feature set after the missingness filter, and the selected feature set",
               label = "tab:domain_counts", digits = 0)

writeLines(c(
  "# r02 — Recuento de dominios",
  "",
  sprintf("- initial_space total: %d.", sum(counts$initial_space)),
  sprintf("- final_623 total: %d (columnas del dataset final menos target/IDs).", sum(counts$final_623)),
  sprintf("- selected total: %d (sel_all%s).", sum(counts$selected_251),
          ifelse("y_lag1" %in% sel_all, " incluye y_lag1", "; y_lag1 aparte")),
  "",
  "Los conteos por dominio para el .tex corregido están en domain_counts.csv;",
  "el mapeo completo variable->dominio en variable_domain_mapping.xlsx."
), "revision/analysis/r02_notes.md")
cat("== r02 DONE ==\n")

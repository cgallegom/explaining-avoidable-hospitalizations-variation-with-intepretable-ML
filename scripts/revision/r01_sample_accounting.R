# r01_sample_accounting.R - sample accounting for the unbalanced panel.
# Counts teams and team-year observations per year and lists the absent team-year
# cells (team openings, closures and mergers).
# Outputs: revision/analysis/sample_accounting_by_year.csv,
#          revision/analysis/missing_team_years.csv,
#          revision/tables/tab_sample_accounting.tex

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr)
})

raw     <- readRDS("data/input_0_0_data.RDS")
filt    <- readRDS("data/0_1_filteredVars.RDS")
dropped <- read_csv("data/0_1_droppedVars.csv", show_col_types = FALSE)

cat("== r01: dimensiones ==\n")
cat("input_0_0_data.RDS :", nrow(raw), "x", ncol(raw), "\n")
cat("0_1_filteredVars   :", nrow(filt), "x", ncol(filt), "\n")
cat("droppedVars (filas):", nrow(dropped), "\n")
cat("check cascada cols : ", ncol(raw), "-", nrow(dropped), "=", ncol(raw) - nrow(dropped),
    " (esperado", ncol(filt), ")\n\n")

stopifnot(nrow(raw) == nrow(filt))  # el filtro elimina columnas, no filas

# ---- EAPs y observaciones por año ----
by_year <- filt |>
  group_by(year) |>
  summarise(n_pct = n_distinct(eap_anonym_cod), n_obs = n(), .groups = "drop")
print(by_year)

n_teams <- n_distinct(filt$eap_anonym_cod)
n_years <- n_distinct(filt$year)
cat("\nEAPs únicos:", n_teams, "| años:", n_years,
    "| balanceado sería:", n_teams * n_years, "| observado:", nrow(filt), "\n")

# ---- Celdas faltantes del panel ----
full_grid <- expand_grid(
  eap_anonym_cod = unique(filt$eap_anonym_cod),
  year           = sort(unique(filt$year))
)
missing_cells <- anti_join(full_grid, filt |> select(eap_anonym_cod, year),
                           by = c("eap_anonym_cod", "year"))
cat("team-years ausentes:", nrow(missing_cells), "\n")
print(missing_cells |> count(year, name = "n_missing"))

teams_incomplete <- missing_cells |> count(eap_anonym_cod, name = "years_missing")
n_complete <- n_teams - nrow(teams_incomplete)
cat("\nEquipos con panel completo (6 años):", n_complete,
    "| incompleto:", nrow(teams_incomplete), "\n")
cat("\n")

# ---- Candidatos a columna de población (para r05) ----
pop_cols <- grep("pobla|pop|assign", names(filt), value = TRUE, ignore.case = TRUE)
cat("Candidatos a población asignada:", paste(head(pop_cols, 15), collapse = ", "), "\n\n")

# ---- Missingness del target y de y_lag1 tras el lag ----
cat("NAs en target:", sum(is.na(filt$acsc_100mil_hab)), "\n")
lagged <- filt |>
  arrange(eap_anonym_cod, year) |>
  group_by(eap_anonym_cod) |>
  mutate(y_lag1 = dplyr::lag(acsc_100mil_hab, 1)) |>
  ungroup()
cat("NAs en y_lag1 (por diseño, primer año de cada EAP):", sum(is.na(lagged$y_lag1)), "\n")
cat("Filas test 2023:", sum(filt$year == max(filt$year)), "\n\n")

# ---- Outputs ----
dir.create("revision/analysis", showWarnings = FALSE, recursive = TRUE)
dir.create("revision/tables",   showWarnings = FALSE, recursive = TRUE)

write_csv(by_year, "revision/analysis/sample_accounting_by_year.csv")
write_csv(missing_cells, "revision/analysis/missing_team_years.csv")

source("scripts/revision/utils_eval.R")
tab <- by_year |>
  transmute(Year = year, `PCTs` = n_pct, `Team-year obs.` = n_obs) |>
  bind_rows(tibble(Year = NA, `PCTs` = n_teams, `Team-year obs.` = nrow(filt)))
tab$Year <- ifelse(is.na(tab$Year), "Total (distinct)", as.character(tab$Year))
write_booktabs(tab, "revision/tables/tab_sample_accounting.tex",
               caption = "Sample accounting: primary care teams and team-year observations by year",
               label   = "tab:sample_accounting", digits = 0)

notes <- c(
  "# r01 - Sample accounting",
  "",
  sprintf("- Espacio inicial de variables: %d columnas (input_0_0_data.RDS).", ncol(raw)),
  sprintf("- Variables eliminadas por filtro de missingness: %d (0_1_droppedVars.csv).", nrow(dropped)),
  sprintf("- Dataset final: %d columnas x %d filas.", ncol(filt), nrow(filt)),
  sprintf("- EAPs únicos: %d; años: %d; panel balanceado daría %d obs.", n_teams, n_years, n_teams * n_years),
  sprintf("- Team-years ausentes: %d -> panel NO balanceado.", nrow(missing_cells)),
  sprintf("- Equipos con panel completo: %d; incompleto: %d.", n_complete, nrow(teams_incomplete)),
  "",
  sprintf("- Team-year observations in the final dataset: %d.", nrow(filt)),
  ""
)
writeLines(notes, "revision/analysis/r01_notes.md")
cat("== r01 DONE ==\n")

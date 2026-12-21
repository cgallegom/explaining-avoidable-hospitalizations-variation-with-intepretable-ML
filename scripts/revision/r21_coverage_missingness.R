# Data sources, coverage by provider, the missingness filter on six years against the
# training years only, team entries and exits, and domain shares under other mappings of
# prescriptions per person.
# Output: revision/analysis/r21_*.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(readxl)
  library(tidyr)
})
source("scripts/revision/domain_map.R")
raw <- readRDS("data/input_0_0_data.RDS")
f <- readRDS("data/0_1_filteredVars.RDS")
id <- c("year", "eap_anonym_cod", "acsc_100mil_hab")
sel <- readRDS("data/1_artefactos_feat_selection_623Vars07-11-2025.rds")$sel_all
dom <- map_domains(setdiff(names(raw), id)) |> distinct(variable, .keep_all = TRUE)
cat("Dominios sin mapear:", paste(dom$variable[is.na(dom$domain)], collapse = ", "), "\n")

# Sources
va <- read_excel("variable_analysis.xlsx") |>
  transmute(variable = cleaned_name, source = Origen) |>
  distinct(variable, .keep_all = TRUE)
prov <- dom |>
  left_join(va, by = "variable") |>
  mutate(final = variable %in% names(f), selected = variable %in% sel)
print(prov |>
  group_by(source) |>
  summarise(initial = n(), final = sum(final), selected = sum(selected)))
print(prov |>
  filter(source == "own" | is.na(source)) |>
  select(variable, source, domain, final, selected) |>
  as.data.frame())

# Missingness filter
m <- sapply(split(raw, raw$year), \(x) colMeans(is.na(x)) * 100)
m <- m[setdiff(rownames(m), id), ]
rule <- function(m, k) rownames(m)[rowSums(m > 50) == ncol(m) | rowSums(m > 45) > k]
full <- rule(m, 4)
tr <- m[, as.character(2018:2022)]
cmp <- tibble(
  rule = c(
    "published: 2018-2023, >45% in more than 4 of 6 years",
    "training only: >45% in more than 4 of 5 years",
    "training only: >45% in more than 3 of 5 years"
  ),
  dropped = c(length(full), length(rule(tr, 4)), length(rule(tr, 3))),
  dropped_only_here = c(0, length(setdiff(rule(tr, 4), full)), length(setdiff(rule(tr, 3), full))),
  dropped_only_published = c(
    0,
    length(setdiff(full, rule(tr, 4))),
    length(setdiff(full, rule(tr, 3)))
  ),
  selected_251_affected = c(
    0,
    length(intersect(rule(tr, 4), sel)),
    length(intersect(rule(tr, 3), sel))
  )
)
write_csv(cmp, "revision/analysis/r21_missingness_rule_comparison.csv")
print(as.data.frame(cmp))
cat(
  "Eliminadas de facto:",
  length(setdiff(names(raw), names(f))),
  "| fuera de la regla:",
  setdiff(setdiff(names(raw), names(f)), full),
  "\n"
)

# Exclusions by domain
dr <- dom |>
  filter(!variable %in% names(f)) |>
  mutate(block_2023 = rowSums(m[variable, as.character(2018:2022)] == 100) == 5 & m[variable, "2023"] < 100)
ex <- dom |>
  count(domain, name = "initial") |>
  left_join(dr |>
    group_by(domain) |>
    summarise(
      excluded = n(),
      only_recorded_2023 = sum(block_2023),
      visit_block = sum(grepl("^visites_ecap", variable))
    ), by = "domain") |>
  mutate(across(where(is.numeric), \(x) replace_na(x, 0L)), pct_excluded = 100 * excluded / initial)
write_csv(ex, "revision/analysis/r21_exclusions_by_domain.csv")
print(as.data.frame(ex), digits = 3)

# Coverage by provider
ics <- as.character(f$tit_des) == "Institut Català de la Salut"
stopifnot(sum(ics) == 1733)
v <- setdiff(names(f), c(id, "ep_des", "tit_des"))
cov <- tibble(
  variable = v,
  na_ics = colMeans(is.na(f[ics, v])),
  na_other = colMeans(is.na(f[!ics, v]))
) |>
  left_join(dom, by = "variable") |>
  mutate(ics_only = na_other > .9 & na_ics < .5, selected = variable %in% sel)
covd <- cov |>
  group_by(domain) |>
  summarise(
    n = n(),
    mean_na_ics = 100 * mean(na_ics),
    mean_na_other = 100 * mean(na_other),
    ics_only = sum(ics_only),
    selected = sum(selected),
    selected_ics_only = sum(ics_only & selected)
  )
write_csv(cov |>
  select(
    variable,
    domain,
    na_ics,
    na_other,
    ics_only,
    selected
  ), "revision/analysis/r21_coverage_by_variable.csv")
write_csv(covd, "revision/analysis/r21_coverage_by_domain.csv")
covd$selected_ics_only <- sapply(
  covd$domain,
  \(d) sum(cov$ics_only & cov$selected & cov$domain == d)
)
write_csv(covd, "revision/analysis/r21_coverage_by_domain.csv")
print(as.data.frame(covd), digits = 3)
cat(
  "Obs. no ICS:",
  round(100 * mean(!ics), 1),
  "% | equipos no ICS:",
  n_distinct(f$eap_anonym_cod[!ics]),
  "\n"
)
cat("Equipos que cambian de titularidad:", f |>
  group_by(eap_anonym_cod) |>
  summarise(k = n_distinct(tit_des)) |>
  filter(k > 1) |>
  nrow(), "\n")

# Entries, exits and large population changes
p <- f |>
  arrange(eap_anonym_cod, year) |>
  group_by(eap_anonym_cod) |>
  mutate(first = min(year), last = max(year), dpop = assigned_pop / lag(assigned_pop) - 1) |>
  ungroup()
ev <- bind_rows(
  p |>
    filter(first > 2018, year == first) |>
    mutate(event = "entry"), p |>
    filter(last < 2023, year == last) |>
    mutate(event = "last year observed"),
  p |> filter(abs(dpop) > .25) |> mutate(event = "assigned population change >25%")
) |>
  select(event, eap_anonym_cod, year, assigned_pop, dpop, tit_des) |>
  arrange(event, year)
write_csv(ev, "revision/analysis/r21_team_events.csv")
print(as.data.frame(ev), digits = 3)

# Domain shares and prescriptions per person
sh <- read_csv("revision/analysis/shap_by_variable_r09.csv", show_col_types = FALSE) |>
  filter(variable != "y_lag1")
tot <- sum(sh$mean_abs_shap)
rx <- sh$variable == "receptes_per_persona"
s1 <- sh |>
  group_by(domain) |>
  summarise(published = 100 * sum(mean_abs_shap) / tot)
s2 <- sh |>
  mutate(domain = if_else(rx, "Service utilization", domain)) |>
  group_by(domain) |>
  summarise(rx_as_utilization = 100 * sum(mean_abs_shap) / tot)
s3 <- sh |>
  mutate(domain = if_else(rx, "Clinical complexity and morbidity", domain)) |>
  group_by(domain) |>
  summarise(rx_as_need = 100 * sum(mean_abs_shap) / tot)
s <- s1 |>
  left_join(s2, by = "domain") |>
  left_join(s3, by = "domain")
write_csv(s, "revision/analysis/r21_domain_share_sensitivity.csv")
print(as.data.frame(s), digits = 3)
cat(
  "Prescripciones:",
  round(100 * sh$mean_abs_shap[rx] / tot, 1),
  "% del total sustantivo\nVars casi solo ICS:",
  round(100 * sum(sh$mean_abs_shap[sh$variable %in% cov$variable[cov$ics_only]]) / tot, 1),
  "%\n"
)

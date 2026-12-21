# Persistence of team rates: rank correlations between years, variance between and within
# teams, and share of teams that stay in the same stratum every year.
# Output: revision/analysis/persistence_stats.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

DATA <- "data/0_1_filteredVars.RDS"
OUT <- "revision/analysis/persistence_stats.csv"

LOW_CUT <- 750
HIGH_CUT <- 1250

d <- as.data.frame(readRDS(DATA))
df <- data.frame(id = d$eap_anonym_cod, yr = d$year, y = d$acsc_100mil_hab) |>
  filter(!is.na(y))

cat("== r15: persistencia ==\n")
cat(
  "team-years:", nrow(df), "| equipos:", n_distinct(df$id),
  "| años:", paste(range(df$yr), collapse = "-"), "\n\n"
)

as_tier <- function(v) {
  cut(v, c(-Inf, LOW_CUT, HIGH_CUT, Inf),
    labels = c("Low", "Medium", "High")
  )
}

# Stratum of the period average
strata <- df |>
  group_by(id) |>
  summarise(mean_rate = mean(y), .groups = "drop") |>
  mutate(stratum = as_tier(mean_rate))
df <- left_join(df, strata[, c("id", "stratum")], by = "id")

# Rank correlations
yrs <- sort(unique(df$yr))
w <- df |>
  select(id, yr, y) |>
  pivot_wider(names_from = yr, values_from = y)

rho_consec <- sapply(seq_len(length(yrs) - 1), function(i) {
  cor(w[[as.character(yrs[i])]], w[[as.character(yrs[i + 1])]],
    use = "pairwise.complete.obs", method = "spearman"
  )
})
names(rho_consec) <- paste0(yrs[-length(yrs)], "-", yrs[-1])
rho_ends <- cor(w[[as.character(min(yrs))]], w[[as.character(max(yrs))]],
  use = "pairwise.complete.obs", method = "spearman"
)

cat("Spearman entre años consecutivos:\n")
print(round(rho_consec, 3))
cat(sprintf("Spearman %d vs %d: %.3f\n\n", min(yrs), max(yrs), rho_ends))

# Variance decomposition
aov_team <- anova(lm(y ~ factor(id), data = df))
between_share <- aov_team[1, "Sum Sq"] / sum(aov_team[, "Sum Sq"])
aov_both <- anova(lm(y ~ factor(yr) + factor(id), data = df))
year_share <- aov_both[1, "Sum Sq"] / sum(aov_both[, "Sum Sq"])
team_net_share <- aov_both[2, "Sum Sq"] / sum(aov_both[, "Sum Sq"])

cat(sprintf(
  "Varianza entre equipos: %.1f%% | año: %.1f%% | equipo neto de año: %.1f%%\n\n",
  100 * between_share, 100 * year_share, 100 * team_net_share
))

# Teams that never leave their stratum
df$tier_abs <- as.character(as_tier(df$y))
# Same percentiles applied within each year
p_low <- mean(strata$mean_rate < LOW_CUT)
p_high <- mean(strata$mean_rate <= HIGH_CUT)
df <- df |>
  group_by(yr) |>
  mutate(tier_rel = as.character(cut(y,
    c(-Inf, quantile(y, c(p_low, p_high)), Inf),
    labels = c("Low", "Medium", "High")
  ))) |>
  ungroup()

stay_abs <- df |>
  group_by(id) |>
  summarise(all_same = all(tier_abs == stratum), .groups = "drop")
stay_rel <- df |>
  group_by(id) |>
  summarise(all_same = all(tier_rel == stratum), .groups = "drop")

cat(sprintf(
  "Cortes publicados sitúan Low en p%.1f y High en p%.1f de la distribución de medias\n",
  100 * p_low, 100 * p_high
))
cat(sprintf(
  "%% equipos en su estrato TODOS los años — cortes absolutos: %.1f%% | rangos dentro de año: %.1f%%\n\n",
  100 * mean(stay_abs$all_same), 100 * mean(stay_rel$all_same)
))

out <- bind_rows(
  tibble(
    statistic = paste0("spearman_", names(rho_consec)), value = as.numeric(rho_consec),
    note = "rank correlation between consecutive years"
  ),
  tibble(
    statistic = sprintf("spearman_%d_%d", min(yrs), max(yrs)), value = rho_ends,
    note = "rank correlation between period endpoints"
  ),
  tibble(statistic = "spearman_consecutive_min", value = min(rho_consec), note = "range floor"),
  tibble(statistic = "spearman_consecutive_max", value = max(rho_consec), note = "range ceiling"),
  tibble(
    statistic = "variance_share_between_teams", value = between_share,
    note = "team effects, no year adjustment"
  ),
  tibble(statistic = "variance_share_year", value = year_share, note = "year effects"),
  tibble(
    statistic = "variance_share_between_teams_net_year", value = team_net_share,
    note = "team effects net of year"
  ),
  tibble(
    statistic = "pct_teams_same_stratum_all_years_absolute", value = mean(stay_abs$all_same),
    note = "fixed 750/1250 cut-points applied yearly"
  ),
  tibble(
    statistic = "pct_teams_same_stratum_all_years_relative", value = mean(stay_rel$all_same),
    note = "within-year percentile ranks at the same positions"
  ),
  tibble(statistic = "cutpoint_percentile_low", value = p_low, note = "percentile of 750"),
  tibble(statistic = "cutpoint_percentile_high", value = p_high, note = "percentile of 1250")
)
dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)
write_csv(out, OUT)
cat("Escrito:", OUT, "\n")

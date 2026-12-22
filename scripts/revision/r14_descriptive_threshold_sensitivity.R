# Descriptive gradients under three stratification rules: 750/1,250, tertiles and p20/p80.
# Input:  data/0_1_filteredVars.RDS, outputs/acsc_descriptive_tables.xlsx
# Output: revision/analysis/descriptive_threshold_sensitivity.csv,
#         revision/tables/tab_descriptive_threshold_sensitivity.tex

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(readxl)
  library(tidyr)
  library(purrr)
})

DATA <- "data/0_1_filteredVars.RDS"
TABLE <- "outputs/acsc_descriptive_tables.xlsx"
OUT_CSV <- "revision/analysis/descriptive_threshold_sensitivity.csv"
OUT_TEX <- "revision/tables/tab_descriptive_threshold_sensitivity.tex"

d <- as.data.frame(readRDS(DATA))

# Variables of the published table
tab1 <- read_excel(TABLE, sheet = "Descriptive table (Originals)") |> as.data.frame()
vars_tab1 <- unique(tab1$variable)
num_vars <- vars_tab1[vars_tab1 %in% names(d)]
num_vars <- num_vars[sapply(d[num_vars], is.numeric)]
cat("== r14: sensibilidad de la estratificación descriptiva ==\n")
cat(
  "variables de la Tabla 1 localizadas en el dataset:",
  length(num_vars),
  "de",
  length(vars_tab1),
  "\n"
)
missing <- setdiff(vars_tab1, num_vars)
if (length(missing)) {
  cat(
    "  no numéricas / ausentes (tratadas aparte):",
    paste(missing, collapse = ", "),
    "\n"
  )
}

# Team averages over the period
prof <- d |>
  group_by(eap_anonym_cod) |>
  summarise(across(all_of(c("acsc_100mil_hab", num_vars)), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )
m <- prof$acsc_100mil_hab
cat("perfiles por EAP:", nrow(prof), "| media", round(mean(m), 1), "| DE", round(sd(m), 1), "\n\n")

rules <- list(
  published = c(750, 1250),
  tertiles  = unname(quantile(m, c(1 / 3, 2 / 3))),
  quintiles = unname(quantile(m, c(0.20, 0.80)))
)
for (r in names(rules)) {
  cuts <- rules[[r]]
  g <- cut(m, c(-Inf, cuts, Inf), labels = c("Low", "Medium", "High"))
  cat(sprintf(
    "%-10s cortes %7.1f / %7.1f  -> n = %s\n", r, cuts[1], cuts[2],
    paste(as.integer(table(g)), collapse = " / ")
  ))
}
cat("\n")

# High minus low gradient and Kruskal-Wallis test
assess <- function(cuts) {
  g <- cut(m, c(-Inf, cuts, Inf), labels = c("Low", "Medium", "High"))
  map_dfr(num_vars, function(v) {
    x <- prof[[v]]
    ok <- !is.na(x) & !is.na(g)
    if (length(unique(g[ok])) < 2 || sum(ok) < 10 || sd(x[ok]) == 0) {
      return(tibble(variable = v, gradient = NA_real_, p_value = NA_real_))
    }
    mu <- tapply(x[ok], g[ok], mean)
    tibble(
      variable = v,
      gradient = unname(mu["High"] - mu["Low"]),
      p_value = kruskal.test(x[ok], g[ok])$p.value
    )
  })
}

res <- imap_dfr(rules, ~ assess(.x) |> mutate(rule = .y)) |>
  mutate(direction = sign(gradient), significant = p_value < 0.05)

wide <- res |>
  select(variable, rule, direction, significant, p_value, gradient) |>
  pivot_wider(names_from = rule, values_from = c(direction, significant, p_value, gradient))

wide <- wide |>
  mutate(
    direction_agrees = direction_published == direction_tertiles &
      direction_published == direction_quintiles,
    significance_agrees = significant_published == significant_tertiles &
      significant_published == significant_quintiles
  )

n_tot <- sum(!is.na(wide$direction_published))
n_dir <- sum(wide$direction_agrees, na.rm = TRUE)
n_sig <- sum(wide$significance_agrees, na.rm = TRUE)
cat(sprintf(
  "Coincidencia de dirección del gradiente : %d/%d (%.1f%%)\n",
  n_dir,
  n_tot,
  100 * n_dir / n_tot
))
cat(sprintf(
  "Coincidencia de significación a 0,05    : %d/%d (%.1f%%)\n\n",
  n_sig,
  n_tot,
  100 * n_sig / n_tot
))

# The published rule gives uneven groups and has less power, so losses and gains are counted apart
for (r in c("tertiles", "quintiles")) {
  sp <- wide$significant_published
  sa <- wide[[paste0("significant_", r)]]
  keep <- sum(sp & sa, na.rm = TRUE)
  lost <- sum(sp & !sa, na.rm = TRUE)
  gain <- sum(!sp & sa, na.rm = TRUE)
  cat(sprintf(
    "%-10s : retiene %d/%d significativas | pierde %d | gana %d (no significativas que pasan a serlo)\n",
    r, keep, sum(sp, na.rm = TRUE), lost, gain
  ))
}

flips <- wide |>
  filter(!direction_agrees) |>
  left_join(distinct(tab1[, c("variable", "english_description")]), by = "variable")
cat(sprintf("\nCambios de SIGNO del gradiente: %d\n", nrow(flips)))
if (nrow(flips)) {
  print(as.data.frame(flips[, c(
    "english_description", "p_value_published",
    "gradient_published", "gradient_tertiles", "gradient_quintiles"
  )]), row.names = FALSE)
}

lost_any <- wide |>
  filter(significant_published & (!significant_tertiles | !significant_quintiles)) |>
  left_join(distinct(tab1[, c("variable", "english_description")]), by = "variable")
cat(sprintf(
  "\nSignificativas con la regla publicada que se pierden con alguna alternativa: %d\n",
  nrow(lost_any)
))
if (nrow(lost_any)) {
  print(as.data.frame(lost_any[, c(
    "english_description", "p_value_published",
    "p_value_tertiles", "p_value_quintiles"
  )]), row.names = FALSE)
}

dir.create(dirname(OUT_CSV), showWarnings = FALSE, recursive = TRUE)
write_csv(wide, OUT_CSV)

# LaTeX table
dir.create(dirname(OUT_TEX), showWarnings = FALSE, recursive = TRUE)
n_sig_pub <- sum(wide$significant_published, na.rm = TRUE)
tex <- c(
  "\\begin{table}[htbp]", "\\centering", "\\footnotesize",
  "\\caption{Sensitivity of the descriptive stratification to the choice of cut-points. Each rule",
  " partitions the 379 period-averaged team profiles into three strata. \\emph{Retained} counts the",
  " gradients significant under the published rule (Kruskal--Wallis, $p<0.05$) that remain significant;",
  " \\emph{gained} counts variables that are not significant under the published rule but become so.",
  " Because the published rule splits the sample unevenly, it has less power than the tertile rule.}",
  "\\label{tab:descriptive_threshold_sensitivity}", "\\begin{tabular}{lcccc}", "\\toprule",
  "\\textbf{Rule} & \\textbf{Cut-points} & \\textbf{Group sizes} & \\textbf{Significant gradients} & \\textbf{Retained / gained} \\\\",
  "\\midrule"
)
for (r in names(rules)) {
  cuts <- rules[[r]]
  g <- cut(m, c(-Inf, cuts, Inf), labels = c("Low", "Medium", "High"))
  lab <- c(
    published = "Published (750 / 1,250)", tertiles = "Empirical tertiles",
    quintiles = "Quintile-based (p20 / p80)"
  )[r]
  sa <- wide[[paste0("significant_", r)]]
  cmp <- if (r == "published") {
    "---"
  } else {
    sprintf(
      "%d of %d / %d", sum(wide$significant_published & sa, na.rm = TRUE), n_sig_pub,
      sum(!wide$significant_published & sa, na.rm = TRUE)
    )
  }
  tex <- c(tex, sprintf(
    "%s & %s & %s & %d of %d & %s \\\\", lab,
    paste(format(round(cuts), big.mark = ","), collapse = " / "),
    paste(as.integer(table(g)), collapse = " / "),
    sum(sa, na.rm = TRUE), n_tot, cmp
  ))
}
tex <- c(tex, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(tex, OUT_TEX)
cat("\nEscrito:", OUT_CSV, "y", OUT_TEX, "\n")

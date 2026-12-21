# Missingness filter.
# Drops covariates missing in more than 50% of rows in every study year, or in more
# than 45% of rows in more than four of the six years (142 variables), plus one
# descriptor excluded manually.
# Input:  data/input_0_0_data.RDS
# Output: data/0_1_filteredVars.RDS, data/0_1_droppedVars.csv

library(tidyverse)
data <- readRDS("data/input_0_0_data.RDS")

# Percentage missing by variable and year

pct_missing_long <- data %>%
  group_by(year) %>%
  summarise(
    across(
      everything(),
      ~ mean(is.na(.x)) * 100,
      .names = "{.col}"
    ),
    .groups = "drop"
  ) %>%
  pivot_longer(
    -year,
    names_to  = "variable",
    values_to = "pct_missing"
  ) %>%
  arrange(year, desc(pct_missing))

print(pct_missing_long)

pct_missing_wide <- pct_missing_long %>%
  pivot_wider(
    names_from  = year,
    values_from = pct_missing
  ) %>%
  arrange(variable)

year_cols <- setdiff(names(pct_missing_wide), "variable")

pct_missing_wide <- pct_missing_wide %>%
  mutate(
    # Exclusion rule
    variable1 = if_all(all_of(year_cols), ~ .x > 50),
    variable2 = rowSums(across(all_of(year_cols), ~ .x > 45)) > 4
  )

print(pct_missing_wide)

vars_to_drop <- pct_missing_wide %>%
  filter(variable1 | variable2) %>%
  pull(variable)

vars_to_drop <- c(vars_to_drop, "caract_eap_pobtip")  # type of population served, excluded manually

data_clean <- data %>%
  select(-all_of(vars_to_drop))

write.csv(vars_to_drop, "data/0_1_droppedVars.csv", row.names = FALSE)

cat("Variables eliminadas:", length(vars_to_drop), "\n")
cat("Variables restantes :", ncol(data_clean),   "\n")

cat_vars <- names(data_clean)[sapply(data_clean, function(x) is.factor(x) | is.character(x))]
cat_vars

data_clean <- data_clean %>%
  mutate(tipprof_acc2d = as.numeric(tipprof_acc2d))

saveRDS(data_clean, "data/0_1_filteredVars.RDS")

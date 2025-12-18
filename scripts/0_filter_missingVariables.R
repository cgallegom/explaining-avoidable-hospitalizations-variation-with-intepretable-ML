library(tidyverse)
data <- readRDS("data/input_0_0_data.RDS")

################ VARIABLE FILTERING ##########################################


data2 <- data %>%                       # your data frame
  group_by(year) %>%                    # 'year' is the grouping key
  summarise(
    across(                             # covers ALL non-group columns
      .fns  = ~ mean(is.na(.x)) * 100,  # % of missings
      .names = "{.col}"
    ),
    .groups = "drop"                    # remove grouping at end
  ) %>% 
  pivot_longer(
    -year,                              # now: 'year' exists as a column
    names_to  = "variable",
    values_to = "pct_missing"
  ) %>% 
  arrange(year, desc(pct_missing))      # final order

print(data2)



data_wide <- data2 %>%                # your long data frame
  pivot_wider(
    names_from  = year,               # years become columns
    values_from = pct_missing         # values fill the matrix
  ) %>% 
  arrange(variable)                   # optional: alphabetical order of rows

print(data_wide)


data_wide <- data2 %>%                                     # (year, variable, pct_missing)
  pivot_wider(
    names_from  = year,                                    # years → columns
    values_from = pct_missing
  ) %>% 
  mutate(
    ## ---- NEW LOGICAL COLUMNS ------------------------------------------
    variable1 = if_all(-variable,  ~ .x > 50),             # >50 % in ALL years
    variable2 = rowSums(across(-variable, ~ .x > 45)) > 4# >45 % in >4 years
    )

print(data_wide)



#### EXPORT


### Remove variables

## 1. Vector with names to discard ------------------------------
vars_to_drop <- data_wide %>% 
  filter(variable1 | variable2) %>%   # any TRUE
  pull(variable)                                  # extract names

vars_to_drop <- c(vars_to_drop, "caract_eap_pobtip")  # add population type variable

## 2. Remove columns from original -----------------------------------
data_clean <- data %>% 
  select(-all_of(vars_to_drop))                   # discard in bulk

# Save csv with names of removed variables
write.csv(vars_to_drop, "data/0_1_droppedVars.csv", row.names = FALSE)

## (Optional) Check result
cat("Removed variables:", length(vars_to_drop), "\n")
cat("Remaining variables :", ncol(data_clean),   "\n")

# Detect categorical variables
# Categorical variables (factor or character)
cat_vars <- names(data_clean)[sapply(data, function(x) is.factor(x) | is.character(x))]
cat_vars

data_clean <- data_clean %>%
  mutate(tipprof_acc2d = as.numeric(tipprof_acc2d))

saveRDS(data_clean, "data/0_1_filteredVars.RDS") ### Data without EAP names


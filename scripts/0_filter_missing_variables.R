# 0_filter_missing_variables.R - missingness filter.
# Drops covariates missing in more than 50% of rows in every study year, or in more
# than 45% of rows in more than four of the six years.
# Input:   data/input_0_0_data.RDS
# Outputs: data/0_1_filteredVars.RDS, data/0_1_droppedVars.csv


library(tidyverse)
data <- readRDS("data/input_0_0_data.RDS")

################ FILTRADO DE VARIABLES ##########################################


pct_missing_long <- data %>%             # analysis data frame
  group_by(year) %>%                     # 'year' es la clave de grupo
  summarise(
    across(
      everything(),                      # todas las columnas no-grupo
      ~ mean(is.na(.x)) * 100,           # % de missings
      .names = "{.col}"
    ),
    .groups = "drop"                     # quita el agrupamiento al terminar
  ) %>%
  pivot_longer(
    -year,                               # 'year' existe como columna
    names_to  = "variable",
    values_to = "pct_missing"
  ) %>%
  arrange(year, desc(pct_missing))       # orden final

print(pct_missing_long)


pct_missing_wide <- pct_missing_long %>%   # (year, variable, pct_missing)
  pivot_wider(
    names_from  = year,                    # años -> columnas
    values_from = pct_missing
  ) %>%
  arrange(variable)                        # orden alfabético de filas

year_cols <- setdiff(names(pct_missing_wide), "variable")

pct_missing_wide <- pct_missing_wide %>%
  mutate(
    ## ---- COLUMNAS LÓGICAS DE LOS DOS CRITERIOS ----------------------------
    variable1 = if_all(all_of(year_cols), ~ .x > 50),                # >50 % en TODOS los años
    variable2 = rowSums(across(all_of(year_cols), ~ .x > 45)) > 4    # >45 % en >4 años
  )

print(pct_missing_wide)



#### EXPORTAR


### Eliminem les variables

## 1. Vector con los nombres a descartar ------------------------------
vars_to_drop <- pct_missing_wide %>%
  filter(variable1 | variable2) %>%  # cualquiera TRUE
  pull(variable)                                  # extrae nombres

vars_to_drop <- c(vars_to_drop, "caract_eap_pobtip")  # s'afegeix la variable de tipus població

## 2. Elimina columnas del original -----------------------------------
data_clean <- data %>%
  select(-all_of(vars_to_drop))                   # descarta en bloque

# Guardem csv dels noms de les variables eliminades
write.csv(vars_to_drop, "data/0_1_droppedVars.csv", row.names = FALSE)

## Comprobación del resultado
cat("Variables eliminadas:", length(vars_to_drop), "\n")
cat("Variables restantes :", ncol(data_clean),   "\n")

# Variables categóricas (factor o character) que quedan tras el filtro
cat_vars <- names(data_clean)[sapply(data_clean, function(x) is.factor(x) | is.character(x))]
cat_vars

data_clean <- data_clean %>%
  mutate(tipprof_acc2d = as.numeric(tipprof_acc2d))

saveRDS(data_clean, "data/0_1_filteredVars.RDS") ### Dades sense noms EAP

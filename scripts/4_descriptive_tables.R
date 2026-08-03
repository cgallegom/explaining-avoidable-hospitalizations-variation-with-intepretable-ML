# 4_descriptive_tables.R - descriptive statistics and composite indices.
# Builds the descriptive table of ACSC groups reported as Table 1, derives the PCA
# based composite indices, and exports the covariate correlation plots.
# Input:   data/0_1_filteredVars.RDS
# Outputs: outputs/acsc_descriptive_tables.xlsx, correlation plots

library(readxl)
library(tidyverse)
library(writexl)
library(corrplot)
library(ggcorrplot)

# Load analysis dataset ----------------------------------------------------
data <- readRDS("data/0_1_filteredVars.RDS")

variable_analysis <- read_excel("variable_analysis.xlsx") %>%
  mutate(
    variable_group = case_when(
      variable_group %in% c("Accessibility indicators", "Longitudinality indicators") ~ "Quality indicators",
      variable_group %in% c("Referrals") ~ "Service utilization",
      TRUE ~ variable_group
    ),
    variable_group_standard = stringr::str_to_lower(variable_group)
  )

available_variables <- intersect(variable_analysis$cleaned_name, colnames(data))

variable_analysis_filtered <- variable_analysis %>%
  filter(cleaned_name %in% available_variables)

# Helper definitions -------------------------------------------------------
excluded_groups <- stringr::str_to_lower(c("ownership", "ACSC outcomes", "Administrative/Geographic"))

pca_group_definitions <- variable_analysis_filtered %>%
  filter(!variable_group_standard %in% excluded_groups) %>%
  group_by(variable_group) %>%
  summarise(variables = list(unique(cleaned_name)), .groups = "drop")

make_index_name <- function(group_name) {
  group_name %>%
    stringr::str_to_lower() %>%
    stringr::str_replace_all("[^a-z0-9]+", "_") %>%
    stringr::str_replace_all("^_|_$", "") %>%
    paste0("index_", .)
}

# Build PCA indices --------------------------------------------------------
pca_outputs <- purrr::pmap(
  pca_group_definitions,
  function(variable_group, variables) {
    group_data <- data %>%
      select(eap_anonym_cod, year, all_of(variables))

    group_converted <- group_data %>%
      mutate(across(
        all_of(variables),
        ~{
          if (is.numeric(.x)) {
            .x
          } else {
            suppressWarnings(coerced <- as.numeric(as.character(.x)))
            if (all(is.na(coerced) == is.na(.x))) coerced else .x
          }
        }
      ))

    numeric_variables <- variables[
      purrr::map_lgl(variables, ~is.numeric(group_converted[[.x]]))
    ]

    non_numeric_variables <- setdiff(variables, numeric_variables)

    if (length(non_numeric_variables) > 0) {
      message(paste(
        "Excluded non-numeric variables from", variable_group, ":",
        paste(non_numeric_variables, collapse = ", ")
      ))
    }

    index_base <- make_index_name(variable_group)

    if (length(numeric_variables) == 0) {
      component_names <- paste0(index_base, "_pc1")

      scores_tbl <- group_converted %>%
        select(eap_anonym_cod, year) %>%
        mutate(!!component_names := NA_real_)

      variance_tbl <- tibble(
        variable_group = variable_group,
        index_name = component_names,
        component_number = 1L,
        n_variables = length(variables),
        n_variables_used = 0L,
        variance_explained = NA_real_,
        variance_explained_percent = NA_real_,
        cumulative_variance = NA_real_,
        cumulative_variance_percent = NA_real_
      )

      return(list(
        group_name = variable_group,
        component_names = component_names,
        variables = variables,
        scores = scores_tbl,
        variance = variance_tbl,
        n_components = length(component_names)
      ))
    }

    # Median imputation keeps all rows while avoiding shifts caused by outliers.
    median_values <- purrr::map_dbl(numeric_variables, ~median(group_converted[[.x]], na.rm = TRUE))
    names(median_values) <- numeric_variables

    group_imputed <- group_converted %>%
      mutate(across(all_of(numeric_variables), ~replace_na(.x, median_values[cur_column()])))

    variables_used <- numeric_variables
    zero_var_vars <- variables_used[purrr::map_lgl(variables_used, ~sd(group_imputed[[.x]], na.rm = TRUE) == 0)]

    if (length(zero_var_vars) > 0) {
      message(paste("Removed zero-variance variables from", variable_group, ":", paste(zero_var_vars, collapse = ", ")))
      variables_used <- setdiff(variables_used, zero_var_vars)
      group_imputed <- group_imputed %>%
        select(-all_of(zero_var_vars))
    }

    if (length(variables_used) == 0) {
      component_names <- paste0(index_base, "_pc1")

      scores_tbl <- group_imputed %>%
        select(eap_anonym_cod, year) %>%
        mutate(!!component_names := NA_real_)

      variance_tbl <- tibble(
        variable_group = variable_group,
        index_name = component_names,
        component_number = 1L,
        n_variables = length(variables),
        n_variables_used = 0L,
        variance_explained = NA_real_,
        variance_explained_percent = NA_real_,
        cumulative_variance = NA_real_,
        cumulative_variance_percent = NA_real_
      )

      return(list(
        group_name = variable_group,
        component_names = component_names,
        variables = variables,
        scores = scores_tbl,
        variance = variance_tbl,
        n_components = length(component_names)
      ))
    }

    numeric_matrix <- as.matrix(group_imputed %>% select(all_of(variables_used)))

    # PCA with centering and scaling to place all indicators on the same scale.
    pca_model <- prcomp(numeric_matrix, center = TRUE, scale. = TRUE)

    importance_tbl <- summary(pca_model)$importance
    variance_vector <- as.numeric(importance_tbl["Proportion of Variance", ])
    cumulative_vector <- as.numeric(importance_tbl["Cumulative Proportion", ])
    total_components <- length(variance_vector)

    components_to_keep <- which(cumulative_vector >= 0.70)[1]
    if (is.na(components_to_keep)) {
      components_to_keep <- total_components
    }

    component_indices <- seq_len(components_to_keep)
    component_names <- paste0(index_base, "_pc", component_indices)

    scores_matrix <- as.matrix(pca_model$x[, component_indices, drop = FALSE])

    scores_tbl <- group_imputed %>%
      select(eap_anonym_cod, year)

    if (components_to_keep == 1) {
      scores_tbl[[component_names[1]]] <- as.numeric(scores_matrix[, 1])
    } else {
      for (i in seq_along(component_indices)) {
        scores_tbl[[component_names[i]]] <- as.numeric(scores_matrix[, i])
      }
    }

    variance_tbl <- tibble(
      variable_group = variable_group,
      index_name = component_names,
      component_number = component_indices,
      n_variables = length(variables),
      n_variables_used = length(variables_used),
      variance_explained = variance_vector[component_indices],
      variance_explained_percent = variance_vector[component_indices] * 100,
      cumulative_variance = cumulative_vector[component_indices],
      cumulative_variance_percent = cumulative_vector[component_indices] * 100
    )

    list(
      group_name = variable_group,
      component_names = component_names,
      variables = variables,
      scores = scores_tbl,
      variance = variance_tbl,
      n_components = length(component_names)
    )
  }
)

index_data <- data %>%
  distinct(eap_anonym_cod, year)

for (output in pca_outputs) {
  index_data <- index_data %>%
    left_join(output$scores, by = c("eap_anonym_cod", "year"))
}

index_columns <- setdiff(colnames(index_data), c("eap_anonym_cod", "year"))

index_metadata <- purrr::map_dfr(
  pca_outputs,
  ~{
    component_names <- .x$component_names
    if (length(component_names) == 0) {
      tibble(
        variable = character(),
        variable_group = character()
      )
    } else {
      tibble(
        variable = component_names,
        variable_group = paste0(
          "Index - ",
          .x$group_name,
          " (PC",
          seq_along(component_names),
          ")"
        )
      )
    }
  }
) %>%
  distinct()

pca_variance_summary <- purrr::map_dfr(pca_outputs, "variance") %>%
  arrange(desc(variance_explained_percent))

data_augmented <- data %>%
  left_join(index_data, by = c("eap_anonym_cod", "year"))

# ACSC thresholds ----------------------------------------------------------
low_threshold <- 750
high_threshold <- 1250

# Per-EAP transition metrics, computed before collapsing the panel
acsc_transition_summary <- data_augmented %>%
  arrange(eap_anonym_cod, year) %>%
  mutate(
    acsc_level_yearly = case_when(
      is.na(acsc_100mil_hab) ~ NA_character_,
      acsc_100mil_hab < low_threshold ~ "Low",
      acsc_100mil_hab >= low_threshold & acsc_100mil_hab <= high_threshold ~ "Medium",
      acsc_100mil_hab > high_threshold ~ "High"
    ),
    acsc_level_yearly = factor(acsc_level_yearly, levels = c("Low", "Medium", "High"))
  ) %>%
  group_by(eap_anonym_cod) %>%
  summarise(
    n_years = sum(!is.na(acsc_level_yearly)),
    n_levels = n_distinct(acsc_level_yearly, na.rm = TRUE),
    transitions = sum(
      !is.na(acsc_level_yearly) &
        !is.na(dplyr::lag(acsc_level_yearly)) &
        acsc_level_yearly != dplyr::lag(acsc_level_yearly)
    ),
    first_year = suppressWarnings(min(year, na.rm = TRUE)),
    last_year = suppressWarnings(max(year, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    has_transition = transitions > 0,
    stability_category = case_when(
      n_levels == 1 ~ "Stable",
      transitions <= 1 ~ "Low mobility",
      transitions >= 2 ~ "High mobility"
    )
  )

# Collapse to EAP level: mean of the numeric variables
numeric_vars_to_collapse <- data_augmented %>%
  select(where(is.numeric), -year) %>%
  colnames()

categorical_vars_to_keep <- c("grup_eap", "caract_eap_eaptipus", "caract_eap_eaptipus2", "caract_eap_eapaga")
categorical_vars_available <- intersect(categorical_vars_to_keep, colnames(data_augmented))

data_by_eap <- data_augmented %>%
  group_by(eap_anonym_cod) %>%
  summarise(
    across(
      all_of(numeric_vars_to_collapse),
      ~ mean(.x, na.rm = TRUE),
      .names = "{.col}"
    ),
    # Categorical: use mode (most frequent) or last available value
    across(
      all_of(categorical_vars_available),
      ~ {
        non_na <- .x[!is.na(.x)]
        if (length(non_na) == 0) return(NA_character_)
        names(sort(table(non_na), decreasing = TRUE))[1]
      },
      .names = "{.col}"
    ),
    .groups = "drop"
  ) %>%
  mutate(
    # Convert caract_eap_eaptipus2 to Rural/Urban
    caract_eap_eaptipus2 = case_when(
      is.na(caract_eap_eaptipus2) ~ NA_character_,
      str_detect(caract_eap_eaptipus2, "R$") ~ "Rural",
      TRUE ~ "Urban"
    )
  )

# ACSC level assigned from the EAP mean of acsc_100mil_hab
data_by_eap <- data_by_eap %>%
  mutate(
    acsc_level = case_when(
      is.na(acsc_100mil_hab) ~ NA_character_,
      acsc_100mil_hab < low_threshold ~ "Low",
      acsc_100mil_hab >= low_threshold & acsc_100mil_hab <= high_threshold ~ "Medium",
      acsc_100mil_hab > high_threshold ~ "High"
    ),
    acsc_level = factor(acsc_level, levels = c("Low", "Medium", "High"))
  )

# Mobility indicators and transition rates
acsc_transition_directions <- data_augmented %>%
  arrange(eap_anonym_cod, year) %>%
  mutate(
    acsc_level_yearly = case_when(
      is.na(acsc_100mil_hab) ~ NA_character_,
      acsc_100mil_hab < low_threshold ~ "Low",
      acsc_100mil_hab >= low_threshold & acsc_100mil_hab <= high_threshold ~ "Medium",
      acsc_100mil_hab > high_threshold ~ "High"
    ),
    acsc_level_yearly = factor(acsc_level_yearly, levels = c("Low", "Medium", "High"))
  ) %>%
  group_by(eap_anonym_cod) %>%
  mutate(
    prev_level = dplyr::lag(acsc_level_yearly),
    transition_up = case_when(
      is.na(acsc_level_yearly) | is.na(prev_level) ~ NA,
      as.numeric(acsc_level_yearly) > as.numeric(prev_level) ~ 1,
      TRUE ~ 0
    ),
    transition_down = case_when(
      is.na(acsc_level_yearly) | is.na(prev_level) ~ NA,
      as.numeric(acsc_level_yearly) < as.numeric(prev_level) ~ 1,
      TRUE ~ 0
    )
  ) %>%
  summarise(
    transition_up_rate = mean(transition_up, na.rm = TRUE),
    transition_down_rate = mean(transition_down, na.rm = TRUE),
    .groups = "drop"
  )

data_by_eap <- data_by_eap %>%
  left_join(
    acsc_transition_summary %>%
      select(eap_anonym_cod, n_levels, transitions, has_transition, stability_category),
    by = "eap_anonym_cod"
  ) %>%
  left_join(acsc_transition_directions, by = "eap_anonym_cod")

# Threshold metadata reported alongside the tables
acsc_thresholds <- tibble(
  threshold_label = c("Low/Medium cutoff", "Medium/High cutoff"),
  threshold_value = c(low_threshold, high_threshold)
)

# Yearly transition diagnostics, computed on the uncollapsed panel
acsc_transition_longitudinal <- data_augmented %>%
  arrange(eap_anonym_cod, year) %>%
  mutate(
    acsc_level_yearly = case_when(
      is.na(acsc_100mil_hab) ~ NA_character_,
      acsc_100mil_hab < low_threshold ~ "Low",
      acsc_100mil_hab >= low_threshold & acsc_100mil_hab <= high_threshold ~ "Medium",
      acsc_100mil_hab > high_threshold ~ "High"
    ),
    acsc_level_yearly = factor(acsc_level_yearly, levels = c("Low", "Medium", "High"))
  ) %>%
  group_by(eap_anonym_cod) %>%
  mutate(
    prev_level = dplyr::lag(acsc_level_yearly),
    prev_year = dplyr::lag(year),
    eligible_transition = !is.na(acsc_level_yearly) &
      !is.na(prev_level) &
      !is.na(prev_year) &
      year == prev_year + 1,
    transition_flag = eligible_transition & acsc_level_yearly != prev_level
  ) %>%
  ungroup()

acsc_transition_yearly <- acsc_transition_longitudinal %>%
  filter(eligible_transition) %>%
  group_by(year) %>%
  summarise(
    eaps_observed = n(),
    eaps_transition = sum(transition_flag, na.rm = TRUE),
    pct_transition = if_else(eaps_observed > 0, (eaps_transition / eaps_observed) * 100, NA_real_),
    .groups = "drop"
  ) %>%
  arrange(year)

acsc_transition_overview <- acsc_transition_yearly %>%
  summarise(
    mean_pct_transition = mean(pct_transition, na.rm = TRUE),
    median_pct_transition = median(pct_transition, na.rm = TRUE),
    min_pct_transition = suppressWarnings(min(pct_transition, na.rm = TRUE)),
    max_pct_transition = suppressWarnings(max(pct_transition, na.rm = TRUE))
  ) %>%
  mutate(across(everything(), ~ifelse(is.infinite(.), NA_real_, .)))

acsc_transition_counts <- acsc_transition_summary %>%
  count(n_levels, has_transition, name = "n_eaps") %>%
  arrange(desc(n_levels), desc(has_transition))

# Calculate transition rates by ACSC level and year
acsc_transition_by_level_year <- data_augmented %>%
  arrange(eap_anonym_cod, year) %>%
  mutate(
    acsc_level_yearly = case_when(
      is.na(acsc_100mil_hab) ~ NA_character_,
      acsc_100mil_hab < low_threshold ~ "Low",
      acsc_100mil_hab >= low_threshold & acsc_100mil_hab <= high_threshold ~ "Medium",
      acsc_100mil_hab > high_threshold ~ "High"
    ),
    acsc_level_yearly = factor(acsc_level_yearly, levels = c("Low", "Medium", "High"))
  ) %>%
  group_by(eap_anonym_cod) %>%
  mutate(
    prev_level = dplyr::lag(acsc_level_yearly),
    prev_year = dplyr::lag(year),
    eligible_transition = !is.na(acsc_level_yearly) & 
      !is.na(prev_level) & 
      !is.na(prev_year) & 
      year == prev_year + 1,
    transition_up = case_when(
      !eligible_transition ~ NA,
      as.numeric(acsc_level_yearly) > as.numeric(prev_level) ~ 1,
      TRUE ~ 0
    ),
    transition_down = case_when(
      !eligible_transition ~ NA,
      as.numeric(acsc_level_yearly) < as.numeric(prev_level) ~ 1,
      TRUE ~ 0
    ),
    transition_same = case_when(
      !eligible_transition ~ NA,
      acsc_level_yearly == prev_level ~ 1,
      TRUE ~ 0
    )
  ) %>%
  ungroup() %>%
  filter(eligible_transition) %>%
  group_by(year, prev_level) %>%
  summarise(
    n_eaps_origin = n(),
    n_transitions_up = sum(transition_up, na.rm = TRUE),
    n_transitions_down = sum(transition_down, na.rm = TRUE),
    n_transitions_same = sum(transition_same, na.rm = TRUE),
    rate_transition_up = if_else(n_eaps_origin > 0, 
                                  (n_transitions_up / n_eaps_origin) * 100, 
                                  NA_real_),
    rate_transition_down = if_else(n_eaps_origin > 0, 
                                    (n_transitions_down / n_eaps_origin) * 100, 
                                    NA_real_),
    rate_transition_same = if_else(n_eaps_origin > 0, 
                                    (n_transitions_same / n_eaps_origin) * 100, 
                                    NA_real_),
    .groups = "drop"
  ) %>%
  rename(origin_level = prev_level) %>%
  arrange(year, origin_level)

# Descriptive table (now EAP-level) ----------------------------------------
descriptive_group_codes <- stringr::str_to_lower(c("ownership", "ACSC outcomes", "Administrative/Geographic"))

descriptive_variables <- variable_analysis_filtered %>%
  filter(variable_group_standard %in% descriptive_group_codes) %>%
  pull(cleaned_name) %>%
  unique()

# Include mobility indicators in summary
summary_vars <- unique(c(index_columns, descriptive_variables, "n_levels", "transitions", "transition_up_rate", "transition_down_rate"))

missing_summary_vars <- setdiff(summary_vars, colnames(data_by_eap))
if (length(missing_summary_vars) > 0) {
  warning(paste(
    "The following variables were not found in data_by_eap and will be skipped:",
    paste(missing_summary_vars, collapse = ", ")
  ))
  summary_vars <- setdiff(summary_vars, missing_summary_vars)
}

non_numeric_summary_vars <- summary_vars[!purrr::map_lgl(summary_vars, ~is.numeric(data_by_eap[[.x]]))]
if (length(non_numeric_summary_vars) > 0) {
  warning(paste(
    "The following variables are non-numeric and will be skipped:",
    paste(non_numeric_summary_vars, collapse = ", ")
  ))
  summary_vars <- setdiff(summary_vars, non_numeric_summary_vars)
}

variable_metadata <- variable_analysis_filtered %>%
  filter(cleaned_name %in% summary_vars) %>%
  select(variable = cleaned_name, variable_group) %>%
  distinct()

# Add metadata for mobility indicators
mobility_metadata <- tibble(
  variable = c("n_levels", "transitions", "transition_up_rate", "transition_down_rate"),
  variable_group = "Mobility indicators"
)

variable_metadata <- bind_rows(
  variable_metadata,
  index_metadata %>% filter(!variable %in% variable_metadata$variable),
  mobility_metadata
) %>%
  distinct()

descriptive_long <- data_by_eap %>%
  select(acsc_level, all_of(summary_vars)) %>%
  pivot_longer(
    cols = -acsc_level,
    names_to = "variable",
    values_to = "value"
  )

summary_stats <- descriptive_long %>%
  group_by(variable, acsc_level) %>%
  summarise(
    n = sum(!is.na(value)),
    median = if (sum(!is.na(value)) > 0) median(value, na.rm = TRUE) else NA_real_,
    sd = if (sum(!is.na(value)) > 1) sd(value, na.rm = TRUE) else NA_real_,
    .groups = "drop"
  )

formatted_summary <- summary_stats %>%
  pivot_wider(
    names_from = acsc_level,
    values_from = c(n, median, sd),
    names_glue = "{acsc_level}_{.value}",
    values_fill = list(n = NA_integer_, median = NA_real_, sd = NA_real_)
  ) %>%
  rename_with(~stringr::str_replace(.x, "_n$", "_N")) %>%
  rename_with(~stringr::str_replace(.x, "_median$", "_Median")) %>%
  rename_with(~stringr::str_replace(.x, "_sd$", "_SD"))

group_levels <- levels(data_by_eap$acsc_level)
stat_suffixes <- c("N", "Median", "SD")
desired_group_columns <- purrr::map(group_levels, ~paste0(.x, "_", stat_suffixes)) %>%
  unlist(use.names = FALSE)

for (col in desired_group_columns) {
  if (!col %in% colnames(formatted_summary)) {
    if (stringr::str_ends(col, "_N")) {
      formatted_summary[[col]] <- NA_integer_
    } else {
      formatted_summary[[col]] <- NA_real_
    }
  }
}

formatted_summary <- formatted_summary %>%
  mutate(
    across(matches("_N$"), ~as.integer(.)),
    across(matches("_Median$|_SD$"), ~round(., 2))
  )

group_tests <- descriptive_long %>%
  group_by(variable) %>%
  summarise(
    test_p_value = {
      valid_rows <- !is.na(value) & !is.na(acsc_level)
      levels_present <- n_distinct(acsc_level[valid_rows])
      if (sum(valid_rows) == 0 || levels_present <= 1) {
        NA_real_
      } else {
        tryCatch(
          kruskal.test(value[valid_rows], as.factor(acsc_level[valid_rows]))$p.value,
          error = function(e) NA_real_
        )
      }
    },
    .groups = "drop"
  )

descriptive_table <- formatted_summary %>%
  left_join(group_tests, by = "variable") %>%
  left_join(variable_metadata, by = "variable") %>%
  mutate(
    test_method = ifelse(is.na(test_p_value), NA_character_, "Kruskal-Wallis"),
    test_p_value = ifelse(is.na(test_p_value), NA_real_, round(test_p_value, 4))
  ) %>%
  relocate(variable_group, variable) %>%
  select(variable_group, variable, test_method, test_p_value, all_of(desired_group_columns)) %>%
  arrange(variable_group, variable)

# Descriptive table for original variables (EAP-level) ---------------------
original_vars_list <- c(
  "gma_mitjana_gma", "facilitat_pel_dia_de_visita",
  "pacients_polimedicats_amb_mes_de_10_principis_actius", 
  "tipprof_acc2d",
  "tipprof_acc3d", "tipprof_acc5d",
  "tipprof1_acc3d", "tipprof4_acc3d",
  "long0001", "long0001a", "long0001b",
  "ciap_ncasos_actius_a97", "gma_mitjana_gma10", "grup_eap", "tit_des",
  "pob_pobassat", "pob_pobatpond", "assigned_pop", "despesa_contractacio",
  "despesa_farmaceutica_publica", "despeses_real_total_agpersonal",
  "plantilla_agdadm", "n_centres", "eqpf_farmind", "receptes_per_persona",
  "satisfaccio", "tracte_personal_del_taulell", "satisfaccio_satusu",
  "satisfaccio_satusu101", "satisfaccio_satusu21", "satisfaccio_satusu22",
  "satisfaccio_satusu23", "derivacions_derivacio", "agendes_agend01",
  "agendes_agend02", "agendes_agend03", "agendes_agend09",
  "visites_a_latencio_primaria_domiciliaria",
  "visites_a_latencio_primaria_en_el_centre",
  "visites_a_latencio_primaria_telefonica",
  "visites_ecap_vismf",
  "visites_ecap_visinf",
  "visites_ecap_vists",
  "centraletes_centlf01",
  "centraletes_centlf03",
  "caract_eap_eaptipus",
  "caract_eap_eaptipus2",
  "utilitzacio_de_la_meva_salut_usuaris",
  "utilitzacio_de_le_consulta_professionals",
  "utilitzacio_de_le_consulta_usuaris", "caract_eap_indaquas",
  "caract_eap_medea",  
  "caract_eap_pobtip",
  "transitions",
  "transition_up_rate",
  "transition_down_rate"
)

original_vars_cleaned <- variable_analysis %>%
  filter(cleaned_name %in% original_vars_list) %>%
  pull(cleaned_name)

original_vars_available <- intersect(original_vars_cleaned, colnames(data_by_eap))

non_numeric_original_vars <- original_vars_available[!purrr::map_lgl(original_vars_available, ~is.numeric(data_by_eap[[.x]]))]
if (length(non_numeric_original_vars) > 0) {
  warning(paste(
    "The following original variables are non-numeric and will be skipped:",
    paste(non_numeric_original_vars, collapse = ", ")
  ))
  original_vars_available <- setdiff(original_vars_available, non_numeric_original_vars)
}

original_vars_long <- data_by_eap %>%
  select(acsc_level, all_of(original_vars_available)) %>%
  pivot_longer(
    cols = -acsc_level,
    names_to = "variable",
    values_to = "value"
  )

original_group_tests <- original_vars_long %>%
  group_by(variable) %>%
  summarise(
    test_p_value = {
      valid_rows <- !is.na(value) & !is.na(acsc_level)
      levels_present <- n_distinct(acsc_level[valid_rows])
      if (sum(valid_rows) == 0 || levels_present <= 1) {
        NA_real_
      } else {
        tryCatch(
          kruskal.test(value[valid_rows], as.factor(acsc_level[valid_rows]))$p.value,
          error = function(e) NA_real_
        )
      }
    },
    .groups = "drop"
  )

original_vars_summary_stats <- original_vars_long %>%
  group_by(variable, acsc_level) %>%
  summarise(
    n = sum(!is.na(value)),
    mean = if (n == 0) NA_real_ else mean(value, na.rm = TRUE),
    sd = if (n <= 1) NA_real_ else sd(value, na.rm = TRUE),
    median = if (n == 0) NA_real_ else median(value, na.rm = TRUE),
    q1 = if (n == 0) NA_real_ else quantile(value, 0.25, na.rm = TRUE, type = 2),
    q3 = if (n == 0) NA_real_ else quantile(value, 0.75, na.rm = TRUE, type = 2),
    .groups = "drop"
  ) %>%
  mutate(
    iqr = if_else(is.na(q1) | is.na(q3), NA_real_, q3 - q1)
  ) %>%
  select(variable, acsc_level, n, mean, sd, median, iqr)

original_vars_formatted_summary <- original_vars_summary_stats %>%
  mutate(
    group_summary = case_when(
      is.na(mean) ~ NA_character_,
      TRUE ~ sprintf("%.2f (%.2f), %.2f", 
                     ifelse(is.na(mean), NA_real_, mean),
                     ifelse(is.na(sd), NA_real_, sd),
                     ifelse(is.na(median), NA_real_, median))
    )
  ) %>%
  select(variable, acsc_level, n, group_summary)

# Calculate max N per ACSC level for column headers
max_n_by_level <- original_vars_formatted_summary %>%
  group_by(acsc_level) %>%
  summarise(max_n = max(n, na.rm = TRUE), .groups = "drop")

original_vars_descriptive_table <- original_vars_formatted_summary %>%
  pivot_wider(
    names_from = acsc_level,
    values_from = c(n, group_summary),
    names_glue = "{acsc_level}_{.value}"
  ) %>%
  mutate(
    across(matches("_n$"), ~as.integer(.x))
  ) %>%
  select(variable, Low_group_summary, Medium_group_summary, High_group_summary) %>%
  left_join(
    variable_analysis %>% select(variable = cleaned_name, variable_group, english_description),
    by = "variable"
  ) %>%
  left_join(original_group_tests, by = "variable") %>%
  mutate(
    Test = ifelse(is.na(test_p_value), NA_character_, "Kruskal-Wallis"),
    `p-value` = ifelse(is.na(test_p_value), NA_real_, round(test_p_value, 4))
  ) %>%
  select(variable_group, variable, english_description, 
         Low = Low_group_summary, Medium = Medium_group_summary, High = High_group_summary, 
         Test, `p-value`) %>%
  arrange(variable_group, variable)

# Add categorical originals: grup_eap, etc (EAP-level) ---------------------
categorical_original_vars <- intersect(non_numeric_original_vars, c("grup_eap", "caract_eap_eaptipus", "caract_eap_eaptipus2", "caract_eap_eapaga"))

if (length(categorical_original_vars) > 0) {
  cat_long <- data_by_eap %>%
    select(acsc_level, all_of(categorical_original_vars)) %>%
    mutate(across(all_of(categorical_original_vars), ~ as.character(.x))) %>%
    pivot_longer(
      cols = -acsc_level,
      names_to = "variable_base",
      values_to = "category"
    )

  cat_counts <- cat_long %>%
    filter(!is.na(category)) %>%
    group_by(variable_base, acsc_level, category) %>%
    summarise(n = n(), .groups = "drop")

  # Calculate percentages
  cat_totals <- cat_long %>%
    filter(!is.na(category)) %>%
    group_by(variable_base, acsc_level) %>%
    summarise(total = n(), .groups = "drop")

  cat_counts <- cat_counts %>%
    left_join(cat_totals, by = c("variable_base", "acsc_level")) %>%
    mutate(pct = (n / total) * 100)

  cat_formatted <- cat_counts %>%
    mutate(
      variable = paste0(variable_base, ": ", as.character(category)),
      group_summary = sprintf("%d (%.1f%%)", n, pct)
    ) %>%
    select(variable_base, variable, acsc_level, group_summary)

  # Chi-square tests for categorical variables
  cat_tests <- cat_long %>%
    filter(!is.na(category) & !is.na(acsc_level)) %>%
    group_by(variable_base) %>%
    summarise(
      test_p_value = {
        contingency_table <- table(category, acsc_level)
        if (any(dim(contingency_table) < 2)) {
          NA_real_
        } else {
          tryCatch(
            chisq.test(contingency_table)$p.value,
            error = function(e) NA_real_
          )
        }
      },
      test_method = ifelse(is.na(test_p_value), NA_character_, "Chi-square"),
      .groups = "drop"
    )

  categorical_vars_descriptive_table <- cat_formatted %>%
    pivot_wider(
      names_from = acsc_level,
      values_from = group_summary,
      values_fill = "0 (0.0%)"
    ) %>%
    left_join(
      variable_analysis %>% select(variable_base = cleaned_name, variable_group, english_description),
      by = "variable_base"
    ) %>%
    left_join(cat_tests, by = "variable_base") %>%
    mutate(
      Test = test_method,
      `p-value` = test_p_value
    ) %>%
    select(variable_group, variable, english_description, Low, Medium, High, Test, `p-value`) %>%
    arrange(variable_group, variable)

  original_vars_descriptive_table <- bind_rows(
    original_vars_descriptive_table,
    categorical_vars_descriptive_table
  ) %>%
    arrange(variable_group, variable)
}

# Rename columns to include max N in headers
low_max_n <- max_n_by_level %>% filter(acsc_level == "Low") %>% pull(max_n)
medium_max_n <- max_n_by_level %>% filter(acsc_level == "Medium") %>% pull(max_n)
high_max_n <- max_n_by_level %>% filter(acsc_level == "High") %>% pull(max_n)

original_vars_descriptive_table <- original_vars_descriptive_table %>%
  rename(
    !!sprintf("Low (N=%d)", low_max_n) := Low,
    !!sprintf("Medium (N=%d)", medium_max_n) := Medium,
    !!sprintf("High (N=%d)", high_max_n) := High
  )

# Correlation matrices and plots for ORIGINAL variables --------------------
# Use only numeric original variables that are in the descriptive table
correlation_original_vars <- original_vars_available[
  purrr::map_lgl(original_vars_available, ~is.numeric(data_by_eap[[.x]]))
]

# Remove any variables with zero variance
correlation_original_data <- data_by_eap %>%
  select(all_of(correlation_original_vars)) %>%
  select(where(~is.numeric(.) && sd(., na.rm = TRUE) > 0))

# Create mapping from cleaned_name to english_description
variable_name_mapping <- variable_analysis %>%
  filter(cleaned_name %in% colnames(correlation_original_data)) %>%
  select(cleaned_name, english_description) %>%
  distinct()

# Add manual mappings for transition variables not in variable_analysis
manual_mappings <- tibble(
  cleaned_name = c("transitions", "transition_up_rate", "transition_down_rate"),
  english_description = c("Number of transitions", "Transition up rate", "Transition down rate")
)

variable_name_mapping <- bind_rows(variable_name_mapping, manual_mappings) %>%
  distinct()

# Rename columns to English descriptions
correlation_original_data_renamed <- correlation_original_data
current_names <- colnames(correlation_original_data_renamed)

for (i in seq_along(current_names)) {
  english_name <- variable_name_mapping %>%
    filter(cleaned_name == current_names[i]) %>%
    pull(english_description)
  
  if (length(english_name) > 0) {
    colnames(correlation_original_data_renamed)[i] <- english_name[1]
  }
}

# Original values correlation
cor_matrix_original <- cor(correlation_original_data_renamed, use = "pairwise.complete.obs", method = "spearman")

# Standardized values correlation
correlation_original_data_std <- correlation_original_data_renamed %>%
  mutate(across(everything(), ~scale(.)[,1]))

cor_matrix_standardized <- cor(correlation_original_data_std, use = "pairwise.complete.obs", method = "spearman")

output_dir <- "outputs"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}
# Create correlation plots
output_plots_dir <- file.path(output_dir, "correlation_plots")
if (!dir.exists(output_plots_dir)) {
  dir.create(output_plots_dir, recursive = TRUE)
}

# Plot 1: Original values
png(file.path(output_plots_dir, "correlation_matrix_original.png"), 
    width = 16, height = 16, units = "in", res = 300)
ggcorrplot(cor_matrix_original,
           method = "square",
           type = "lower",
           lab = FALSE,
           colors = c("#6D9EC1", "white", "#E46726"),
           title = "Correlation Matrix - Original Variables (Original Values)",
           ggtheme = theme_minimal()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 8),
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))
dev.off()

# Plot 2: Standardized values
png(file.path(output_plots_dir, "correlation_matrix_standardized.png"), 
    width = 16, height = 16, units = "in", res = 300)
ggcorrplot(cor_matrix_standardized,
           method = "square",
           type = "lower",
           lab = FALSE,
           colors = c("#6D9EC1", "white", "#E46726"),
           title = "Correlation Matrix - Original Variables (Standardized Values)",
           ggtheme = theme_minimal()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 8),
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))
dev.off()

# Alternative: corrplot style (more traditional)
png(file.path(output_plots_dir, "correlation_matrix_original_circles.png"), 
    width = 16, height = 16, units = "in", res = 300)
corrplot(cor_matrix_original, 
         method = "circle",
         type = "lower",
         tl.col = "black",
         tl.cex = 0.7,
         tl.srt = 45,
         title = "Correlation Matrix - Original Variables (Original Values)",
         mar = c(0, 0, 2, 0))
dev.off()

png(file.path(output_plots_dir, "correlation_matrix_standardized_circles.png"), 
    width = 16, height = 16, units = "in", res = 300)
corrplot(cor_matrix_standardized, 
         method = "circle",
         type = "lower",
         tl.col = "black",
         tl.cex = 0.7,
         tl.srt = 45,
         title = "Correlation Matrix - Original Variables (Standardized Values)",
         mar = c(0, 0, 2, 0))
dev.off()

# Export correlation matrices to Excel
cor_matrix_original_df <- as.data.frame(cor_matrix_original) %>%
  rownames_to_column("Variable")

cor_matrix_standardized_df <- as.data.frame(cor_matrix_standardized) %>%
  rownames_to_column("Variable")

# Export artifacts ---------------------------------------------------------
indices_data <- index_data
acsc_descriptive_table <- descriptive_table
acsc_pca_variance <- pca_variance_summary
acsc_transition_detail <- acsc_transition_summary
acsc_transition_yearly_table <- acsc_transition_yearly
acsc_transition_overview_table <- acsc_transition_overview
acsc_transition_level_counts <- acsc_transition_counts
acsc_level_thresholds <- acsc_thresholds

output_dir <- "outputs"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

output_path <- file.path(output_dir, "acsc_descriptive_tables.xlsx")

# english_description is already attached above, so no further join is needed here.
write_xlsx(
  list(
    "Descriptive table" = acsc_descriptive_table,
    "Descriptive table (Originals)" = original_vars_descriptive_table,
    "PCA variance" = acsc_pca_variance,
    "ACSC thresholds" = acsc_level_thresholds,
    "ACSC transitions (EAP)" = acsc_transition_detail,
    "ACSC transitions yearly" = acsc_transition_yearly_table,
    "ACSC transition overview" = acsc_transition_overview_table,
    "ACSC transition counts" = acsc_transition_level_counts,
    "Transitions by level & year" = acsc_transition_by_level_year,
    "Correlation (Original)" = cor_matrix_original_df,
    "Correlation (Standardized)" = cor_matrix_standardized_df
  ),
  path = output_path
)

message("Descriptive tables and PCA indices exported to: ", output_path)
message("Correlation plots exported to: ", output_plots_dir)

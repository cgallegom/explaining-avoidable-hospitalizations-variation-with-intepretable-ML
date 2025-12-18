library(tidyverse)
library(workflows)
library(recipes)
library(shapviz)
library(workflows)
library(parsnip)
library(recipes)
library(dplyr)
library(xgboost)
library(shapviz)
library(scales)   # <<-- añadido para formateo de ejes numéricos
load("results/2_results_leaderboard_reduced_dataset_09-11-2025.RData")

set.seed(2025)

# ---- 0) Señal autoregresiva (lag_1) ANTES del split ----
# [CAMBIO] Creamos y_lag1 por entidad; así el primer año del test tiene el lag del último año del train
load("data/1_workspace_feat_selection_623Vars07-11-2025.RData")

data <- data %>%
  arrange(eap_anonym_cod, year) %>%
  group_by(eap_anonym_cod) %>%
  mutate(y_lag1 = dplyr::lag(acsc_100mil_hab, 1)) %>%
  ungroup()

# ---- 1) Partición temporal por años completos, incluyendo todas las entidades ----
years <- sort(unique(data$year))
cut_idx <- floor(length(years) * 0.90)
train_years <- years[seq_len(cut_idx)]
test_years  <- years[(cut_idx + 1):length(years)]

train_df <- data %>% filter(year %in% train_years)
test_df  <- data %>% filter(year %in% test_years)

# ---- 2) Selección de predictores a partir de 'sel_all' (si existe) ----
all_cols   <- names(data)
predictors <- intersect(sel_all, all_cols)
predictors <- unique(c(predictors, "y_lag1"))

train_df <- train_df %>%
  select(all_of(c("acsc_100mil_hab","eap_anonym_cod","year", predictors)))
test_df  <- test_df  %>%
  select(all_of(c("acsc_100mil_hab","eap_anonym_cod","year", predictors)))


wf   <- out_xgb_default$final_fit
rx   <- workflows::extract_recipe(wf)
fitp <- workflows::pull_workflow_fit(wf)
bst  <- parsnip::extract_fit_engine(fitp)
mold <- workflows::extract_mold(wf)
pred <- colnames(mold$predictors)

test_eval <- test_df
X_eval <- bake(rx, new_data = test_eval, composition = "data.frame")[, pred, drop = FALSE]
dm     <- xgb.DMatrix(data.matrix(X_eval))

Sh <- predict(bst, newdata = dm, predcontrib = TRUE)
bias_name <- intersect(colnames(Sh), c("BIAS", "BASE_VALUE"))[1]
S <- Sh[, setdiff(colnames(Sh), bias_name), drop = FALSE]

mean_shap <- tibble(
  variable      = colnames(S),
  mean_abs_shap = colMeans(abs(S), na.rm = TRUE)
) %>% arrange(desc(mean_abs_shap))

mean_shap

# table 1: mean absolute SHAP values, sd and cumulative for top 20 variables
mean_shap <- mean_shap %>%
  mutate(
    sd_abs_shap       = apply(S, 2, sd, na.rm = TRUE),
    perc              = (mean_abs_shap / sum(mean_abs_shap))*100,
    cumulative_perc   = (cumsum(mean_abs_shap) / sum(mean_abs_shap))*100
  )



# Carregar variable_analysis
variable_analysis <- readxl::read_excel("variable_analysis.xlsx")
variable_analysis <- variable_analysis %>% 
  mutate(variable_group = case_when(
    variable_group %in% c("Accessibility indicators", "Longitudinality indicators") ~  "Quality indicators",
    variable_group %in% c("Referrals") ~  "Service utilization",
    #    variable_group %in% c("Socioeconomic", "Population (assigned and attended)")~ "Population and socioeconomic (assigned and attended)",
    TRUE ~ variable_group
  ))

# Ajuntar mean_shap con variable_analysis (cleaned_name y variable_group)
mean_shap <- mean_shap %>%
  left_join(variable_analysis %>% select(cleaned_name, variable_group, english_description), by = c("variable" = "cleaned_name"))

# Comprovar NAs perquè les variables categòriques es divideixen
# viewxl::view_in_xl(mean_shap %>% filter(is.na(variable_group)))

mean_shap %>%
  slice_head(n = 20)

# Quan variable_group és NA --> "Ownership" (tidyverse sintaxis)
mean_shap <- mean_shap %>%
  mutate(variable_group = case_when(
    variable == "y_lag1" ~ "y_lag1",
    str_starts(variable, "caract") ~ "Population and socioeconomic characteristics",
    is.na(variable_group) ~ "Ownership",
    TRUE ~ variable_group
  ))

writexl::write_xlsx(mean_shap, "results/shap_mean_abs_values_with_variable_groups.xlsx")

# English description
# viewxl::view_in_xl(mean_shap %>% filter(is.na(english_description)))
# English description
mean_shap <- mean_shap %>%
  mutate(
    variable_chr = as.character(variable),
    english_description = coalesce(english_description, variable_chr),
    
    english_description = case_when(
      variable_chr == "y_lag1" ~ "Lagged outcome (t-1)",
      
      str_detect(variable_chr, "centraletes_centlf01") ~
        str_replace(english_description, "centraletes_centlf01",
                    "Telephone switchboard service utilization"),
      
      str_detect(variable_chr, "caract_eap_eapaga") ~
        str_replace(english_description, "caract_eap_eapaga",
                    "Assistance Management Area"),
      
      str_detect(variable_chr, "caract_eap_eaptipus2") ~
        str_replace(english_description, "caract_eap_eaptipus2",
                    "Rural/urban and socioeconomic classification"),
      
      str_detect(variable_chr, "grup_eap") ~
        str_replace(english_description, "grup_eap",
                    "Ownership classification2"),
      
      str_detect(variable_chr, "tit_des") ~
        str_replace(english_description, "tit_des",
                    "Ownership description"),
      
      TRUE ~ english_description
    )
  ) %>%
  select(-variable_chr)

########################## CREAR GRÀFIC % REPRESENTACIÓ I % IMPORTÀNCIA #########
# Treure el % de contribució de variable_group
mean_shap_grouped <- mean_shap %>%
  group_by(variable_group) %>%
  summarise(total_mean_abs_shap = sum(mean_abs_shap)) %>%
  mutate(total_perc = (total_mean_abs_shap / sum(total_mean_abs_shap)) * 100) %>%
  arrange(desc(total_mean_abs_shap))

mean_shap_grouped
# Table en porcentaje
combined_data <- readxl::read_xlsx("results/variable_group_distribution.xlsx")

# Eliminar duplicados: quitar "Variable mean_abs_shap" y también "Variable Importance" del Excel
combined_data <- combined_data %>% 
  filter(!origin %in% c("Variable Importance", "Variable mean_abs_shap"))

mean_shap_grouped <-mean_shap_grouped %>% 
  mutate(variable_group = case_when(variable_group == "Population and socioeconomic characteristics" ~ "Population and socioeconomic", 
                                    TRUE ~ variable_group))

mean_shap_grouped <- mean_shap_grouped %>%
  rename(pct = total_perc) %>% 
  select(-total_mean_abs_shap) %>% 
  mutate(origin = "Variable Importance")

combined_data <- combined_data %>%
  bind_rows(mean_shap_grouped) %>%
  arrange(variable_group, origin)

# Ordenar variable_group por el % de variable importance
order_groups <- mean_shap_grouped %>% 
  arrange(desc(pct)) %>% 
  pull(variable_group)

order_groups <- ifelse(is.na(order_groups), "Y[t-1]", order_groups)
order_groups <- ifelse(order_groups == "Population and socioeconomic characteristics", 
                       "Population and socioeconomic", 
                       order_groups)

combined_data <- combined_data %>%
  mutate(variable_group = factor(variable_group, levels = order_groups))

# Create output directory for figures
output_dir <- "outputs/figures"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Crear el gráfico de barras agrupadas
# Crear etiquetas personalizadas para el eje x
x_labels <- setNames(
  ifelse(order_groups == "Y[t-1]", expression(Y[t-1]), order_groups),
  order_groups
)

p_distribution <- ggplot(combined_data, aes(x = variable_group, y = pct, fill = origin)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = sprintf("%.1f", pct)), 
            position = position_dodge(width = 0.9), 
            vjust = -0.5, 
            size = 3) +
  labs(
    title = "Distribution of covariates groups",
    x = "Variable group",
    y = "Percentage (%)",
    fill = ""
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  ) +
  scale_x_discrete(labels = c(
    setNames(order_groups[order_groups != "Y[t-1]"], order_groups[order_groups != "Y[t-1]"]),
    "Y[t-1]" = expression(Y[t-1])
  )) +
  scale_fill_brewer(palette = "Set2") +
  ylim(0, max(combined_data$pct) * 1.1)

# Save the distribution plot (sin duplicar)
ggsave(
  filename = file.path(output_dir, "shap_variable_group_distribution.png"),
  plot = p_distribution,
  width = 10, height = 6, dpi = 300
)

################################################################################
####################### EXCLOENT Y_LAG1 ########################################
################################################################################

cols_to_keep <- setdiff(colnames(S), "y_lag1")

S       <- as.matrix(S)                         # asegurar matriz numérica
X_eval  <- as.data.frame(X_eval)                # asegurar data.frame
stopifnot(identical(colnames(S), colnames(X_eval)))  # misma firma de columnas
# Si tu shapviz es muy antiguo y no acepta baseline:
sv <- shapviz::shapviz(S, X = X_eval)          # baseline opcional

# Gráfico sin y_lag1 con mejor diseño
sv_filtered <- sv[, cols_to_keep]
sv_filtered2 <- sv[, "y_lag1"]

# # Crear nuevo objeto shapviz sin y_lag1
# sv_filtered <- shapviz::shapviz(
#   object = list(
#     S = S[, cols_to_keep, drop = FALSE],
#     X = X_eval[, cols_to_keep, drop = FALSE],
#     baseline = as.numeric(bias)
#   )
# )


# Gráfico principal sin y_lag1 - mejorado
# Vector de mapeo: nombre original -> descripción en inglés
# Requiere: mean_shap con columnas 'variable' y 'english_description'
label_map <- mean_shap |>
  dplyr::select(variable, english_description) |>
  tibble::deframe()           # named character: names = variable, values = english_description

# Función de etiquetado robusta: si falta traducción, deja el original
lab_fun <- function(x) {
  out <- unname(label_map[x])
  out[is.na(out)] <- x[is.na(out)]
  out
}

# ------------------ NUEVO: helper para ajustar eje x e Y de los plots de dependencia ------------------
fix_dependence_plot <- function(p, v, X_eval, label_map = NULL, y_label = "SHAP value", y_accuracy = 0.01, max_label_width = 40, color_var = NULL) {
  # v puede ser vector; usamos la primera variable para el eje x
  v_var <- if (length(v) > 1) v[1] else v
  if (!(v_var %in% colnames(X_eval))) return(p)
  xvals <- X_eval[[v_var]]
  
  # Etiqueta a usar (si existe en label_map) con salto de línea si es muy larga
  lab_x_raw <- if (!is.null(label_map) && v_var %in% names(label_map)) label_map[[v_var]] else v_var
  lab_x <- if (nchar(lab_x_raw) > max_label_width) {
    # Insertar salto de línea aproximadamente en la mitad
    mid <- floor(nchar(lab_x_raw) / 2)
    space_pos <- regexpr(" ", substring(lab_x_raw, mid, nchar(lab_x_raw)))
    if (space_pos > 0) {
      break_pos <- mid + space_pos - 1
      paste0(substring(lab_x_raw, 1, break_pos), "\n", substring(lab_x_raw, break_pos + 1))
    } else {
      lab_x_raw
    }
  } else {
    lab_x_raw
  }
  
  # Ajuste eje X
  if (is.numeric(xvals)) {
    p <- p +
      ggplot2::scale_x_continuous(labels = scales::label_number(accuracy = 0.01, big.mark = ",")) +
      ggplot2::labs(x = lab_x)
  } else {
    lvl_lab_fun <- function(x) {
      out <- if (!is.null(label_map)) unname(label_map[x]) else NULL
      out[is.na(out)] <- x[is.na(out)]
      out
    }
    p <- p +
      ggplot2::scale_x_discrete(labels = lvl_lab_fun) +
      ggplot2::labs(x = lab_x)
  }
  
  # Detectar si el plot ya contiene una escala para 'y'
  has_y_scale <- FALSE
  if (!is.null(p$scales) && length(p$scales$scales) > 0) {
    has_y_scale <- any(vapply(p$scales$scales, function(s) {
      any(c("y", "yend") %in% s$aesthetics)
    }, logical(1)))
  }
  
  # Añadir escala Y solo si no existe
  if (!has_y_scale) {
    p <- p + ggplot2::scale_y_continuous(labels = scales::label_number(accuracy = y_accuracy, big.mark = ","))
  }
  
  # Añadir etiqueta Y (con salto de línea si es larga)
  y_label_formatted <- if (nchar(y_label) > max_label_width) {
    mid <- floor(nchar(y_label) / 2)
    space_pos <- regexpr(" ", substring(y_label, mid, nchar(y_label)))
    if (space_pos > 0) {
      break_pos <- mid + space_pos - 1
      paste0(substring(y_label, 1, break_pos), "\n", substring(y_label, break_pos + 1))
    } else {
      y_label
    }
  } else {
    y_label
  }
  
  current_y_label <- p$labels$y %||% ""
  if (is.null(current_y_label) || current_y_label == "") {
    p <- p + ggplot2::labs(y = y_label_formatted)
  }
  
  # Traducir leyenda de color_var si existe
  if (!is.null(color_var) && !is.null(label_map) && color_var %in% names(label_map)) {
    color_label <- label_map[[color_var]]
    # Añadir salto de línea si es muy larga
    if (nchar(color_label) > max_label_width) {
      mid <- floor(nchar(color_label) / 2)
      space_pos <- regexpr(" ", substring(color_label, mid, nchar(color_label)))
      if (space_pos > 0) {
        break_pos <- mid + space_pos - 1
        color_label <- paste0(substring(color_label, 1, break_pos), "\n", substring(color_label, break_pos + 1))
      }
    }
    p <- p + ggplot2::labs(color = color_label, fill = color_label)
  }
  
  p
}
# -----------------------------------------------------------------------------------------------
# Sustituir los valores de label_map que contienen "AMG32 – Patients with chronic disease in 2 or 3 systems (mean)" y "AMG33 – Patients with chronic disease in 4 or more systems (mean)" por "Patients with chronic disease in 2 or 3 systems (mean)" and "Patients with chronic disease in 4 or more systems (mean)", respectively
label_map["gma_mitjana_gma32"] <- "Patients with chronic disease in 2 or 3 systems (mean)"
label_map["gma_mitjana_gma33"] <- "Patients with chronic disease in 4 or more systems (mean)"

# Función de tema personalizado para gráficos SHAP con mejor calidad visual
theme_shap_custom <- function(base_size = 12) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      # Fondo transparente
      plot.background = ggplot2::element_rect(fill = "transparent", color = NA),
      panel.background = ggplot2::element_rect(fill = "transparent", color = NA),
      legend.background = ggplot2::element_rect(fill = "transparent", color = NA),
      legend.box.background = ggplot2::element_rect(fill = "transparent", color = NA),
      
      # Títulos y texto
      plot.title = ggplot2::element_text(size = base_size + 2, face = "bold", hjust = 0, 
                                         margin = ggplot2::margin(b = 10)),
      plot.subtitle = ggplot2::element_text(size = base_size, hjust = 0, 
                                            margin = ggplot2::margin(b = 10)),
      axis.title = ggplot2::element_text(size = base_size, face = "bold"),
      axis.text = ggplot2::element_text(size = base_size - 1, color = "gray20"),
      
      # Grid
      panel.grid.major = ggplot2::element_line(color = "gray85", linewidth = 0.3),
      panel.grid.minor = ggplot2::element_blank(),
      
      # Leyenda
      legend.position = "right",
      legend.title = ggplot2::element_text(size = base_size, face = "bold"),
      legend.text = ggplot2::element_text(size = base_size - 1),
      legend.key = ggplot2::element_rect(fill = "transparent", color = NA),
      
      # Márgenes
      plot.margin = ggplot2::margin(15, 15, 15, 15)
    )
}

p_importance <- shapviz::sv_importance(
  sv_filtered, 
  kind = "beeswarm", 
  show_numbers = TRUE,
  max_display = 20,
  fill = "#2E86AB",
  bar_width = 0.6
) +
  ggplot2::scale_y_discrete(labels = lab_fun) +
  theme_shap_custom(base_size = 12) +
  ggplot2::theme(
    panel.grid.major.y = ggplot2::element_line(color = "grey90")
  ) +
  ggplot2::labs(
    title = "SHAP Feature Importance \n(excluding autoregressive term)",
    x = "mean (SHAP value)",
    y = ""
  )

print(p_importance)

# Save importance plot with transparency
ggsave(
  filename = file.path(output_dir, "shap_02_feature_importance_beeswarm.png"),
  plot = p_importance,
  width = 10, height = 8, dpi = 500, bg = "transparent"
)

# Save dependence plots (usando helper para controlar leyenda eje x y color)
P1 <- shapviz::sv_dependence(sv, v = "y_lag1")
P1 <- fix_dependence_plot(P1, v = "y_lag1", X_eval = X_eval, label_map = label_map) +
  theme_shap_custom()
ggsave(
  filename = file.path(output_dir, "shap_01_dependence_y_lag1.png"),
  plot = P1,
  width = 8, height = 6, dpi = 300, bg = "transparent"
)

P2 <- shapviz::sv_dependence(sv, v = "receptes_per_persona", color_var = "y_lag1")
P2 <- fix_dependence_plot(P2, v = "receptes_per_persona", X_eval = X_eval, label_map = label_map, color_var = "y_lag1") +
  theme_shap_custom()
ggsave(
  filename = file.path(output_dir, "shap_02_dependence_receptes_per_persona_color_y_lag1.png"),
  plot = P2,
  width = 8, height = 6, dpi = 300, bg = "transparent"
)

P4 <- shapviz::sv_dependence(sv, v = "visites_presencials_a_latencio_primaria")
P4 <- fix_dependence_plot(P4, v = "visites_presencials_a_latencio_primaria", X_eval = X_eval, label_map = label_map, color_var = "consumidors_de_farmacs_antidiabetics_orals") +
  theme_shap_custom()

P5 <- shapviz::sv_dependence(sv, v = "eqpf_if852")
P5 <- fix_dependence_plot(P5, v = "eqpf_if852", X_eval = X_eval, label_map = label_map, color_var = "consumidors_de_farmacs_antidiabetics_orals") +
  theme_shap_custom()

P6 <- shapviz::sv_dependence(sv, v = "receptes_per_persona", color_var = "despesa_real_personal_tipus_professional_agdass")
P6 <- fix_dependence_plot(P6, v = "receptes_per_persona", X_eval = X_eval, label_map = label_map, color_var = "despesa_real_personal_tipus_professional_agdass") +
  theme_shap_custom()

# Unificar P4, P5 y P6 en una fila
library(patchwork)
P4_5_6_combined <- (P4 | P5 | P6) & theme_shap_custom()
ggsave(
  filename = file.path(output_dir, "shap_04_05_06_combined_dependence.png"),
  plot = P4_5_6_combined,
  width = 24, height = 8, dpi = 500, bg = "transparent"
)

P8 <- shapviz::sv_dependence(sv, v = c("assigned_pop"), color_var = "tipprof1_acc5d")
P8 <- fix_dependence_plot(P8, v = "assigned_pop", X_eval = X_eval, label_map = label_map, color_var = "tipprof1_acc5d") +
  theme_shap_custom()
ggsave(
  filename = file.path(output_dir, "shap_08_dependence_assigned_pop_color_tipprof1.png"),
  plot = P8,
  width = 8, height = 6, dpi = 300, bg = "transparent"
)

P9 <- shapviz::sv_dependence(sv, v = "poblacio_assignada_i_atesa", color_var = "tipprof1_acc5d")
P9 <- fix_dependence_plot(P9, v = "poblacio_assignada_i_atesa", X_eval = X_eval, label_map = label_map, color_var = "tipprof1_acc5d") +
  theme_shap_custom()
ggsave(
  filename = file.path(output_dir, "shap_09_dependence_poblacio_assignada_color_tipprof1.png"),
  plot = P9,
  width = 8, height = 6, dpi = 300, bg = "transparent"
)

P10 <- shapviz::sv_dependence(sv, v = "tipprof4_acc5d", color_var = "tipprof1_acc5d")
P10 <- fix_dependence_plot(P10, v = "tipprof4_acc5d", X_eval = X_eval, label_map = label_map, color_var = "tipprof1_acc5d") +
  theme_shap_custom()
ggsave(
  filename = file.path(output_dir, "shap_10_dependence_tipprof2_color_tipprof1.png"),
  plot = P10,
  width = 8, height = 6, dpi = 300, bg = "transparent"
)

P14 <- shapviz::sv_dependence(sv, v = "agendes_agend02", color_var = "tipprof1_acc5d")
P14 <- fix_dependence_plot(P14, v = "agendes_agend02", X_eval = X_eval, label_map = label_map, color_var = "tipprof1_acc5d") +
  theme_shap_custom()
ggsave(
  filename = file.path(output_dir, "shap_14_dependence_agendesVisitesRealitz_color_tipprof1.png"),
  plot = P14,
  width = 8, height = 6, dpi = 300, bg = "transparent"
)

P15 <- shapviz::sv_dependence(sv, v = "agendes_agend09", color_var = "tipprof1_acc5d")
P15 <- fix_dependence_plot(P15, v = "agendes_agend09", X_eval = X_eval, label_map = label_map, color_var = "tipprof1_acc5d") +
  theme_shap_custom()
ggsave(
  filename = file.path(output_dir, "shap_15_dependence_agendes_color_tipprof1.png"),
  plot = P15,
  width = 8, height = 6, dpi = 300, bg = "transparent"
)

message("All SHAP plots saved to: ", output_dir)

P19 <- shapviz::sv_dependence(sv, v = "caract_eap_indaquas", color_var = "tipprof1_acc5d")
P19 <- fix_dependence_plot(P19, v = "caract_eap_indaquas", X_eval = X_eval, label_map = label_map, color_var = "tipprof1_acc5d") +
  theme_shap_custom()
ggsave(
  filename = file.path(output_dir, "shap_19_dependence_socioeconomic_index_color_tipprof1.png"),
  plot = P19,
  width = 8, height = 6, dpi = 300, bg = "transparent"
)

P20 <- shapviz::sv_dependence(sv, v = "quadre_comandament_organitzacio_cont0002a", color_var = "eqpf_farmind")
P20 <- fix_dependence_plot(P20, v = "quadre_comandament_organitzacio_cont0002a", X_eval = X_eval, label_map = label_map, color_var = "eqpf_farmind") +
  theme_shap_custom()
ggsave(
  filename = file.path(output_dir, "shap_20_dependence_quadre_comandament_color_farmind.png"),
  plot = P20,
  width = 8, height = 6, dpi = 300, bg = "transparent"
)

P21 <- shapviz::sv_dependence(sv, v = "eqpf_farmind", color_var = "tipprof1_acc5d")
P21 <- fix_dependence_plot(P21, v = "eqpf_farmind", X_eval = X_eval, label_map = label_map, color_var = "tipprof1_acc5d") +
  theme_shap_custom()
ggsave(
  filename = file.path(output_dir, "shap_21_dependence_eqpf_farmind_color_tipprof1.png"),
  plot = P21,
  width = 8, height = 6, dpi = 300, bg = "transparent"
)

P22 <- shapviz::sv_dependence(sv, v = "receptes_per_persona", color_var = "eqpf_if852")
P22 <- fix_dependence_plot(P22, v = "receptes_per_persona", X_eval = X_eval, label_map = label_map, color_var = "eqpf_if852") +
  theme_shap_custom()
ggsave(
  filename = file.path(output_dir, "shap_22_dependence_receptes_color_eqpf_if852.png"),
  plot = P22,
  width = 8, height = 6, dpi = 300, bg = "transparent"
)

# Corregir PX2: usar solo nombres en inglés para ejes y leyendas
manual_translations <- c(
  "assigned_pop",
  "poblacio_assignada_i_atesa",
  "tipprof4_acc5d",
  "agendes_agend09",
  "agendes_agend02",
  "caract_eap_indaquas",
  "tipprof1_acc5d"
)


manual_translations <- as.data.frame(manual_translations)

manual_translations <- manual_translations %>% 
  left_join(variable_analysis %>% select(cleaned_name, english_description), by = c("manual_translations" = "cleaned_name")) 

# Convertir a named vector para usar en label_map
manual_translations_vec <- setNames(
  manual_translations$english_description, 
  manual_translations$manual_translations
)

# Crear label_map extendido con traducciones manuales
label_map_extended <- c(label_map, manual_translations_vec)

# Crear plots individuales para PX2 y luego combinarlos
library(patchwork)

PX2_list <- list()
vars_px2 <- c("assigned_pop", "poblacio_assignada_i_atesa", "tipprof4_acc5d", 
              "agendes_agend09", "agendes_agend02", "caract_eap_indaquas")

for (i in seq_along(vars_px2)) {
  var_name <- vars_px2[i]
  p_temp <- shapviz::sv_dependence(sv, v = var_name, color_var = "tipprof1_acc5d")
  p_temp <- fix_dependence_plot(p_temp, v = var_name, X_eval = X_eval, 
                                 label_map = label_map_extended, color_var = "tipprof1_acc5d") +
    theme_shap_custom()
  
  # Eliminar leyenda de todos los plots excepto el último
  if (i < length(vars_px2)) {
    p_temp <- p_temp + theme(legend.position = "none")
  }
  
  PX2_list[[var_name]] <- p_temp
}

# Combinar todos los plots en una cuadrícula 3x2 con leyenda compartida al final
PX2 <- wrap_plots(PX2_list, ncol = 3, nrow = 2, guides = "collect") & 
  theme_shap_custom() &
  theme(legend.position = "right")

PX2
ggsave(
  filename = file.path(output_dir, "shap_PX2_multiple_dependence.png"),
  plot = PX2,
  width = 18, height = 12, dpi = 500, bg = "transparent"
)


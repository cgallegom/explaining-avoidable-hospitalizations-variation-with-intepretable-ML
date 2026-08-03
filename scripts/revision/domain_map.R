# domain_map.R — ÚNICA fuente del mapeo variable -> dominio.
# Lee variable_analysis.xlsx (cols: cleaned_name, variable_group, english_description)
# y aplica la recodificación canónica del paper, la misma que usa 3_shap_analysis.R.
# El resto de scripts de revision/ toma el mapeo de aquí, y no de copias locales.

get_domain_map <- function(path = "variable_analysis.xlsx") {
  readxl::read_excel(path) |>
    dplyr::mutate(domain = dplyr::case_when(
      variable_group %in% c("Accessibility indicators",
                            "Longitudinality indicators") ~ "Quality indicators",
      variable_group == "Referrals"                       ~ "Service utilization",
      TRUE                                                ~ variable_group
    )) |>
    dplyr::transmute(
      variable  = cleaned_name,
      raw_group = variable_group,
      domain,
      english_description
    ) |>
    dplyr::distinct(variable, .keep_all = TRUE)
}

# Sin heurísticas silenciosas: lo no mapeado queda NA y se reporta aparte.
#
# Override manual 1: ep_des (provider entity description) no figura en
# variable_analysis.xlsx; es la segunda covariable de Ownership reportada en el paper.
#
# Override manual 2: centraletes_centlf02/02a/02b (telephone switchboard) tampoco
# figuran en variable_analysis.xlsx. Pertenecen a Service utilization, como el resto
# del bloque centraletes_centlf01/03..07. Incluirlas deja Service utilization = 187 en
# el espacio inicial de variables (276+187+151+138+9+2 = 763).
#
# Las cuatro las elimina el filtro de missingness, de modo que no afectan ni al
# conjunto de 623 columnas, ni a las 251 covariables seleccionadas, ni a la
# descomposición SHAP.
CENTRALETES_SERVICE_UTIL <- c("centraletes_centlf02",
                              "centraletes_centlf02a",
                              "centraletes_centlf02b")

map_domains <- function(vars, dm = get_domain_map()) {
  dplyr::tibble(variable = vars) |>
    dplyr::left_join(dm, by = "variable") |>
    dplyr::mutate(domain = dplyr::case_when(
      variable == "y_lag1" ~ "Autoregressive term (y_lag1)",
      variable == "ep_des" ~ "Ownership",
      variable %in% CENTRALETES_SERVICE_UTIL ~ "Service utilization",
      TRUE ~ domain
    ))
}

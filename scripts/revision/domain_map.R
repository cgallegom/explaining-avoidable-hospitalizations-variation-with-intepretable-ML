# Variable to domain mapping, read from variable_analysis.xlsx.
# Unmapped variables are returned as NA. Four variables missing from the spreadsheet are
# assigned here: ep_des to Ownership, and centraletes_centlf02, 02a and 02b (telephone
# switchboard) to Service utilization. The missingness filter removes the last three.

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

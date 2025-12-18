library(tidyverse)
library(readxl)
variable_analysis <- read_excel("variable_analysis.xlsx") %>% 
  distinct(cleaned_name, .keep_all = TRUE)

# input_0_0_data <- readRDS("data/input_0_0_data.RDS")
# 
# vars <- colnames(input_0_0_data)
# 
# variables_orphans <- variable_analysis %>%
#   filter(!cleaned_name %in% vars)
# 
# variable_analysis <- variable_analysis %>%
#   filter(cleaned_name %in% vars)
# 
# variable_analysis <- as.data.frame(vars) %>% 
#   left_join(variable_analysis, by = c("vars" = "cleaned_name"))
# 
# #writexl::write_xlsx(variable_analysis, "variable_analysis.xlsx")
# 
# sapply(variable_analysis[c(3,8,10)], table)

################################################################################
################################################################################

variable_analysis <- variable_analysis %>% 
  filter(!cleaned_name %in% c("eap_anonym_cod", "year", "acsc_100mil_hab"))

table(variable_analysis$variable_group)

variable_analysis <- variable_analysis %>% 
  mutate(variable_group = case_when(
    variable_group %in% c("Accessibility indicators", "Longitudinality indicators") ~  "Quality indicators",
    variable_group %in% c("Referrals") ~  "Service utilization",
#    variable_group %in% c("Socioeconomic", "Population (assigned and attended)")~ "Population and socioeconomic (assigned and attended)",
    TRUE ~ variable_group
  ))

table(variable_analysis$variable_group)

# Table in percentage
variable_analysis2 <- variable_analysis %>%
  group_by(variable_group) %>%
  summarise(n = n()) %>%
  mutate(pct = n/sum(n)*100)

artefactos_feat_selection_621Vars <- readRDS("data/1_artefactos_feat_selection_623Vars07-11-2025.rds")
vars <- artefactos_feat_selection_621Vars$sel_all

selected_features <- variable_analysis %>%
  filter(cleaned_name %in% vars)

# Table in percentage
selected_features2 <- selected_features %>%
  group_by(variable_group) %>%
  summarise(n = n()) %>%
  mutate(pct = n/sum(n)*100)

varimp <- read_excel("results/shap_mean_abs_values_with_variable_groups.xlsx")


# Table of importance weight from VarImp
varimp <- selected_features %>% select(-variable_group, -english_description) %>% 
  full_join(varimp, by = c("cleaned_name" = "variable")) %>%
  arrange(desc(mean_abs_shap))

# Now group by variable_group and see the % weight of each one
varimp2 <- varimp %>% group_by(variable_group) %>%
  summarise(total_mean_abs_shap = sum(mean_abs_shap, na.rm = TRUE)) %>%
  mutate(pct = total_mean_abs_shap/sum(total_mean_abs_shap)*100) %>%
  arrange(desc(pct))

varimp2 <- varimp2 %>% 
  filter(!is.na(variable_group)) %>%
  mutate(variable_group = case_when(variable_group == "y_lag1" ~ "Y[t-1]", 
         TRUE ~ variable_group))

# Join all objects ending in 2
final_table <- variable_analysis2 %>%
  left_join(selected_features2 %>% select(variable_group, pct_selected = pct), by = "variable_group") %>%
  left_join(varimp2 %>% select(variable_group, pct_mean_abs_shap = pct), by = "variable_group") %>%
  rename(n_total = n, pct_total = pct) %>%
  arrange(desc(pct_mean_abs_shap))

final_table <- final_table %>% 
  mutate(variable_group = case_when(variable_group == "Population and socioeconomic characteristics" ~ "Population and socioeconomic", 
                                    TRUE ~ variable_group))

# Combine the three dataframes into one
combined_data <- bind_rows(
  variable_analysis2 %>% 
    select(variable_group, pct) %>% 
    mutate(origin = "Full dataset representation"),
  selected_features2 %>% 
    select(variable_group, pct) %>% 
    mutate(origin = "Selected features representation"),
  varimp2 %>% 
    select(variable_group, pct) %>% 
    mutate(origin = "Variable mean_abs_shap")
) %>%
  mutate(variable_group = case_when(
    #is.na(variable_group) ~ "Y[t-1]",
    variable_group == "y_lag1" ~ "Y[t-1]",
    variable_group == "Population and socioeconomic characteristics" ~ "Population and socioeconomic",
    TRUE ~ variable_group
  ))


# Order variable_group by % variable importance
order_groups <- varimp2 %>% 
  arrange(desc(pct)) %>% 
  pull(variable_group)

order_groups <- ifelse(is.na(order_groups), "Y[t-1]", order_groups)
order_groups <- ifelse(order_groups == "Population and socioeconomic characteristics", 
                       "Population and socioeconomic", 
                       order_groups)

combined_data <- combined_data %>%
  mutate(variable_group = factor(variable_group, levels = order_groups))



# Create grouped bar chart
# Create custom labels for x-axis
x_labels <- setNames(
  ifelse(order_groups == "Y[t-1]", expression(Y[t-1]), order_groups),
  order_groups
)

combined_data <- combined_data %>%
  mutate(origin = case_when(
    origin == "Variable mean_abs_shap" ~ "Relative SHAP (Contribution)",
    origin == "Selected features representation" ~ "Multi-signal reduced dataset (Representation)",
    origin == "Full dataset representation" ~ "Full dataset (Representation)",
    TRUE ~ origin
  )) %>% 
  mutate(
    origin = factor(
      origin,
      levels = c(
        "Full dataset (Representation)",
        "Multi-signal reduced dataset (Representation)",
        "Relative SHAP (Contribution)"
      )
    )
  )

ggplot(combined_data, aes(x = variable_group, y = pct, fill = origin)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = sprintf("%.1f", pct)), 
            position = position_dodge(width = 0.9), 
            vjust = -0.5, 
            size = 3) +
  labs(
    title = "",
    x = "Variable domain",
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

ggsave("outputs/figures/shap_01_variable_group_distribution.png", width = 8, height = 5, dpi = 500)
# save combined_data
writexl::write_xlsx(combined_data, "results/variable_group_distribution.xlsx")


######### TABLE FEATURE IMPORTANCE ##############

varimp <- varimp %>%
  # mutate(mean_abs_shap_percentage = mean_abs_shap / sum(mean_abs_shap) * 100) %>%
  # mutate(cumulative_percentage = round(cumsum(mean_abs_shap_percentage), 2)) %>%
  select(cleaned_name, descripcio_indicador, variable_group, perc, cumulative_perc)

writexl::write_xlsx(varimp, "results/feature_importance_description.xlsx")

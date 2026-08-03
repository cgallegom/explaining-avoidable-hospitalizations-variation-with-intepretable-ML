# r11_figures.R - figures for the revised manuscript.
# Fig 1: SHAP domain shares including versus excluding the autoregressive term.
# Fig 2: 2023 test leaderboard, conventional baselines against machine learning,
#        with bootstrap confidence intervals.
# Dual PDF + PNG output in revision/figures/.

suppressPackageStartupMessages({
  library(tidyverse); library(scales); library(readxl)
})

theme_set(
  theme_minimal(base_size = 11) +
    theme(
      plot.title       = element_text(face = "bold", size = 13, hjust = 0),
      plot.subtitle    = element_text(color = "grey40", size = 10, hjust = 0),
      plot.caption     = element_text(color = "grey50", size = 8, hjust = 0),
      axis.title       = element_text(size = 10),
      axis.text        = element_text(size = 9),
      legend.position  = "bottom",
      legend.title     = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank()
    )
)

save_fig <- function(plot, filename, width = 7, height = 5, dpi = 300,
                     path = "revision/figures/") {
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(path, paste0(filename, ".pdf")), plot, width = width,
         height = height, device = cairo_pdf)
  ggsave(file.path(path, paste0(filename, ".png")), plot, width = width,
         height = height, dpi = dpi)
  message("Saved: ", filename, ".pdf + .png")
}

# ---- Fig 1: dominio ± y_lag1 ----
ds <- read_csv("revision/analysis/domain_shares_lag.csv", show_col_types = FALSE) |>
  mutate(
    domain = recode(domain,
      "Autoregressive term (y_lag1)" = "Autoregressive term (lag-1 outcome)",
      "Population and socioeconomic characteristics" = "Population & socioeconomic"),
    version = recode(version,
      "including y_lag1" = "Including autoregressive term",
      "excluding y_lag1" = "Excluding autoregressive term")
  )

dom_order <- ds |> filter(str_detect(version, "Excluding")) |>
  arrange(share) |> pull(domain)
dom_order <- c(setdiff(unique(ds$domain), c(dom_order)), dom_order)  # lag primero (abajo del orden)

p1 <- ggplot(ds, aes(x = share,
                     y = factor(domain, levels = dom_order),
                     fill = version)) +
  geom_col(position = position_dodge2(preserve = "single", padding = 0.05),
           width = 0.75) +
  geom_text(aes(label = sprintf("%.1f", share)),
            position = position_dodge2(width = 0.75, preserve = "single", padding = 0.05),
            hjust = -0.15, size = 2.8, color = "grey30") +
  scale_fill_manual(values = c("Including autoregressive term" = "#999999",
                               "Excluding autoregressive term" = "#0072B2")) +
  scale_x_continuous(limits = c(0, 40), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "Domain-level decomposition of SHAP contributions",
    subtitle = "Share of total mean |SHAP| (XGBoost, test year 2023)",
    x = "Share of total mean |SHAP| (%)", y = NULL,
    caption = "Domain = one-domain-per-variable mapping (Supplementary Material). Shares excluding the\nautoregressive term rescale over substantive domains only."
  )
save_fig(p1, "fig_domain_shares_lag", width = 8, height = 5)

# ---- Fig 2: leaderboard con baselines ----
ml <- read_excel("results/leaderboard_reduced_dataset.xlsx") |>
  filter(metric == "rmse") |>
  select(model, estimate, ci_low, ci_high) |>
  mutate(class = if_else(model == "Naive_lag1", "Naïve baseline", "Machine learning"))

bl <- read_csv("revision/analysis/baselines_leaderboard.csv", show_col_types = FALSE) |>
  filter(metric == "rmse") |>
  select(model, estimate, ci_low, ci_high) |>
  mutate(class = "Statistical baseline")

lb <- bind_rows(ml, bl) |>
  mutate(model = recode(model,
    "Naive_lag1" = "Naïve (lag-1 persistence)",
    "OLS_AR" = "Linear autoregression",
    "OLS_AR_core" = "Linear AR + core covariates",
    "FE_panel_AR" = "Entity fixed-effects panel AR",
    "XGBoost_default" = "XGBoost",
    "DecisionTree" = "Decision tree",
    "RandomForest" = "Random forest",
    "SVM_RBF" = "SVM (RBF)")) |>
  arrange(desc(estimate)) |>
  mutate(model = factor(model, levels = model))

p2 <- ggplot(lb, aes(x = estimate, y = model, color = class)) +
  geom_vline(xintercept = lb$estimate[lb$model == "Naïve (lag-1 persistence)"],
             linetype = "dashed", color = "grey60") +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.18, linewidth = 0.5) +
  geom_point(size = 2.6) +
  scale_color_manual(values = c("Naïve baseline" = "#999999",
                                "Statistical baseline" = "#E69F00",
                                "Machine learning" = "#0072B2")) +
  labs(
    title = "Test-set error of ML models and conventional baselines",
    subtitle = "RMSE on the 2023 hold-out year; 95% percentile bootstrap CIs (B = 1,000)",
    x = "RMSE (ACSC hospitalizations per 100,000 assigned population)", y = NULL,
    caption = "All models share the identical temporal protocol (train 2018–2022, test 2023). Dashed line: naïve lag-1 persistence.\nRidge full-feature specification omitted (see Supplementary diagnostic)."
  )
save_fig(p2, "fig_leaderboard_baselines", width = 8, height = 5.5)

cat("== r11 DONE ==\n")

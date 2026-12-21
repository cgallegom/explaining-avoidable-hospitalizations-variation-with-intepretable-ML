# Figures 1 to 6 of the paper.
# Usage:  Rscript r23_figures.R [bars|shap|all]   (bars: 1, 5 and 6; shap: 2, 3 and 4)
# Output: outputs/figures/Figure_1 to Figure_6, PDF and PNG

if (nzchar(Sys.getenv("XGB_COMPAT_LIB"))) .libPaths(c(Sys.getenv("XGB_COMPAT_LIB"), .libPaths()))
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(patchwork)
  library(workflows)
  library(recipes)
  library(xgboost)
  library(shapviz)
})
part <- commandArgs(TRUE)[1]
if (is.na(part)) part <- "all"
stopifnot(part %in% c("bars", "shap", "all"))
source("scripts/revision/utils_folds.R")
source("scripts/revision/domain_map.R")
OUT <- "outputs/figures/"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
save_fig <- function(p, n, w, h) {
  ggsave(
    paste0(OUT, "Figure_", n, ".pdf"),
    p,
    width = w,
    height = h,
    device = cairo_pdf,
    bg = "white"
  )
  ggsave(paste0(OUT, "Figure_", n, ".png"), p, width = w, height = h, dpi = 500, bg = "white")
  cat("Figure", n, "\n")
}
UNIT <- "SHAP value (ACSC admissions per 100,000)"
ids <- c("acsc_100mil_hab", "year", "eap_anonym_cod", "y_lag1")
va <- read_excel("variable_analysis.xlsx")

if (part != "shap") {
  # Figures 1 and 6
  th_bar <- theme_minimal(base_size = 11) + theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0), plot.subtitle = element_text(color = "grey40", size = 10, hjust = 0),
    plot.caption = element_text(color = "grey40", size = 8.5, hjust = 0), axis.title = element_text(size = 10), axis.text = element_text(size = 9.5), legend.position = "bottom", legend.title = element_blank(),
    panel.grid.minor = element_blank(), panel.grid.major.y = element_blank()
  )
  NV <- "Naïve (lag-1 persistence)"
  lb <- bind_rows(
    read_excel("results/leaderboard_reduced_dataset.xlsx") |>
      filter(metric == "rmse") |>
      select(model, estimate, ci_low, ci_high) |>
      mutate(class = if_else(model == "Naive_lag1", "Naïve baseline", "Machine learning")),
    read_csv("revision/analysis/baselines_leaderboard.csv", show_col_types = FALSE) |>
      filter(metric == "rmse") |>
      select(model, estimate, ci_low, ci_high) |>
      mutate(class = "Statistical baseline")
  ) |>
    mutate(model = recode(model,
      Naive_lag1 = NV, OLS_AR = "Linear autoregression", OLS_AR_core = "Linear AR + core covariates", FE_panel_AR = "Entity fixed-effects panel AR",
      XGBoost_default = "XGBoost", DecisionTree = "Decision tree", RandomForest = "Random forest", SVM_RBF = "SVM (RBF)"
    )) |>
    arrange(desc(estimate)) |>
    mutate(model = factor(model, levels = model))
  f1 <- ggplot(lb, aes(estimate, model, color = class)) +
    geom_vline(xintercept = lb$estimate[lb$model == NV], linetype = "dashed", color = "grey60") +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.18, linewidth = 0.5) +
    geom_point(size = 2.6) +
    scale_color_manual(values = c(
      "Naïve baseline" = "#999999",
      "Statistical baseline" = "#E69F00",
      "Machine learning" = "#0072B2"
    )) +
    th_bar +
    labs(
      title = "Test-set error of ML models and conventional baselines", subtitle = "RMSE on the 2023 hold-out year; 95% percentile bootstrap CIs (B = 1,000)", x = "RMSE (ACSC hospitalizations per 100,000 assigned population)", y = NULL,
      caption = "All models share the identical temporal protocol (train 2018–2022, test 2023). Dashed line: naïve lag-1 persistence.\nThe full-feature Ridge specification is omitted (see Supplemental Material 5)."
    )
  save_fig(f1, 1, 8, 5.5)

  sh <- read_csv("revision/analysis/domain_shares_lag.csv", show_col_types = FALSE)
  SHORT <- c(
    "Autoregressive term (y_lag1)" = "Autoregressive term (lag-1 outcome)",
    "Population and socioeconomic characteristics" = "Population & socioeconomic"
  )
  d6 <- sh |>
    mutate(
      domain = recode(domain, !!!SHORT),
      version = recode(
        version,
        "including y_lag1" = "Including autoregressive term",
        "excluding y_lag1" = "Excluding autoregressive term"
      )
    )
  o6 <- d6 |>
    filter(str_detect(version, "Excluding")) |>
    arrange(share) |>
    pull(domain)
  o6 <- c(setdiff(d6$domain, o6), o6)
  f6 <- ggplot(d6, aes(share, factor(domain, levels = o6), fill = version)) +
    geom_col(position = position_dodge2(preserve = "single", padding = 0.05), width = 0.75) +
    geom_text(
      aes(label = sprintf("%.1f", share)),
      position = position_dodge2(width = 0.75, preserve = "single", padding = 0.05),
      hjust = -0.15,
      size = 3,
      color = "grey30"
    ) +
    scale_fill_manual(values = c(
      "Including autoregressive term" = "#999999",
      "Excluding autoregressive term" = "#0072B2"
    )) +
    scale_x_continuous(limits = c(0, 40), expand = expansion(mult = c(0, 0.02))) +
    th_bar +
    labs(
      title = "Domain-level decomposition of SHAP contributions", subtitle = "Share of total mean |SHAP| (XGBoost, test year 2023)", x = "Share of total mean |SHAP| (%)", y = NULL,
      caption = "One domain per variable (Supplemental Material 1). Shares excluding the autoregressive term\nrescale over substantive domains only."
    )
  save_fig(f6, 6, 8, 5)

  # Figure 5
  m <- get_domain_map()
  count_dom <- function(v, lab) {
    map_domains(setdiff(v, ids), m) |>
      count(domain) |>
      mutate(pct = 100 * n / sum(n), origin = lab)
  }
  sel <- readRDS("data/1_artefactos_feat_selection_623Vars07-11-2025.rds")$sel_all
  LV <- c(
    "Initial feature space (% of 763 covariates)",
    "Selected set (% of 251 covariates)",
    "SHAP importance (% of total)"
  )
  d5 <- bind_rows(count_dom(
    names(readRDS("data/input_0_0_data.RDS")),
    LV[1]
  ), count_dom(sel, LV[2]), sh |>
    filter(version == "including y_lag1") |>
    transmute(domain, pct = share, origin = LV[3]))
  stopifnot(sum(d5$n[d5$origin == LV[1]]) == 763, sum(d5$n[d5$origin == LV[2]]) == 251)
  o5 <- d5 |>
    filter(origin == LV[3]) |>
    arrange(desc(pct)) |>
    pull(domain)
  f5 <- ggplot(
    mutate(d5, domain = factor(domain, o5), origin = factor(origin, LV)),
    aes(domain, pct, fill = origin)
  ) +
    geom_col(position = "dodge") +
    geom_text(
      aes(label = sprintf("%.1f", pct)),
      position = position_dodge(width = 0.9),
      vjust = -0.5,
      size = 3
    ) +
    scale_fill_brewer(palette = "Set2") +
    ylim(0, max(d5$pct) * 1.1) +
    scale_x_discrete(labels = c(
      "Autoregressive term (y_lag1)" = expression(Y[t - 1]),
      "Population and socioeconomic characteristics" = "Population and socioeconomic"
    )) +
    labs(x = "Covariate domain", y = "Percentage (%)", fill = NULL) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
  save_fig(f5, 5, 8.5, 5.3)
  write_csv(d5, "revision/analysis/r23_fig5_domain_representation.csv")
}

if (part != "bars") {
  # SHAP values on the test year
  e <- new.env()
  load("results/2_results_leaderboard_reduced_dataset_09-11-2025.RData", envir = e)
  wf <- e$out_xgb_default$final_fit
  rm(e)
  invisible(gc())
  te <- temporal_split(add_lag(readRDS("data/0_1_filteredVars.RDS")))$test_df
  pc <- colnames(extract_mold(wf)$predictors)
  X <- as.data.frame(bake(extract_recipe(wf), new_data = te, composition = "data.frame"))[, pc]
  S <- predict(extract_fit_engine(wf), xgb.DMatrix(data.matrix(X)), predcontrib = TRUE)
  S <- S[, colnames(S) != "BIAS"]
  stopifnot(identical(colnames(S), colnames(X)))
  mas <- colMeans(abs(S))
  stopifnot(
    round(mas["receptes_per_persona"], 2) == 32.51,
    round(mas["agendes_agend02"], 2) == 3.30
  )

  # Figure 2
  lab <- deframe(distinct(va, cleaned_name, .keep_all = TRUE) |>
    select(cleaned_name, english_description))
  lab[c("gma_mitjana_gma32", "gma_mitjana_gma33")] <- c(
    "Patients with chronic disease in 2 or 3 systems (mean)",
    "Patients with chronic disease in 4 or more systems (mean)"
  )
  lab_fun <- function(x) {
    o <- unname(lab[x])
    a <- str_detect(x, "AGA\\d+")
    o[a] <- paste("Assistance management area", str_extract(x[a], "AGA\\d+"))
    coalesce(o, x) |> str_replace(" - \\(", " (")
  }
  th_shap <- theme_minimal(base_size = 11) + theme(
    plot.title = element_text(size = 12, face = "bold", hjust = 0), axis.title = element_text(size = 10, face = "bold"), axis.text = element_text(size = 9.5, color = "gray20"),
    panel.grid.major = element_line(color = "gray88", linewidth = 0.3), panel.grid.minor = element_blank(), legend.title = element_text(size = 9.5, face = "bold"), legend.text = element_text(size = 9)
  )
  set.seed(2025)
  sv <- shapviz(as.matrix(S), X = X)
  f2 <- sv_importance(
    sv[, setdiff(colnames(S), "y_lag1")],
    kind = "beeswarm",
    show_numbers = TRUE,
    max_display = 20,
    size = 1.1
  ) +
    scale_y_discrete(labels = lab_fun) +
    th_shap +
    labs(title = "SHAP covariate importance (excluding autoregressive term)", x = UNIT, y = NULL) +
    theme(plot.title.position = "plot")
  save_fig(f2, 2, 9, 6.8)

  # Figures 3 and 4. Open circles are missing values imputed with the training median
  dep <- function(v, col, xl, cl, y = UNIT, xb = waiver(), cb = waiver()) {
    d <- tibble(x = X[[v]], s = S[, v], c = X[[col]], imp = is.na(te[[v]]))
    ggplot(d, aes(x, s)) +
      geom_point(data = filter(d, !imp), aes(color = c), size = 1.1) +
      geom_point(
        data = filter(d, imp),
        shape = 21,
        color = "grey35",
        fill = "white",
        size = 1.3,
        stroke = 0.4
      ) +
      scale_color_viridis_c(
        option = "inferno",
        begin = 0.25,
        end = 0.85,
        labels = scales::label_comma(),
        limits = range(X[[col]]), breaks = cb
      ) +
      scale_x_continuous(labels = scales::label_comma(), breaks = xb) +
      labs(x = xl, y = y, color = cl) +
      th_shap
  }
  GP <- "GP accessibility\nwithin 5 days (%)"
  g <- "tipprof1_acc5d"
  f3 <- wrap_plots(dep("assigned_pop", g, "Assigned population", GP, xb = c(0, 20000, 40000)), dep(
    "poblacio_assignada_i_atesa",
    g,
    "Assigned population attended (%)",
    GP,
    NULL
  ), dep("tipprof4_acc5d", g, "Nurse accessibility within 5 days (%)", GP, NULL),
  dep(
    "agendes_agend09",
    g,
    "Visit supply\n(per professional and month)",
    GP
  ), dep("agendes_agend02", g, "Schedule adherence (%)", GP, NULL), dep(
    "caract_eap_indaquas",
    g,
    "Socioeconomic index",
    GP,
    NULL
  ),
  ncol = 3, guides = "collect"
  )
  save_fig(f3, 3, 10, 6.6)
  AD <- "Consumers of oral\nantidiabetics (%)"
  f4 <- wrap_plots(
    dep(
      "visites_presencials_a_latencio_primaria",
      "consumidors_de_farmacs_antidiabetics_orals",
      "Face-to-face primary care visits (%)",
      AD
    ), dep(
      "eqpf_if852",
      "consumidors_de_farmacs_antidiabetics_orals",
      "Pharmaceutical quality index,\noral antidiabetics (%)",
      AD,
      NULL
    ),
    dep(
      "receptes_per_persona",
      "despesa_real_personal_tipus_professional_agdass",
      "Prescriptions per person",
      "Expenditure on\nsocial workers",
      NULL,
      cb = c(5e4, 1e5)
    ),
    ncol = 3
  ) & theme(
    legend.position = "bottom",
    legend.key.width = unit(0.9, "cm"),
    legend.key.height = unit(0.3, "cm")
  )
  save_fig(f4, 4, 10, 4.4)
  na_ <- function(v) sum(is.na(te[[v]]))
  vs <- c(
    "assigned_pop",
    "poblacio_assignada_i_atesa",
    "tipprof4_acc5d",
    "agendes_agend09",
    "agendes_agend02",
    "caract_eap_indaquas",
    g,
    "visites_presencials_a_latencio_primaria",
    "eqpf_if852",
    "receptes_per_persona",
    "consumidors_de_farmacs_antidiabetics_orals",
    "despesa_real_personal_tipus_professional_agdass"
  )
  write_csv(
    tibble(
      variable = vs,
      label = unname(lab[vs]),
      teams_2023 = nrow(te),
      imputed = sapply(vs, na_)
    ),
    "revision/analysis/r23_fig3_4_imputed.csv"
  )
  print(sapply(vs, na_))
  cat(
    "top 20 sin rezago:",
    round(
      100 * sum(sort(
        mas[names(mas) != "y_lag1"],
        decreasing = TRUE
      )[1:20]) / sum(mas[names(mas) != "y_lag1"]),
      1
    ),
    "%\n"
  )
}

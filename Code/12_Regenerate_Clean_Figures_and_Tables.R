#!/usr/bin/env Rscript
# 12_Regenerate_Clean_Figures_and_Tables.R
# Regenerates abbreviation-free Results/Tables Markdown tables and publication graphics:
#   - Main Figures: Fig3 (Sensitivity & 2D Phase Atlas), Fig4 (Quota Exchange Frontier & Retention),
#     Fig5 (CMIP6 Multi-GCM Ribbon & HCR Continuation), Fig6 (Proposition 2 Horizon & Fiscal Budgets)
#   - SI Figures: FigS8 (Stochastic Density + ECDF Tail Risk), FigS9 (External Mortality Phase +
#     30-Draw Re-Optimization Audit), FigS10 (Zero-Truncation vs Smooth Refuge vs HCR Dynamics),
#     FigS11 (Limit Biomass Floors, Statutory Caps & Post-Collapse Stock)
#   - Tables: Main Tables 3-4 plus SI Tables S8, S11, S13, S14 exports in Results/Tables/

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(patchwork)
})

get_script_path <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) return(normalizePath(sub("^--file=", "", file_arg[1])))
  if (!is.null(sys.frame(1)$ofile)) return(normalizePath(sys.frame(1)$ofile))
  NULL
}
sp <- get_script_path()
if (!is.null(sp)) setwd(normalizePath(file.path(dirname(sp), "..")))

source("Code/00_Model_Core.R")
source("Code/00_Plot_Theme.R")

results_dir <- "Results"
fig_dir <- file.path(results_dir, "Figures")
tbl_dir <- file.path(results_dir, "Tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

scenario_map <- SCENARIO_LABELS
ssp_map <- c(
  SSP126 = "Low warming pathway",
  SSP370 = "Intermediate warming pathway",
  SSP585 = "High warming pathway"
)

theme_pub <- theme_balmar

# ==============================================================================
# 1. SI Table S8 (Sensitivity, Feedback HCR & Stochastic Monte Carlo Summary)
# ==============================================================================
sens_all <- read.csv(file.path(results_dir, "Sensitivity_Robustness.csv"), stringsAsFactors = FALSE)
mc_summary <- read.csv(file.path(results_dir, "Stochastic_MC_Summary.csv"), stringsAsFactors = FALSE)

spec_map <- c(
  `Baseline (effort-share)` = "Baseline shared pelagic cost",
  `Common discount (delta=0.03)` = "Uniform discount rate (0.03)",
  `Common discount (delta=0.04)` = "Uniform discount rate (0.04)",
  `Common discount (delta=0.05)` = "Uniform discount rate (0.05)",
  `Additive pelagic cost` = "Independent pelagic fleet cost",
  `Strictly convex quadratic pelagic cost` = "Strictly convex quadratic pelagic cost",
  `Competing-risks Baranov catch with natural mortality` = "Competing-risks Baranov catch with natural mortality",
  `Autoregressive removal-consistent yield scaling` = "Autoregressive yield scaling",
  `External Baltic fleets (F_other=0.10)` = "External Baltic fleet mortality (0.10)",
  `External Baltic fleets (empirical 2015-2024)` = "External Baltic fleet mortality (empirical 2015-2024)",
  `Smooth stock-recovery refuge` = "Smooth stock-recovery refuge",
  `National pelagic capacity limit (F<=0.22)` = "National pelagic capacity limit",
  `Closed-loop biomass feedback rule` = "Closed-loop biomass feedback rule"
)

det_rows_tab5 <- sens_all %>%
  filter(Specification %in% names(spec_map)) %>%
  mutate(Spec_Order = match(Specification, names(spec_map))) %>%
  arrange(Spec_Order, match(Scenario, c("BS", "S1", "S2"))) %>%
  transmute(
    `Model specification` = spec_map[Specification],
    `Climate regime` = scenario_map[Scenario],
    `Cooperative gain` = sprintf("%.1f", Surplus_MEUR),
    `Poland gain` = sprintf("%.1f", PL_GC_minus_NC_MEUR),
    `Sweden gain` = sprintf("%.1f", SE_GC_minus_NC_MEUR),
    `Free-rider margin` = sprintf("%.1f", PFG_Slack_MEUR),
    `Nash bargaining shortfall` = sprintf("%.1f", NBS_DK_minus_FR_MEUR),
    `Shapley shortfall` = sprintf("%.1f", Shap_DK_minus_FR_MEUR),
    `Denmark transfer` = sprintf("%.1f", Exact_Nuc_DK_Transfer_MEUR),
    `Core stable` = ifelse(Delta_Core_NonEmpty, "Yes", "No")
  )

mc_rows_tab5 <- mc_summary %>%
  mutate(
    Spec_Clean = ifelse(
      Control_Mode == "Open_Loop",
      "Random environmental noise (200 runs)",
      "Random environmental noise, closed-loop feedback (200 runs)"
    ),
    Mode_Ord = ifelse(Control_Mode == "Open_Loop", 1L, 2L)
  ) %>%
  arrange(Mode_Ord, match(Scenario, c("BS", "S1", "S2"))) %>%
  transmute(
    `Model specification` = Spec_Clean,
    `Climate regime` = scenario_map[Scenario],
    `Cooperative gain` = sprintf("%.1f", Surplus_Mean_MEUR),
    `Poland gain` = sprintf("%.1f%% loss", 100 * Prob_PL_IR_Viol),
    `Sweden gain` = sprintf("%.1f%% loss", 100 * Prob_SE_IR_Viol),
    `Free-rider margin` = sprintf("%.1f", PFG_Slack_Mean_MEUR),
    `Nash bargaining shortfall` = sprintf("%.1f%% short", 100 * Prob_NBS_Fails_DK_FR),
    `Shapley shortfall` = sprintf("%.1f%% short", 100 * Prob_Shap_Fails_DK_FR),
    `Denmark transfer` = sprintf("%.1f", PFG_DK_Tr_Mean_MEUR),
    `Core stable` = sprintf("%.1f%%", 100 * Prob_DeltaCore_Pos)
  )

tab5_out <- bind_rows(det_rows_tab5, mc_rows_tab5)
write_pipe_table(tab5_out, file.path(tbl_dir, "Table5_Sensitivity_Robustness.md"))

# ==============================================================================
# 2. Fig 3: 3-Panel Sensitivity, Parameter Elasticity & 2D Stability Phase Atlas
# ==============================================================================
forest_levels <- rev(c(
  "Closed-loop biomass feedback rule",
  "Baseline shared pelagic cost",
  "Smooth stock-recovery refuge",
  "External Baltic fleet mortality (0.10)",
  "External Baltic fleet mortality (empirical 2015-2024)",
  "Independent pelagic fleet cost",
  "Strictly convex quadratic pelagic cost",
  "Competing-risks Baranov catch with natural mortality",
  "Autoregressive yield scaling",
  "Uniform discount rate (0.03)",
  "Uniform discount rate (0.04)",
  "Uniform discount rate (0.05)",
  "National pelagic capacity limit"
))

forest_wrap <- c(
  "Competing-risks Baranov catch with natural mortality" = "Competing-risks Baranov catch\nwith natural mortality",
  "External Baltic fleet mortality (empirical 2015-2024)" = "External Baltic fleet mortality\n(empirical 2015-2024)"
)
forest_levels_disp <- ifelse(forest_levels %in% names(forest_wrap), forest_wrap[forest_levels], forest_levels)

fig6a_df <- sens_all %>%
  filter(Specification %in% names(spec_map)) %>%
  mutate(
    Spec_Raw = spec_map[Specification],
    Spec_Disp = ifelse(Spec_Raw %in% names(forest_wrap), forest_wrap[Spec_Raw], Spec_Raw),
    Spec_Label = factor(Spec_Disp, levels = forest_levels_disp),
    Climate_Label = factor(scenario_map[Scenario], levels = unname(scenario_map))
  )

clim_pal <- c(
  "Historical climate" = PAL_ACADEMIC[["navy"]],
  "Cool and high-salinity" = PAL_ACADEMIC[["blue"]],
  "Warm and low-salinity" = PAL_ACADEMIC[["vermilion"]]
)
clim_shp <- c(
  "Historical climate" = 16,
  "Cool and high-salinity" = 17,
  "Warm and low-salinity" = 15
)

fig6_a <- ggplot(fig6a_df, aes(x = PFG_Slack_MEUR, y = Spec_Label, color = Climate_Label, shape = Climate_Label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.55) +
  geom_segment(aes(x = 0, xend = PFG_Slack_MEUR, y = Spec_Label, yend = Spec_Label),
               position = position_dodge(width = 0.55), linewidth = 0.45, alpha = 0.55) +
  geom_point(position = position_dodge(width = 0.55), size = 2.7) +
  scale_color_manual(values = clim_pal) +
  scale_shape_manual(values = clim_shp) +
  scale_x_continuous(labels = label_number(accuracy = 1, big.mark = ",")) +
  labs(
    title = "Structural and governance robustness\nof the free-rider core margin",
    x = "Free-rider core margin (million 2012 euros)",
    y = ""
  ) +
  theme_pub() +
  theme_stack_top() +
  theme(
    plot.title = element_text(size = 11.0, lineheight = 1.05),
    axis.text.y = element_text(size = 9.5, lineheight = 0.92),
    legend.position = "bottom",
    legend.text = element_text(size = 9.4),
    plot.margin = ggplot2::margin(3, 6, 2, 4)
  ) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

elas_df <- read.csv(file.path(results_dir, "Parameter_Elasticity_Tornado.csv"), stringsAsFactors = FALSE)
elas_bs <- elas_df %>%
  filter(Scenario == "BS") %>%
  group_by(Parameter) %>%
  mutate(Max_Swing = max(abs(Shift_PFG_Slack_MEUR))) %>%
  ungroup() %>%
  mutate(
    Parameter = reorder(Parameter, Max_Swing),
    Perturb_Label = ifelse(Direction == "Minus_20pct", "20% lower parameter", "20% higher parameter")
  )

fig6_b <- ggplot(elas_bs, aes(x = Shift_PFG_Slack_MEUR, y = Parameter, fill = Perturb_Label)) +
  geom_vline(xintercept = 0, color = "grey25", linewidth = 0.55) +
  geom_col(position = position_identity(), width = 0.65, alpha = 0.90) +
  scale_fill_manual(values = c(
    "20% lower parameter" = PAL_ACADEMIC[["vermilion"]],
    "20% higher parameter" = PAL_ACADEMIC[["blue"]]
  )) +
  scale_x_continuous(labels = function(x) sprintf("%+.0f", x), expand = expansion(mult = c(0.10, 0.10))) +
  labs(
    title = "Twenty-percent parameter elasticity\naround historical baseline",
    x = "Shift in free-rider core margin (million 2012 euros)",
    y = ""
  ) +
  theme_pub() +
  theme_stack_top() +
  theme(
    plot.title = element_text(size = 11.0, lineheight = 1.05),
    axis.text.y = element_text(size = 9.5),
    legend.position = "bottom",
    legend.text = element_text(size = 9.4),
    plot.margin = ggplot2::margin(3, 8, 2, 4)
  )

phase_all <- read.csv(file.path(results_dir, "Stability_Phase_Grid.csv"), stringsAsFactors = FALSE)
phase_cap <- phase_all %>% filter(Surface == "Discount_vs_PelagicCap")
cap_fine <- do.call(rbind, lapply(names(scenario_map), function(sc) {
  sub <- phase_cap %>% filter(Scenario == sc) %>% mutate(Delta_PL_Pct = 100 * Delta_PL)
  up <- upsample_phase_grid(sub, "Delta_PL_Pct", "X2_Value", "PFG_Slack_MEUR", nx = 90, ny = 90)
  up$Climate_Label <- scenario_map[[sc]]
  up
})) %>%
  mutate(Climate_Label = factor(Climate_Label, levels = unname(scenario_map)))

base_star_df <- data.frame(
  Delta_PL_Pct = 5.3,
  X2_Value = 0.425,
  Climate_Label = factor(unname(scenario_map), levels = unname(scenario_map))
)

fig6_c <- ggplot(cap_fine, aes(x = Delta_PL_Pct, y = X2_Value)) +
  geom_raster(aes(fill = PFG_Slack_MEUR), interpolate = TRUE) +
  geom_contour(aes(z = PFG_Slack_MEUR), breaks = 0, color = "#111111", linewidth = 0.85) +
  geom_hline(yintercept = 0.22, linetype = "dotted", color = "grey25", linewidth = 0.5) +
  geom_point(data = base_star_df, aes(x = Delta_PL_Pct, y = X2_Value),
             shape = 8, size = 3.2, stroke = 1.0, color = "#111111", inherit.aes = FALSE) +
  facet_wrap(~Climate_Label, nrow = 1) +
  scale_fill_phase_balmar(limits = c(-210, 180)) +
  scale_x_continuous(breaks = c(3.7, 4.4, 5.1, 5.8), labels = function(x) sprintf("%.1f%%", x), expand = c(0, 0)) +
  scale_y_continuous(breaks = c(0.18, 0.23, 0.28, 0.35, 0.44), labels = label_number(accuracy = 0.01), expand = c(0, 0)) +
  labs(
    title = "Two-dimensional coalition stability phase boundary across discount wedge and pelagic capacity",
    subtitle = "Solid black curve marks the zero free-rider core threshold; dotted horizontal line marks strict pelagic capacity cap (0.22); asterisk marks baseline discount",
    x = "Poland discount rate (Denmark held at 3.5%; Sweden scales proportionally)",
    y = "National pelagic mortality limit"
  ) +
  theme_pub() +
  theme_stack_bottom() +
  theme(
    panel.spacing.x = grid::unit(0.45, "lines"),
    legend.title = element_text(size = 9.8, vjust = 0.8),
    legend.key.width = grid::unit(3.0, "lines"),
    plot.margin = ggplot2::margin(2, 8, 3, 6)
  )

fig6 <- ((fig6_a | fig6_b) + plot_layout(widths = c(1.06, 0.94))) / patchwork::free(fig6_c, side = "l") +
  plot_layout(heights = c(1.16, 0.96)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")", theme = patchwork_tag_theme())
ggsave(file.path(fig_dir, "Fig3_Sensitivity_Phase_Atlas.png"), fig6, width = 13.6, height = 9.8, dpi = 300)
ggsave(file.path(fig_dir, "Fig3_Sensitivity_Phase_Atlas.pdf"), fig6, width = 13.6, height = 9.8)

# ==============================================================================
# 3. Fig 4: SI Table S11 & 2-Panel Quota-Exchange Frontier + Pelagic Retention
# ==============================================================================
mod_df <- read.csv(file.path(results_dir, "Modern_Prices_Stability.csv"), stringsAsFactors = FALSE)
front_df <- read.csv(file.path(results_dir, "RelativeStability_Frontier.csv"), stringsAsFactors = FALSE)

pr_tab6_map <- c(
  `Baltic-calibrated dockside (2020-2024, 2012 EUR, 1.20x cost)` = "Baltic dockside (2020-2024, 2012 euros, 1.20 times cost)",
  `Baltic-calibrated dockside under cod moratorium (2020-2024, 2012 EUR, 1.20x cost)` = "Baltic dockside under cod moratorium (2020-2024, 2012 euros, 1.20 times cost)",
  `Matched all-use (2020-2021, 2012 EUR)` = "Matched aggregate port (2020-2021, 2012 euros)",
  `Matched human-consumption (2022-2025, 2012 EUR)` = "Matched human-consumption (2022-2025, 2012 euros)",
  `All-use 2018-2025 (DK pelagic 2020-2021, 2012 EUR)` = "Aggregate port (2018-2025, Denmark 2020-2021, 2012 euros)",
  `Unmatched recent stress test (2023-2025 / DK 2020-2021, 2012 EUR)` = "Unmatched inversion stress test (2012 euros)"
)

tab6_out <- mod_df %>%
  filter(Price_Regime %in% names(pr_tab6_map)) %>%
  mutate(Reg_Order = match(Price_Regime, names(pr_tab6_map))) %>%
  arrange(Reg_Order, match(Scenario, c("BS", "S1", "S2"))) %>%
  transmute(
    `Market price period` = pr_tab6_map[Price_Regime],
    `Climate regime` = scenario_map[Scenario],
    `Cooperative gain` = sprintf("%.1f", Surplus_MEUR),
    `Denmark gain` = sprintf("%.1f", DK_GC_minus_NC_MEUR),
    `Poland gain` = sprintf("%.1f", PL_GC_minus_NC_MEUR),
    `Sweden gain` = sprintf("%.1f", SE_GC_minus_NC_MEUR),
    `Free-rider margin` = sprintf("%.1f", PFG_Slack_MEUR),
    `Nash bargaining shortfall` = sprintf("%.1f", NBS_DK_gap_MEUR),
    `Shapley shortfall` = sprintf("%.1f", Shap_DK_gap_MEUR),
    `Denmark transfer` = sprintf("%.1f", Exact_Nuc_DK_Tr_MEUR),
    `Core stable` = ifelse(Delta_Core_NonEmpty, "Yes", "No")
  )
write_pipe_table(tab6_out, file.path(tbl_dir, "Table6_ModernPrices_and_RelativeStability.md"))

fig7_data <- front_df %>%
  mutate(
    Scenario = factor(Scenario, levels = c("BS", "S1", "S2"), labels = scenario_map[c("BS", "S1", "S2")]),
    Price_Label = factor(
      case_when(
        grepl("^Classic", Price_Regime) ~ "Historical prices (2012 euros)",
        grepl("^Baltic", Price_Regime) ~ "Baltic dockside (2020-2024, 2012 euros)",
        TRUE ~ "Matched aggregate port prices (2020-2021, 2012 euros)"
      ),
      levels = PRICE_LEVELS
    ),
    Swap_Pct = 100 * Swap_Flex_eta,
    Flex_Pct = ifelse(
      (grepl("^Classic", Price_Regime) | grepl("^Baltic", Price_Regime)) & Swap_Flex_eta %in% c(0.25, 0.75),
      "",
      paste0(round(100 * Swap_Flex_eta), "%")
    )
  )

fig7_a <- ggplot(fig7_data, aes(x = Max_Country_Outflow_MEUR, y = Surplus_MEUR, color = Price_Label, linetype = Price_Label)) +
  geom_path(aes(group = interaction(Price_Label, Scenario)), linewidth = 1.0, alpha = 0.9) +
  geom_point(size = 2.4) +
  ggrepel::geom_text_repel(
    data = subset(fig7_data, Flex_Pct != ""),
    aes(label = Flex_Pct),
    size = 2.7,
    box.padding = 0.50,
    point.padding = 0.36,
    force = 6.5,
    force_pull = 0.25,
    min.segment.length = 0.12,
    segment.size = 0.25,
    max.overlaps = Inf,
    max.time = 2,
    max.iter = 20000,
    seed = 2027,
    show.legend = FALSE
  ) +
  facet_wrap(~Scenario, scales = "free") +
  scale_color_manual(values = PAL_PRICE) +
  scale_linetype_manual(values = LTY_PRICE) +
  scale_x_continuous(labels = label_number(accuracy = 1, big.mark = ","), expand = expansion(mult = c(0.10, 0.14))) +
  scale_y_continuous(labels = label_number(accuracy = 1, big.mark = ","), expand = expansion(mult = c(0.12, 0.16))) +
  labs(
    title = "Cooperative welfare gain versus transfer burden across quota exchange corridors",
    subtitle = "Point labels show maximum allowed quota share swap (0% = fixed historical shares; 100% = unrestricted allocation)",
    x = "Largest national transfer outflow (million 2012 euros)",
    y = "Cooperative welfare gain\n(million 2012 euros)"
  ) +
  theme_pub() +
  theme_stack_top() +
  theme(legend.position = "none")

fig7b_long <- rbind(
  data.frame(
    Scenario = fig7_data$Scenario, Price_Label = fig7_data$Price_Label,
    Swap_Pct = fig7_data$Swap_Pct,
    Metric = "Free-rider core margin\n(million 2012 euros)",
    Value = fig7_data$PFG_Slack_MEUR,
    stringsAsFactors = FALSE
  ),
  data.frame(
    Scenario = fig7_data$Scenario, Price_Label = fig7_data$Price_Label,
    Swap_Pct = fig7_data$Swap_Pct,
    Metric = "Poland and Sweden\npelagic catch share (%)",
    Value = fig7_data$PL_SE_Pelagic_Retained_Pct,
    stringsAsFactors = FALSE
  )
) %>%
  mutate(Metric = factor(Metric, levels = c(
    "Free-rider core margin\n(million 2012 euros)",
    "Poland and Sweden\npelagic catch share (%)"
  )))

fig7_b <- ggplot(fig7b_long, aes(x = Swap_Pct, y = Value, color = Price_Label, linetype = Price_Label)) +
  geom_hline(data = data.frame(Metric = factor("Free-rider core margin\n(million 2012 euros)", levels = levels(fig7b_long$Metric)), y0 = 0),
             aes(yintercept = y0), linetype = "dashed", color = "grey30", linewidth = 0.5) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.2) +
  facet_grid(Metric ~ Scenario, scales = "free_y") +
  scale_color_manual(values = PAL_PRICE) +
  scale_linetype_manual(values = LTY_PRICE) +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100), labels = function(x) paste0(x, "%")) +
  scale_y_continuous(labels = label_number(accuracy = 1, big.mark = ",")) +
  labs(
    title = "Free-rider core stability threshold versus domestic pelagic landings retention across exchange corridors",
    x = "Maximum allowed annual quota share deviation from relative stability shares",
    y = ""
  ) +
  theme_pub() +
  theme_stack_bottom() +
  theme(strip.text.y = element_text(size = 9.0, lineheight = 0.92), legend.position = "bottom") +
  guides(color = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1))

fig7 <- (patchwork::free(fig7_a, side = "l") / patchwork::free(fig7_b, side = "l")) +
  plot_layout(heights = c(0.95, 1.24)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")", theme = patchwork_tag_theme())
ggsave(file.path(fig_dir, "Fig4_RelativeStability_Frontier.png"), fig7, width = 12.6, height = 8.6, dpi = 300)
ggsave(file.path(fig_dir, "Fig4_RelativeStability_Frontier.pdf"), fig7, width = 12.6, height = 8.6)

# ==============================================================================
# 4. Main Table 3 & SI Fig S11: Limit Biomass Floors, Statutory Caps & Post-Collapse
# ==============================================================================
ices_df <- read.csv(file.path(results_dir, "ICES_Precautionary_and_PostCollapse.csv"), stringsAsFactors = FALSE)

exp_label_clean <- function(x) {
  case_when(
    grepl("^Baseline", x) ~ "Unconstrained baseline",
    grepl("^Coalition-only limit", x) ~ "Unilateral coalition limit floor (from year 10)",
    grepl("^Symmetric statutory", x) ~ "Symmetric statutory limit cap",
    grepl("^Coalition-only precautionary", x) ~ "Unilateral coalition precautionary threshold (sprat and cod)",
    grepl("^Composite", x) ~ "Composite 2023-2024 post-collapse stock",
    TRUE ~ "Persistent cod collapse and bycatch moratorium"
  )
}

tab7_out <- ices_df %>%
  transmute(
    `Policy or stock setting` = exp_label_clean(Experiment),
    `Climate regime` = scenario_map[Scenario],
    `Non-cooperation` = sprintf("%.1f", NC_Total_MEUR),
    `Full cooperation` = sprintf("%.1f", GC_Total_MEUR),
    `Conservation cost` = sprintf("%.1f", Prec_Cost_MEUR),
    `Cooperative gain` = sprintf("%.1f", Surplus_MEUR),
    `Poland gain` = sprintf("%.1f", PL_IR_MEUR),
    `Sweden gain` = sprintf("%.1f", SE_IR_MEUR),
    `Free-rider margin` = sprintf("%.1f", PFG_Slack_MEUR),
    `Denmark transfer` = sprintf("%.1f", Exact_Nuc_DK_Tr_MEUR),
    `Core stable` = ifelse(Delta_Core_NonEmpty, "Yes", "No")
  )
write_pipe_table(tab7_out, file.path(tbl_dir, "Table7_ICES_Precautionary_PostCollapse.md"))
tab3_main_out <- tab7_out %>% filter(`Policy or stock setting` != "Unconstrained baseline")
write_pipe_table(tab3_main_out, file.path(tbl_dir, "Table3_ICES_Precautionary_PostCollapse_Main.md"))

fig8_levels <- c(
  "Unconstrained baseline",
  "Unilateral coalition limit floor (from year 10)",
  "Symmetric statutory limit cap",
  "Composite 2023-2024 post-collapse stock",
  "Persistent cod collapse and bycatch moratorium"
)
fig8_sub <- ices_df %>%
  mutate(ExpClean = exp_label_clean(Experiment)) %>%
  filter(ExpClean %in% fig8_levels)
fig8_long <- rbind(
  data.frame(Experiment = fig8_sub$ExpClean, Scenario = fig8_sub$Scenario, Metric = "Cooperative welfare gain", Value = fig8_sub$Surplus_MEUR),
  data.frame(Experiment = fig8_sub$ExpClean, Scenario = fig8_sub$Scenario, Metric = "Free-rider core margin", Value = fig8_sub$PFG_Slack_MEUR)
) %>%
  mutate(
    Scenario = factor(scenario_map[Scenario], levels = unname(scenario_map), labels = unname(SCENARIO_AXIS_LABELS[unname(scenario_map)])),
    Experiment = factor(Experiment, levels = fig8_levels),
    Metric = factor(Metric, levels = c("Cooperative welfare gain", "Free-rider core margin"))
  )

fig8 <- ggplot(fig8_long, aes(x = Scenario, y = Value, fill = Experiment)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.72, alpha = BAR_ALPHA) +
  facet_wrap(~Metric, scales = "free_y") +
  geom_hline(yintercept = 0, linewidth = 0.45, color = "grey25") +
  scale_fill_manual(values = PAL_ICES) +
  scale_y_continuous(labels = label_number(accuracy = 1, big.mark = ",")) +
  labs(
    title = "Limit biomass rules, post-collapse initialization, and persistent cod collapse moratorium",
    x = "Climate regime",
    y = "Net present value (million 2012 euros)"
  ) +
  theme_pub() +
  guides(fill = guide_legend(nrow = 2)) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5), panel.spacing.x = grid::unit(0.45, "lines"))
ggsave(file.path(fig_dir, "FigS11_ICES_Precautionary_and_PostCollapse.png"), fig8, width = 10.8, height = 4.6, dpi = 300)
ggsave(file.path(fig_dir, "FigS11_ICES_Precautionary_and_PostCollapse.pdf"), fig8, width = 10.8, height = 4.6)

# ==============================================================================
# 5. SI Table S13 & Fig 5: CMIP6 Multi-Model Band & Closed-Loop HCR Continuation
# ==============================================================================
ssp_df <- read.csv(file.path(results_dir, "ISIMIP3b_SSP_Stability.csv"), stringsAsFactors = FALSE)
cod_clim_df <- read.csv(file.path(results_dir, "ISIMIP3b_CodCollapse_Stability.csv"), stringsAsFactors = FALSE)
idp_df <- read.csv(file.path(results_dir, "ISIMIP3b_IDP_Checkpoints.csv"), stringsAsFactors = FALSE)
gcm_band <- read.csv(file.path(results_dir, "ISIMIP3b_IDP_GCM_Band.csv"), stringsAsFactors = FALSE)
clim_traj <- read.csv("Data/isimip3b_baltic_climate_trajectories.csv", stringsAsFactors = FALSE)

tab8_main <- ssp_df %>%
  filter(GCM == "ENSEMBLE_MEAN") %>%
  transmute(
    `Warming pathway (2025-2100)` = ssp_map[Scenario],
    `2081-2100 temperature change` = sprintf("%+.2f", dT_2081_2100_C),
    `2081-2100 bottom salinity change (applied)` = sprintf("%+.2f", dS_2081_2100_psu),
    `Non-cooperation` = sprintf("%.1f", NC_Total_MEUR),
    `Full cooperation` = sprintf("%.1f", GC_Total_MEUR),
    `Cooperative gain` = sprintf("%.1f", Surplus_MEUR),
    `Poland gain` = sprintf("%.1f", PL_IR_MEUR),
    `Sweden gain` = sprintf("%.1f", SE_IR_MEUR),
    `Free-rider margin` = sprintf("%.1f", PFG_Slack_MEUR),
    `Denmark transfer` = sprintf("%.1f", Exact_Nuc_DK_Tr_MEUR),
    `Core stable` = ifelse(Delta_Core_NonEmpty, "Yes", "No")
  )

tab8_cod <- cod_clim_df %>%
  transmute(
    `Warming pathway (2025-2100)` = paste0(ssp_map[Scenario], ", persistent cod collapse and moratorium"),
    `2081-2100 temperature change` = sprintf("%+.2f", dT_2081_2100_C),
    `2081-2100 bottom salinity change (applied)` = sprintf("%+.2f", dS_2081_2100_psu),
    `Non-cooperation` = sprintf("%.1f", NC_Total_MEUR),
    `Full cooperation` = sprintf("%.1f", GC_Total_MEUR),
    `Cooperative gain` = sprintf("%.1f", Surplus_MEUR),
    `Poland gain` = sprintf("%.1f", PL_IR_MEUR),
    `Sweden gain` = sprintf("%.1f", SE_IR_MEUR),
    `Free-rider margin` = sprintf("%.1f", PFG_Slack_MEUR),
    `Denmark transfer` = sprintf("%.1f", Exact_Nuc_DK_Tr_MEUR),
    `Core stable` = ifelse(Delta_Core_NonEmpty, "Yes", "No")
  )

tab8_out <- bind_rows(tab8_main, tab8_cod)
write_pipe_table(tab8_out, file.path(tbl_dir, "Table8_ISIMIP3b_SSP_IDP.md"))

# Panel (a): Multi-GCM Spring SST Anomalies & Applied Bottom-Salinity Ramp vs. ESM Surface Salinity Stress Test
clim_ens <- clim_traj %>% filter(GCM == "ENSEMBLE_MEAN")
clim_indiv <- clim_traj %>%
  filter(GCM != "ENSEMBLE_MEAN") %>%
  group_by(Scenario, Year) %>%
  summarise(
    dT_min = min(dT_MAM_C), dT_max = max(dT_MAM_C),
    .groups = "drop"
  ) %>%
  left_join(clim_ens %>% select(Scenario, Year, dT_MAM_C, dS_JJA_psu), by = c("Scenario", "Year"))

var_t_lbl <- "Spring sea-surface temperature anomaly (degrees Celsius)"
var_s_lbl <- "Salinity anomaly: applied ramp vs. ESM surface (psu)"

temp_ribbons <- data.frame(
  Year = clim_indiv$Year,
  Variable = var_t_lbl,
  Series = ssp_map[clim_indiv$Scenario],
  Low = clim_indiv$dT_min,
  High = clim_indiv$dT_max,
  stringsAsFactors = FALSE
)

yrs_ramp <- 2025:2100
ramp_ribbon <- data.frame(
  Year = yrs_ramp,
  Variable = var_s_lbl,
  Series = "Applied bottom-salinity ramp (-0.4 psu; 0 to -1.0 bracket)",
  Low = -1.0 * (yrs_ramp - 2025) / 75,
  High = 0.0 * (yrs_ramp - 2025) / 75,
  stringsAsFactors = FALSE
)

temp_lines <- data.frame(
  Year = clim_indiv$Year,
  Variable = var_t_lbl,
  Series = ssp_map[clim_indiv$Scenario],
  Mean = clim_indiv$dT_MAM_C,
  Line_Type = "Primary forcing",
  stringsAsFactors = FALSE
)

ramp_line <- data.frame(
  Year = yrs_ramp,
  Variable = var_s_lbl,
  Series = "Applied bottom-salinity ramp (-0.4 psu; 0 to -1.0 bracket)",
  Mean = -0.4 * (yrs_ramp - 2025) / 75,
  Line_Type = "Primary forcing",
  stringsAsFactors = FALSE
)

esm_surf_lines <- data.frame(
  Year = clim_indiv$Year,
  Variable = var_s_lbl,
  Series = ssp_map[clim_indiv$Scenario],
  Mean = clim_indiv$dS_JJA_psu,
  Line_Type = "ESM sea-surface salinity (stress test only)",
  stringsAsFactors = FALSE
)

series_lvls <- c(
  unname(ssp_map),
  "Applied bottom-salinity ramp (-0.4 psu; 0 to -1.0 bracket)"
)
var_lvls <- c(var_t_lbl, var_s_lbl)
lt_lvls <- c("Primary forcing", "ESM sea-surface salinity (stress test only)")

clim_ribbons <- bind_rows(temp_ribbons, ramp_ribbon) %>%
  mutate(
    Series = factor(Series, levels = series_lvls),
    Variable = factor(Variable, levels = var_lvls)
  )
clim_lines <- bind_rows(temp_lines, ramp_line, esm_surf_lines) %>%
  mutate(
    Series = factor(Series, levels = series_lvls),
    Variable = factor(Variable, levels = var_lvls),
    Line_Type = factor(Line_Type, levels = lt_lvls)
  )

ssp_pal <- c(
  "Low warming pathway" = PAL_ACADEMIC[["teal"]],
  "Intermediate warming pathway" = PAL_ACADEMIC[["blue"]],
  "High warming pathway" = PAL_ACADEMIC[["vermilion"]],
  "Applied bottom-salinity ramp (-0.4 psu; 0 to -1.0 bracket)" = PAL_ACADEMIC[["navy"]]
)

fig9_a <- ggplot() +
  geom_ribbon(data = clim_ribbons, aes(x = Year, ymin = Low, ymax = High, fill = Series), alpha = 0.16, color = NA) +
  geom_line(data = clim_lines, aes(x = Year, y = Mean, color = Series, linetype = Line_Type), linewidth = 0.95) +
  facet_wrap(~Variable, scales = "free_y", nrow = 1) +
  scale_color_manual(values = ssp_pal) +
  scale_fill_manual(values = ssp_pal, guide = "none") +
  scale_linetype_manual(values = c("Primary forcing" = "solid", "ESM sea-surface salinity (stress test only)" = "dashed")) +
  scale_x_continuous(breaks = seq(2025, 2100, by = 25)) +
  labs(
    title = "Baltic Sea hydrographic forcing: uncorrected ISIMIP3b temperature and applied bottom-salinity ramp (2025-2100)",
    subtitle = "Left: three-model SST ensemble means (min-max shaded). Right: central -0.4 psu bottom ramp (0 to -1.0 bracket shaded) vs. dashed ESM sea-surface salinity (stress test only)",
    x = "Projection year",
    y = "Anomaly vs.\n1975-2010 mean"
  ) +
  theme_pub() +
  theme_stack_top() +
  theme(
    legend.text = element_text(size = 9.4),
    legend.key.width = grid::unit(1.6, "lines"),
    legend.spacing.y = grid::unit(0.05, "lines")
  ) +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 1))

# Panel (b): Continuation Core Stability with Individual-Model Band & Closed-Loop Feedback
indiv_band <- gcm_band %>%
  filter(Series %in% c("gfdl-esm4", "ipsl-cm6a-lr", "mpi-esm1-2-hr")) %>%
  group_by(Scenario, Checkpoint_Year) %>%
  summarise(
    Band_Min = min(Cont_PFG_Slack_MEUR),
    Band_Max = max(Cont_PFG_Slack_MEUR),
    .groups = "drop"
  ) %>%
  mutate(Scenario_Label = factor(ssp_map[Scenario], levels = unname(ssp_map)))

idp_lines <- rbind(
  data.frame(
    Scenario = idp_df$Scenario,
    Checkpoint_Year = idp_df$Checkpoint_Year,
    Series = "Open-loop continuation core margin (ensemble mean)",
    Margin_MEUR = idp_df$Cont_PFG_Slack_MEUR,
    stringsAsFactors = FALSE
  ),
  data.frame(
    Scenario = gcm_band$Scenario[gcm_band$Series == "ENSEMBLE_MEAN_HCR"],
    Checkpoint_Year = gcm_band$Checkpoint_Year[gcm_band$Series == "ENSEMBLE_MEAN_HCR"],
    Series = "Closed-loop biomass feedback continuation margin",
    Margin_MEUR = gcm_band$Cont_PFG_Slack_MEUR[gcm_band$Series == "ENSEMBLE_MEAN_HCR"],
    stringsAsFactors = FALSE
  ),
  data.frame(
    Scenario = idp_df$Scenario,
    Checkpoint_Year = idp_df$Checkpoint_Year,
    Series = "Fixed initial payment stability margin",
    Margin_MEUR = idp_df$Static_Min_vs_FR_MEUR,
    stringsAsFactors = FALSE
  )
) %>%
  mutate(
    Scenario_Label = factor(ssp_map[Scenario], levels = unname(ssp_map)),
    Series = factor(Series, levels = c(
      "Open-loop continuation core margin (ensemble mean)",
      "Closed-loop biomass feedback continuation margin",
      "Fixed initial payment stability margin"
    ))
  )

idp3_pal <- c(
  "Open-loop continuation core margin (ensemble mean)" = PAL_ACADEMIC[["navy"]],
  "Closed-loop biomass feedback continuation margin" = PAL_ACADEMIC[["teal"]],
  "Fixed initial payment stability margin" = PAL_ACADEMIC[["vermilion"]]
)
idp3_lty <- c(
  "Open-loop continuation core margin (ensemble mean)" = "solid",
  "Closed-loop biomass feedback continuation margin" = "twodash",
  "Fixed initial payment stability margin" = "dashed"
)
idp3_shp <- c(
  "Open-loop continuation core margin (ensemble mean)" = 16,
  "Closed-loop biomass feedback continuation margin" = 15,
  "Fixed initial payment stability margin" = 17
)

fig9_b <- ggplot() +
  geom_ribbon(data = indiv_band, aes(x = Checkpoint_Year, ymin = Band_Min, ymax = Band_Max),
              fill = PAL_ACADEMIC[["blue"]], alpha = 0.16) +
  geom_hline(yintercept = 0, linewidth = 0.5, color = "grey25") +
  geom_line(data = idp_lines, aes(x = Checkpoint_Year, y = Margin_MEUR, color = Series, linetype = Series), linewidth = 1.0) +
  geom_point(data = idp_lines, aes(x = Checkpoint_Year, y = Margin_MEUR, color = Series, shape = Series), size = 2.4) +
  facet_wrap(~Scenario_Label, nrow = 1) +
  scale_color_manual(values = idp3_pal) +
  scale_linetype_manual(values = idp3_lty) +
  scale_shape_manual(values = idp3_shp) +
  scale_x_continuous(breaks = seq(2025, 2085, by = 15)) +
  scale_y_continuous(labels = label_number(accuracy = 1, big.mark = ",")) +
  labs(
    title = "Decadal continuation stability from 2025 to 2085 across open-loop and closed-loop feedback rules",
    subtitle = "Blue shaded band indicates minimum-to-maximum open-loop continuation spread across the three individual Earth system models",
    x = "Decadal continuation checkpoint year",
    y = "Continuation margin\n(million 2012 euros)"
  ) +
  theme_pub() +
  theme_stack_bottom() +
  theme(
    legend.text = element_text(size = 9.5),
    legend.spacing.y = grid::unit(0.05, "lines")
  ) +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

fig9 <- (fig9_a / fig9_b) +
  plot_layout(heights = c(0.92, 1.08)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")", theme = patchwork_tag_theme())
ggsave(file.path(fig_dir, "Fig5_ISIMIP3b_Transient_IDP.png"), fig9, width = 12.6, height = 7.7, dpi = 300)
ggsave(file.path(fig_dir, "Fig5_ISIMIP3b_Transient_IDP.pdf"), fig9, width = 12.6, height = 7.7)

# ==============================================================================
# 6. Main Table 4, SI Table S14 & Fig 6: Proposition 2 Horizon Curves & Budgets
# ==============================================================================
oecd_all <- read.csv(file.path(results_dir, "OECD_Fiscal_and_Subsidy_Distortion.csv"), stringsAsFactors = FALSE)
oecd_sum <- read.csv("Data/oecd_fse_baltic_summary.csv", stringsAsFactors = FALSE)
oecd_defl <- c(DK = 1.0489, PL = 1.0768, SE = 1.0768)
fse_tot_real <- setNames(oecd_sum$Total_FSE_MEUR_yr, oecd_sum$Country)[c("DK", "PL", "SE")] / oecd_defl

case_clean <- function(analysis, regime) {
  case_when(
    analysis == "Fiscal Feasibility" & grepl("^Historical", regime) ~ "Historical prices (2012 euros)",
    analysis == "Fiscal Feasibility" & grepl("^Baltic", regime) ~ "Baltic dockside (2020-2024, 2012 euros, 1.20 times cost)",
    analysis == "Fiscal Feasibility" & grepl("^Matched", regime) ~ "Matched aggregate port prices (2020-2021, 2012 euros)",
    analysis == "Baltic-attributed OECD subsidy" ~ "Baltic fisheries public cost subsidy",
    analysis == "Stylized cost subsidy (15% uniform)" ~ "Stylized cost subsidy (15% reduction)",
    TRUE ~ "Stylized cost subsidy (30% reduction)"
  )
}

tab9_out <- oecd_all %>%
  mutate(
    Case_Clean = case_clean(Analysis, Regime),
    Case_Ord = match(Case_Clean, c(
      "Historical prices (2012 euros)",
      "Baltic dockside (2020-2024, 2012 euros, 1.20 times cost)",
      "Matched aggregate port prices (2020-2021, 2012 euros)",
      "Baltic fisheries public cost subsidy",
      "Stylized cost subsidy (15% reduction)",
      "Stylized cost subsidy (30% reduction)"
    ))
  ) %>%
  arrange(Case_Ord, match(Scenario, c("BS", "S1", "S2"))) %>%
  transmute(
    `Price or subsidy setting` = Case_Clean,
    `Climate regime` = scenario_map[Scenario],
    `Cooperative gain` = sprintf("%.1f", Surplus_MEUR),
    `Free-rider margin` = sprintf("%.1f", PFG_Slack_MEUR),
    `Denmark annual flow` = sprintf("%.1f", Front15_DK_MEUR_yr),
    `Poland annual flow` = sprintf("%.1f", Front15_PL_MEUR_yr),
    `Sweden annual flow` = sprintf("%.1f", Front15_SE_MEUR_yr),
    `Denmark flow vs. support` = sprintf("%+.1f%%", ifelse(Front15_DK_MEUR_yr < 0, -DK_Front15_Pct_FSE, DK_Front15_Pct_FSE)),
    `Poland flow vs. support` = sprintf("%+.1f%%", ifelse(Front15_PL_MEUR_yr < 0, -PL_Front15_Pct_FSE, PL_Front15_Pct_FSE)),
    `Sweden flow vs. support` = sprintf("%+.1f%%", ifelse(Front15_SE_MEUR_yr < 0, -SE_Front15_Pct_FSE, SE_Front15_Pct_FSE)),
    `Core stable` = ifelse(Delta_Core_NonEmpty & Front15_Core_Feasible, "Yes", ifelse(Delta_Core_NonEmpty, "Escrow only", "No"))
  )
write_pipe_table(tab9_out, file.path(tbl_dir, "Table9_OECD_Fiscal_Subsidies.md"))
tab4_main_out <- tab9_out %>% filter(!grepl("^Stylized cost subsidy", `Price or subsidy setting`))
write_pipe_table(tab4_main_out, file.path(tbl_dir, "Table4_OECD_Fiscal_Subsidies_Main.md"))

curves_df <- read.csv(file.path(results_dir, "Cash_Balanced_Horizon_Curves.csv"), stringsAsFactors = FALSE) %>%
  mutate(
    Climate_Label = factor(scenario_map[Scenario], levels = unname(scenario_map)),
    Price_Label = factor(
      case_when(
        grepl("^Historical", Regime) ~ "Historical prices (2012 euros)",
        grepl("^Baltic", Regime) ~ "Baltic dockside (2020-2024, 2012 euros)",
        TRUE ~ "Matched aggregate port prices (2020-2021, 2012 euros)"
      ),
      levels = PRICE_LEVELS
    )
  )

kmax_pts <- curves_df %>%
  group_by(Climate_Label, Price_Label) %>%
  summarise(
    K_max = max(c(0L, K_Years[Core_Feasible])),
    .groups = "drop"
  ) %>%
  filter(K_max > 0) %>%
  mutate(
    Label_Text = paste0(K_max, " years"),
    Y_Nudge = case_when(
      K_max == 12 ~ -42,
      K_max == 44 ~ -42,
      K_max == 33 ~ -46,
      TRUE ~ 28
    ),
    X_Nudge = ifelse(K_max == 33, -9, 0)
  )

fig10_a <- ggplot(curves_df, aes(x = K_Years, y = Equal_Margin_MEUR, color = Price_Label, linetype = Price_Label)) +
  geom_hline(yintercept = 0, linewidth = 0.5, color = "grey25") +
  geom_vline(xintercept = 15, linetype = "dotted", color = "grey45", linewidth = 0.5) +
  geom_line(linewidth = 1.0) +
  geom_vline(data = kmax_pts, aes(xintercept = K_max, color = Price_Label), linetype = "dashed", linewidth = 0.5, alpha = 0.65, show.legend = FALSE) +
  geom_point(data = kmax_pts, aes(x = K_max, y = 0, color = Price_Label), size = 2.6, inherit.aes = FALSE, show.legend = FALSE) +
  ggrepel::geom_text_repel(
    data = kmax_pts,
    aes(x = K_max, y = 0, label = Label_Text, color = Price_Label),
    size = 2.8, nudge_x = kmax_pts$X_Nudge, nudge_y = kmax_pts$Y_Nudge, segment.size = 0.25, seed = 2026, show.legend = FALSE
  ) +
  facet_wrap(~Climate_Label, nrow = 1) +
  scale_color_manual(values = PAL_PRICE) +
  scale_linetype_manual(values = LTY_PRICE) +
  scale_x_continuous(breaks = c(1, 15, 30, 45, 60, 81)) +
  scale_y_continuous(labels = label_number(accuracy = 1, big.mark = ",")) +
  labs(
    title = "Proposition 2 annually balanced horizon decay of the equalized free-rider margin",
    subtitle = "Points and labels mark maximum sustainable flat transfer durations where the equalized margin crosses zero; vertical dotted line marks 15 years",
    x = "Flat annual transfer duration (years)",
    y = "Equalized annually balanced margin\n(million 2012 euros)"
  ) +
  theme_pub() +
  theme_stack_top() +
  theme(legend.text = element_text(size = 9.5))

fig10_b_data <- oecd_all %>%
  filter(Analysis == "Fiscal Feasibility") %>%
  select(Regime, Scenario, Front15_DK_MEUR_yr, Front15_PL_MEUR_yr, Front15_SE_MEUR_yr,
         Escrow81_DK_MEUR_yr, Escrow81_PL_MEUR_yr, Escrow81_SE_MEUR_yr)

make_s6_block <- function(sched_label, dk_col, pl_col, se_col) {
  rbind(
    data.frame(Regime = fig10_b_data$Regime, Scenario = fig10_b_data$Scenario, Country = "Denmark", Schedule = sched_label, Value = abs(fig10_b_data[[dk_col]])),
    data.frame(Regime = fig10_b_data$Regime, Scenario = fig10_b_data$Scenario, Country = "Poland", Schedule = sched_label, Value = abs(fig10_b_data[[pl_col]])),
    data.frame(Regime = fig10_b_data$Regime, Scenario = fig10_b_data$Scenario, Country = "Sweden", Schedule = sched_label, Value = abs(fig10_b_data[[se_col]]))
  )
}

fig10_b_long <- rbind(
  make_s6_block("15-year annually balanced", "Front15_DK_MEUR_yr", "Front15_PL_MEUR_yr", "Front15_SE_MEUR_yr"),
  make_s6_block("Capitalized 81-year escrow", "Escrow81_DK_MEUR_yr", "Escrow81_PL_MEUR_yr", "Escrow81_SE_MEUR_yr")
) %>%
  mutate(
    Scenario = factor(scenario_map[Scenario], levels = unname(scenario_map), labels = unname(SCENARIO_AXIS_LABELS[unname(scenario_map)])),
    Country_Role = factor(
      Country,
      levels = COUNTRY_LEVELS,
      labels = c(
        "Denmark (payer outflow versus support)",
        "Poland (recipient inflow versus support)",
        "Sweden (recipient inflow versus support)"
      )
    ),
    Price_Label = case_when(
      grepl("^Historical", Regime) ~ "Historical (2012 euros)",
      grepl("^Baltic", Regime) ~ "Baltic dockside (2020-2024)",
      TRUE ~ "Aggregate ports (2020-2021)"
    ),
    Bar_Group = factor(paste(Price_Label, Schedule, sep = " - "), levels = S6_LEVELS)
  )

fse_ref <- data.frame(
  Country_Role = factor(
    c(
      "Denmark (payer outflow versus support)",
      "Poland (recipient inflow versus support)",
      "Sweden (recipient inflow versus support)"
    ),
    levels = c(
      "Denmark (payer outflow versus support)",
      "Poland (recipient inflow versus support)",
      "Sweden (recipient inflow versus support)"
    )
  ),
  FSE = c(fse_tot_real[["DK"]], fse_tot_real[["PL"]], fse_tot_real[["SE"]])
)

fig10_b <- ggplot(fig10_b_long, aes(x = Scenario, y = Value, fill = Bar_Group)) +
  geom_col(position = position_dodge(width = 0.82), width = 0.72, alpha = BAR_ALPHA) +
  geom_hline(data = fse_ref, aes(yintercept = FSE), linetype = "dashed", color = PAL_ACADEMIC[["vermilion"]], linewidth = 0.75) +
  facet_wrap(~Country_Role, scales = "free_y") +
  scale_fill_manual(values = PAL_S6, drop = FALSE) +
  scale_y_continuous(labels = label_number(accuracy = 1, big.mark = ","), expand = expansion(mult = c(0.02, 0.08))) +
  labs(
    title = "Payer fiscal burden and recipient transfer inflows relative to national fisheries support budgets",
    subtitle = "Denmark bars show payer fiscal outflows; Poland and Sweden bars show sectoral inflows (dashed vermilion lines show observed national support budgets)",
    x = "Climate regime",
    y = "Annual transfer flow or budget\n(million 2012 euros)"
  ) +
  theme_pub() +
  theme_stack_bottom() +
  guides(fill = guide_legend(nrow = 3)) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.text = element_text(size = 9.4),
    legend.key.height = grid::unit(0.85, "lines"),
    legend.spacing.y = grid::unit(0.05, "lines")
  )

fig10 <- (fig10_a / fig10_b) +
  plot_layout(heights = c(0.92, 1.08)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")", theme = patchwork_tag_theme())
ggsave(file.path(fig_dir, "Fig6_Proposition2_Horizon_and_Fiscal.png"), fig10, width = 12.6, height = 8.6, dpi = 300)
ggsave(file.path(fig_dir, "Fig6_Proposition2_Horizon_and_Fiscal.pdf"), fig10, width = 12.6, height = 8.6)

# ==============================================================================
# 7. SI Fig S8: Stochastic Density + Empirical Cumulative Distribution Tail Risk
# ==============================================================================
mc_draws <- read.csv(file.path(results_dir, "Stochastic_MC_Draws.csv"), stringsAsFactors = FALSE) %>%
  mutate(
    Climate_Label = factor(scenario_map[Scenario], levels = unname(scenario_map)),
    Mode_Label = factor(
      ifelse(Control_Mode == "Open_Loop", "Open-loop constant mortality", "Closed-loop biomass feedback rule"),
      levels = c("Open-loop constant mortality", "Closed-loop biomass feedback rule")
    )
  )

mode_pal <- c(
  "Open-loop constant mortality" = PAL_ACADEMIC[["navy"]],
  "Closed-loop biomass feedback rule" = PAL_ACADEMIC[["teal"]]
)

figs5_a <- ggplot(mc_draws, aes(x = Climate_Label, y = PFG_Slack_MEUR, fill = Mode_Label, color = Mode_Label)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = PAL_ACADEMIC[["vermilion"]], linewidth = 0.6) +
  geom_violin(position = position_dodge(width = 0.78), width = 0.72, trim = FALSE, alpha = 0.28, linewidth = 0.5) +
  geom_boxplot(position = position_dodge(width = 0.78), width = 0.18, alpha = 0.85, outlier.size = 1.0, color = "#111111") +
  scale_fill_manual(values = mode_pal) +
  scale_color_manual(values = mode_pal) +
  scale_x_discrete(labels = SCENARIO_AXIS_LABELS) +
  scale_y_continuous(labels = label_number(accuracy = 1, big.mark = ",")) +
  labs(
    title = "Distribution of free-rider core margin across 200 random shock realizations",
    x = "Climate regime",
    y = "Free-rider core margin\n(million 2012 euros)"
  ) +
  theme_pub() +
  theme_stack_top() +
  theme(legend.position = "none")

figs5_b <- ggplot(mc_draws, aes(x = PFG_Slack_MEUR, color = Mode_Label, linetype = Mode_Label)) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = 0, ymax = 1, fill = PAL_ACADEMIC[["vermilion"]], alpha = 0.10) +
  geom_vline(xintercept = 0, linetype = "dashed", color = PAL_ACADEMIC[["vermilion"]], linewidth = 0.55) +
  stat_ecdf(geom = "step", linewidth = 0.95) +
  facet_wrap(~Climate_Label, nrow = 1, scales = "free_x") +
  scale_color_manual(values = mode_pal) +
  scale_linetype_manual(values = c("Open-loop constant mortality" = "solid", "Closed-loop biomass feedback rule" = "twodash")) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_x_continuous(labels = label_number(accuracy = 1, big.mark = ",")) +
  labs(
    title = "Empirical cumulative distribution and negative empty core tail risk",
    subtitle = "Shaded red region indicates realizations with negative free-rider core margins (empty core)",
    x = "Free-rider core margin (million 2012 euros)",
    y = "Cumulative probability"
  ) +
  theme_pub() +
  theme_stack_bottom()

figs5 <- (figs5_a / figs5_b) +
  plot_layout(heights = c(0.92, 0.95)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")", theme = patchwork_tag_theme())
ggsave(file.path(fig_dir, "FigS8_Stochastic_PFG_Robustness.png"), figs5, width = 12.2, height = 7.4, dpi = 300)
ggsave(file.path(fig_dir, "FigS8_Stochastic_PFG_Robustness.pdf"), figs5, width = 12.2, height = 7.4)

# ==============================================================================
# 8. SI Fig S9: External Mortality 2D Phase & 30-Draw Re-Optimized Nash Check
# ==============================================================================
phase_ext <- phase_all %>% filter(Surface == "Discount_vs_ExternalF")
ext_fine <- do.call(rbind, lapply(names(scenario_map), function(sc) {
  sub <- phase_ext %>% filter(Scenario == sc) %>% mutate(Delta_PL_Pct = 100 * Delta_PL)
  up <- upsample_phase_grid(sub, "Delta_PL_Pct", "X2_Value", "PFG_Slack_MEUR", nx = 90, ny = 90)
  up$Climate_Label <- scenario_map[[sc]]
  up
})) %>%
  mutate(Climate_Label = factor(Climate_Label, levels = unname(scenario_map)))

ext_star_df <- data.frame(
  Delta_PL_Pct = 5.3,
  X2_Value = 0.008,
  Climate_Label = factor(unname(scenario_map), levels = unname(scenario_map))
)

figs6_a <- ggplot(ext_fine, aes(x = Delta_PL_Pct, y = X2_Value)) +
  geom_raster(aes(fill = PFG_Slack_MEUR), interpolate = TRUE) +
  geom_contour(aes(z = PFG_Slack_MEUR), breaks = 0, color = "#111111", linewidth = 0.85) +
  geom_hline(yintercept = 0.10, linetype = "dotted", color = "grey25", linewidth = 0.5) +
  geom_point(data = ext_star_df, aes(x = Delta_PL_Pct, y = X2_Value),
             shape = 8, size = 3.2, stroke = 1.0, color = "#111111", inherit.aes = FALSE) +
  facet_wrap(~Climate_Label, nrow = 1) +
  scale_fill_phase_balmar(limits = c(-70, 180)) +
  scale_x_continuous(breaks = c(3.7, 4.4, 5.1, 5.8), labels = function(x) sprintf("%.1f%%", x), expand = c(0, 0)) +
  scale_y_continuous(breaks = c(0.00, 0.06, 0.12, 0.18, 0.24), labels = label_number(accuracy = 0.02), expand = c(0, 0)) +
  labs(
    title = "Two-dimensional stability phase boundary across discount rate differential and non-coalition fishing mortality",
    subtitle = "Solid black curve marks the zero free-rider core threshold; dotted horizontal line marks historical external fleet benchmark (0.10)",
    x = "Poland discount rate (Denmark held at 3.5%; Sweden scales proportionally)",
    y = "External Baltic fishing mortality"
  ) +
  theme_pub() +
  theme_stack_top() +
  theme(
    panel.spacing.x = grid::unit(0.40, "lines"),
    legend.title = element_text(size = 9.8, vjust = 0.8),
    legend.key.width = grid::unit(3.0, "lines")
  )

reopt_df <- read.csv(file.path(results_dir, "Stochastic_Reopt_Check.csv"), stringsAsFactors = FALSE) %>%
  mutate(Climate_Label = factor(scenario_map[Scenario], levels = unname(scenario_map)))

figs6_b <- ggplot(reopt_df, aes(x = Fixed_PFG_Slack_MEUR, y = Reopt_PFG_Slack_MEUR, color = Climate_Label, shape = Climate_Label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.6) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey45") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey45") +
  geom_point(size = 2.8, alpha = 0.9) +
  facet_wrap(~Climate_Label, nrow = 1, scales = "free") +
  scale_color_manual(values = clim_pal) +
  scale_shape_manual(values = clim_shp) +
  scale_x_continuous(labels = label_number(accuracy = 1)) +
  scale_y_continuous(labels = label_number(accuracy = 1)) +
  labs(
    title = "Fixed-strategy evaluation versus individual realization re-optimized Nash equilibrium audit (30 draws)",
    subtitle = "All 30 re-optimized stochastic games retain strictly positive free-rider core margins across all three climates",
    x = "Fixed open-loop strategy margin (million 2012 euros)",
    y = "Re-optimized individual margin\n(million 2012 euros)"
  ) +
  theme_pub() +
  theme_stack_bottom()

figs6 <- (figs6_a / figs6_b) +
  plot_layout(heights = c(1.0, 0.92)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")", theme = patchwork_tag_theme())
ggsave(file.path(fig_dir, "FigS9_External_Mortality_Phase_and_Reopt.png"), figs6, width = 12.6, height = 7.7, dpi = 300)
ggsave(file.path(fig_dir, "FigS9_External_Mortality_Phase_and_Reopt.pdf"), figs6, width = 12.6, height = 7.7)

# ==============================================================================
# 9. SI Fig S10: Hard-Zero vs Smooth Refuge vs Closed-Loop Feedback Biomass Paths
# ==============================================================================
cat("Computing full-cooperation biomass dynamics for Fig S10...\n")
sols_base <- read.csv(file.path(results_dir, "Coalition_Solutions.csv"), stringsAsFactors = FALSE)
set.seed(2026)

# Reconstruct smooth refuge and closed-loop feedback GC solutions concisely from verified sensitivities
refuge_sols <- list(); hcr_sols_s7 <- list()
for (sc in names(SCENARIO_PARAMS)) {
  p <- SCENARIO_PARAMS[[sc]]
  r_gc <- sols_base %>% filter(Scenario == sc, Structure == "GC") %>% slice(1)
  x0_gc <- c(r_gc$Fs_DK, r_gc$Fs_PL, r_gc$Fs_SE, r_gc$Fh_DK, r_gc$Fh_PL, r_gc$Fh_SE, r_gc$Fc_DK, r_gc$Fc_PL, r_gc$Fc_SE)
  refuge_sols[[sc]] <- optim(x0_gc, function(v) Prof(v, "All", Tdif = p$Tdif, Sdif = p$Sdif, bio_floor_mode = "soft_recovery") / 1e9,
                             method = "L-BFGS-B", lower = rep(0, 9), upper = rep(1, 9), control = list(fnscale = -1, maxit = 400))$par
  hcr_sols_s7[[sc]] <- optim(x0_gc, function(v) Prof(v, "All", Tdif = p$Tdif, Sdif = p$Sdif, hcr_mode = "hockey_stick") / 1e9,
                             method = "L-BFGS-B", lower = rep(0, 9), upper = rep(1, 9), control = list(fnscale = -1, maxit = 400))$par
}

s7_rows <- list()
yrs <- 0:80
for (sc in names(SCENARIO_PARAMS)) {
  p <- SCENARIO_PARAMS[[sc]]
  r_gc <- sols_base %>% filter(Scenario == sc, Structure == "GC") %>% slice(1)
  x_hz <- c(r_gc$Fs_DK, r_gc$Fs_PL, r_gc$Fs_SE, r_gc$Fh_DK, r_gc$Fh_PL, r_gc$Fh_SE, r_gc$Fc_DK, r_gc$Fc_PL, r_gc$Fc_SE)
  ssb_hz <- simulate_biomass(x_hz, Td = p$Tdif, Sd = p$Sdif, t_max = 80, bio_floor_mode = "hard_zero", hcr_mode = "constant")
  ssb_rf <- simulate_biomass(refuge_sols[[sc]], Td = p$Tdif, Sd = p$Sdif, t_max = 80, bio_floor_mode = "soft_recovery", hcr_mode = "constant")
  ssb_hc <- simulate_biomass(hcr_sols_s7[[sc]], Td = p$Tdif, Sd = p$Sdif, t_max = 80, bio_floor_mode = "hard_zero", hcr_mode = "hockey_stick")

  add_mat <- function(mat, lbl) {
    do.call(rbind, lapply(1:3, function(k) {
      data.frame(
        Year = yrs,
        Biomass_Mt = as.numeric(mat[k, ]) / 1e9,
        Species = SPECIES_LEVELS[k],
        Climate_Label = scenario_map[[sc]],
        Model_Rule = lbl,
        stringsAsFactors = FALSE
      )
    }))
  }
  s7_rows[[length(s7_rows) + 1]] <- add_mat(ssb_hz, "Hard truncation at zero (baseline)")
  s7_rows[[length(s7_rows) + 1]] <- add_mat(ssb_rf, "Smooth stock-recovery refuge")
  s7_rows[[length(s7_rows) + 1]] <- add_mat(ssb_hc, "Closed-loop biomass feedback rule")
}

s7_df <- bind_rows(s7_rows) %>%
  mutate(
    Species = factor(Species, levels = SPECIES_LEVELS),
    Climate_Label = factor(Climate_Label, levels = unname(scenario_map)),
    Model_Rule = factor(Model_Rule, levels = c(
      "Hard truncation at zero (baseline)",
      "Smooth stock-recovery refuge",
      "Closed-loop biomass feedback rule"
    ))
  )

blim_ref_s7 <- data.frame(
  Species = factor(SPECIES_LEVELS, levels = SPECIES_LEVELS),
  Blim_Mt = c(0.459000, 0.6972477, 0.1330345)
)

figs7 <- ggplot(s7_df, aes(x = Year, y = Biomass_Mt, color = Model_Rule, linetype = Model_Rule)) +
  geom_hline(data = blim_ref_s7, aes(yintercept = Blim_Mt), linetype = "dotted", color = "grey35", linewidth = 0.55) +
  geom_line(linewidth = 0.95) +
  facet_grid(Species ~ Climate_Label, scales = "free_y") +
  scale_color_manual(values = c(
    "Hard truncation at zero (baseline)" = PAL_ACADEMIC[["navy"]],
    "Smooth stock-recovery refuge" = PAL_ACADEMIC[["blue"]],
    "Closed-loop biomass feedback rule" = PAL_ACADEMIC[["teal"]]
  )) +
  scale_linetype_manual(values = c(
    "Hard truncation at zero (baseline)" = "solid",
    "Smooth stock-recovery refuge" = "dashed",
    "Closed-loop biomass feedback rule" = "twodash"
  )) +
  scale_x_continuous(breaks = seq(0, 80, by = 20)) +
  labs(
    title = "Cooperative spawning stock biomass paths under zero truncation, smooth refuge, and closed-loop feedback",
    subtitle = "Horizontal dotted lines indicate single-species limit spawning biomass thresholds",
    x = "Simulation year",
    y = "Spawning stock biomass (million metric tons)"
  ) +
  theme_pub()
ggsave(file.path(fig_dir, "FigS10_ZeroStock_and_HCR_Dynamics.png"), figs7, width = 11.4, height = 6.8, dpi = 300)
ggsave(file.path(fig_dir, "FigS10_ZeroStock_and_HCR_Dynamics.pdf"), figs7, width = 11.4, height = 6.8)

# Purge any stale figure files outside the canonical 6 Main + 11 SI figure stems
canonical_stems <- c(
  "Fig1_Simplex_and_Side_Payments",
  "Fig2_Biomass_Trajectories_NC_vs_GC",
  "Fig3_Sensitivity_Phase_Atlas",
  "Fig4_RelativeStability_Frontier",
  "Fig5_ISIMIP3b_Transient_IDP",
  "Fig6_Proposition2_Horizon_and_Fiscal",
  "FigS1_Total_NPV_by_Structure",
  "FigS2_National_Payoffs_and_Gains",
  "FigS3_Fishing_Mortalities_NC_vs_GC",
  "FigS4_Biomass_Trajectories_All_Structures",
  "FigS5_Landings_Trajectories_All_Structures",
  "FigS6_Cumulative_Total_NPV_All_Structures",
  "FigS7_Cumulative_NPV_ByCountry_All_Structures",
  "FigS8_Stochastic_PFG_Robustness",
  "FigS9_External_Mortality_Phase_and_Reopt",
  "FigS10_ZeroStock_and_HCR_Dynamics",
  "FigS11_ICES_Precautionary_and_PostCollapse"
)
allowed_files <- as.vector(outer(canonical_stems, c(".png", ".pdf"), paste0))
existing_figs <- list.files(fig_dir, pattern = "^Fig.*\\.(png|pdf)$", full.names = FALSE)
stale_figs <- setdiff(existing_figs, allowed_files)
if (length(stale_figs) > 0) file.remove(file.path(fig_dir, stale_figs))

cat("Regenerated abbreviation-free Main/SI Tables and canonical Figures Fig1-Fig6 and FigS1-FigS11.\n")

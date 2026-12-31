#!/usr/bin/env Rscript
# 04_Generate_Supporting_Info.R
# Generates abbreviation-free Supporting Information tables (TableS1-S4, S6-S8),
# Results/All_Scenarios_Nucleolus_Audit.csv, and FigS3_Fishing_Mortalities_NC_vs_GC.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(scales)
})

get_script_path <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) return(normalizePath(sub("^--file=", "", file_arg[1])))
  if (!is.null(sys.frame(1)$ofile)) return(normalizePath(sys.frame(1)$ofile))
  NULL
}

script_path <- get_script_path()
script_dir <- if (!is.null(script_path)) dirname(script_path) else getwd()
project_dir <- normalizePath(file.path(script_dir, ".."))
setwd(project_dir)

source("Code/00_Model_Core.R")
source("Code/00_Plot_Theme.R")

results_dir <- file.path(project_dir, "Results")
fig_dir <- file.path(results_dir, "Figures")
tbl_dir <- file.path(results_dir, "Tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

solutions <- read.csv(file.path(results_dir, "Coalition_Solutions.csv"), check.names = FALSE)
stability <- read.csv(file.path(results_dir, "Stability_Diagnostics.csv"), check.names = FALSE)

scenario_labels <- SCENARIO_LABELS
format_f <- function(x) sprintf("%.3f", round(x, 3) + 0)
format_eur_millions <- function(x) sprintf("%.1f", round(x / 1e6, 1) + 0)

build_x_vector <- function(row_df) {
  c(row_df$Fs_DK, row_df$Fs_PL, row_df$Fs_SE, row_df$Fh_DK, row_df$Fh_PL, row_df$Fh_SE, row_df$Fc_DK, row_df$Fc_PL, row_df$Fc_SE)
}

extract_structure_solution <- function(sc, st) {
  row <- solutions %>% filter(Scenario == sc, Structure == st) %>% slice(1)
  if (nrow(row) != 1) stop("Expected one solution row for ", sc, " / ", st)
  build_x_vector(row)
}

## Table S1: Fleet-level net present values
fleet_levels <- data.frame(
  Country = c("Denmark", "Denmark", "Poland", "Poland", "Sweden", "Sweden"),
  `Fleet segment` = c("Sprat and herring fleet", "Cod fleet", "Sprat and herring fleet", "Cod fleet", "Sprat and herring fleet", "Cod fleet"),
  Key = c("DK_Pelagic", "DK_Cod", "PL_Pelagic", "PL_Cod", "SE_Pelagic", "SE_Cod"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
table_s1 <- fleet_levels
col_prefix_map <- c(BS = "Historical", S1 = "Cool", S2 = "Warm")
for (sc in names(SCENARIO_PARAMS)) {
  params <- SCENARIO_PARAMS[[sc]]
  x_nc <- extract_structure_solution(sc, "NC")
  x_gc <- extract_structure_solution(sc, "GC")
  ser_nc <- compute_fleet_series(simulate_biomass(x_nc, params$Tdif, params$Sdif), x_nc)
  ser_gc <- compute_fleet_series(simulate_biomass(x_gc, params$Tdif, params$Sdif), x_gc)
  npv_nc <- c(DK_Pelagic = ser_nc$DK$pel_npv, DK_Cod = ser_nc$DK$cod_npv, PL_Pelagic = ser_nc$PL$pel_npv, PL_Cod = ser_nc$PL$cod_npv, SE_Pelagic = ser_nc$SE$pel_npv, SE_Cod = ser_nc$SE$cod_npv) / 1e6
  npv_gc <- c(DK_Pelagic = ser_gc$DK$pel_npv, DK_Cod = ser_gc$DK$cod_npv, PL_Pelagic = ser_gc$PL$pel_npv, PL_Cod = ser_gc$PL$cod_npv, SE_Pelagic = ser_gc$SE$pel_npv, SE_Cod = ser_gc$SE$cod_npv) / 1e6
  pref <- col_prefix_map[[sc]]
  table_s1[[paste0(pref, " non-cooperation")]] <- sprintf("%.1f", round(npv_nc[table_s1$Key], 1) + 0)
  table_s1[[paste0(pref, " full cooperation")]] <- sprintf("%.1f", round(npv_gc[table_s1$Key], 1) + 0)
}
table_s1_out <- table_s1 %>% select(-Key)
write_pipe_table(table_s1_out, file.path(tbl_dir, "TableS1_Fleet_NPVs_NC_vs_GC_EUR_millions.md"), align = c("left", "left", rep("right", 6)))

## Table S2: Equilibrium annual fishing mortality rates
f_long <- do.call(rbind, lapply(c("NC", "GC"), function(struct) {
  df <- solutions %>% filter(Structure == struct)
  rbind(
    data.frame(Scenario = df$Scenario, Structure = df$Structure, Country = "Denmark", Species = "Sprat", F = df$Fs_DK),
    data.frame(Scenario = df$Scenario, Structure = df$Structure, Country = "Poland", Species = "Sprat", F = df$Fs_PL),
    data.frame(Scenario = df$Scenario, Structure = df$Structure, Country = "Sweden", Species = "Sprat", F = df$Fs_SE),
    data.frame(Scenario = df$Scenario, Structure = df$Structure, Country = "Denmark", Species = "Herring", F = df$Fh_DK),
    data.frame(Scenario = df$Scenario, Structure = df$Structure, Country = "Poland", Species = "Herring", F = df$Fh_PL),
    data.frame(Scenario = df$Scenario, Structure = df$Structure, Country = "Sweden", Species = "Herring", F = df$Fh_SE),
    data.frame(Scenario = df$Scenario, Structure = df$Structure, Country = "Denmark", Species = "Cod", F = df$Fc_DK),
    data.frame(Scenario = df$Scenario, Structure = df$Structure, Country = "Poland", Species = "Cod", F = df$Fc_PL),
    data.frame(Scenario = df$Scenario, Structure = df$Structure, Country = "Sweden", Species = "Cod", F = df$Fc_SE)
  )
}))
grab_f <- function(sc, st, cn, sp) (f_long %>% filter(Scenario == sc, Structure == st, Country == cn, Species == sp) %>% pull(F))[1]
table_s2 <- expand.grid(Country = c("Denmark", "Poland", "Sweden"), Species = c("Sprat", "Herring", "Cod"), stringsAsFactors = FALSE) %>%
  rowwise() %>%
  mutate(
    `Historical non-cooperation` = format_f(grab_f("BS", "NC", Country, Species)),
    `Historical full cooperation` = format_f(grab_f("BS", "GC", Country, Species)),
    `Cool non-cooperation` = format_f(grab_f("S1", "NC", Country, Species)),
    `Cool full cooperation` = format_f(grab_f("S1", "GC", Country, Species)),
    `Warm non-cooperation` = format_f(grab_f("S2", "NC", Country, Species)),
    `Warm full cooperation` = format_f(grab_f("S2", "GC", Country, Species))
  ) %>% ungroup()
write_pipe_table(table_s2, file.path(tbl_dir, "TableS2_Fishing_Mortalities_NC_vs_GC.md"), align = c("left", "left", rep("right", 6)))

## Table S3: Allocations, free-rider payoffs, and side payments
alloc_long <- do.call(rbind, lapply(seq_len(nrow(stability)), function(i) {
  r <- stability[i, ]
  data.frame(
    Scenario = scenario_labels[[as.character(r$Scenario)]],
    Country = c("Denmark", "Poland", "Sweden"),
    NC = c(r$NC_Den, r$NC_Pol, r$NC_Swe) / 1e6,
    FR = c(r$FR_Den, r$FR_Pol, r$FR_Swe) / 1e6,
    GC = c(r$GC_Den, r$GC_Pol, r$GC_Swe) / 1e6,
    NBS = c(r$NBS_Alloc_Den, r$NBS_Alloc_Pol, r$NBS_Alloc_Swe) / 1e6,
    Shapley = c(r$Shapley_Alloc_Den, r$Shapley_Alloc_Pol, r$Shapley_Alloc_Swe) / 1e6,
    PFG = c(r$PFG_Alloc_Den, r$PFG_Alloc_Pol, r$PFG_Alloc_Swe) / 1e6,
    NBS_tr = c(r$NBS_Transfer_Den, r$NBS_Transfer_Pol, r$NBS_Transfer_Swe) / 1e6,
    Shap_tr = c(r$Shapley_Transfer_Den, r$Shapley_Transfer_Pol, r$Shapley_Transfer_Swe) / 1e6,
    PFG_tr = c(r$PFG_Transfer_Den, r$PFG_Transfer_Pol, r$PFG_Transfer_Swe) / 1e6,
    IR_GC = c(r$IR_Base_Den, r$IR_Base_Pol, r$IR_Base_Swe),
    stringsAsFactors = FALSE
  )
}))
table_s3 <- alloc_long %>%
  transmute(
    `Climate regime` = Scenario,
    Country,
    `Non-cooperation` = sprintf("%.1f", NC),
    `Free-rider payoff` = sprintf("%.1f", FR),
    `Full cooperation` = sprintf("%.1f", GC),
    `Nash bargaining value` = sprintf("%.1f", NBS),
    `Shapley value` = sprintf("%.1f", Shapley),
    `Core value` = sprintf("%.1f", PFG),
    `Nash bargaining transfer` = sprintf("%.1f", NBS_tr),
    `Shapley transfer` = sprintf("%.1f", Shap_tr),
    `Core transfer` = sprintf("%.1f", PFG_tr),
    `Gain without transfer` = ifelse(IR_GC, "Yes", "No")
  )
write_pipe_table(table_s3, file.path(tbl_dir, "TableS3_Allocations_and_Transfers_EUR_millions.md"), align = c("left", "left", rep("right", 9), "left"))

## Table S4: Two-country coalition values, free-rider Shapley allocations, and core margins
table_s4 <- stability %>%
  transmute(
    `Climate regime` = scenario_labels[as.character(Scenario)],
    `Denmark and Poland value` = format_eur_millions(V_DKPL),
    `Denmark and Sweden value` = format_eur_millions(V_DKSE),
    `Poland and Sweden value` = format_eur_millions(V_PLSE),
    `Free-rider Shapley Denmark` = format_eur_millions(DeltaShapley_Alloc_Den),
    `Free-rider Shapley Poland` = format_eur_millions(DeltaShapley_Alloc_Pol),
    `Free-rider Shapley Sweden` = format_eur_millions(DeltaShapley_Alloc_Swe),
    `Balanced coalition margin` = format_eur_millions(BS_Balanced_2vN),
    `Denmark and Poland margin` = format_eur_millions(PFG_PairSlack_DKPL),
    `Denmark and Sweden margin` = format_eur_millions(PFG_PairSlack_DKSE),
    `Poland and Sweden margin` = format_eur_millions(PFG_PairSlack_PLSE),
    `Exact core nucleolus` = ifelse(PFG_Is_DeltaNucleolus, "Yes", "No")
  )
write_pipe_table(table_s4, file.path(tbl_dir, "TableS4_Core_Verification_EUR_millions.md"), align = c("left", rep("right", 10), "left"))

## Table S6: Pairwise coalition margins and exact nucleolus verification across ALL empirical & sensitivity scenarios
audit_blocks <- list()
if (file.exists(file.path(results_dir, "Sensitivity_Robustness.csv"))) {
  sens_df <- read.csv(file.path(results_dir, "Sensitivity_Robustness.csv"), stringsAsFactors = FALSE)
  spec_clean <- c(
    `Baseline (effort-share)` = "Baseline shared pelagic cost",
    `Common discount (delta=0.02)` = "Uniform discount rate (0.02)",
    `Common discount (delta=0.03)` = "Uniform discount rate (0.03)",
    `Common discount (delta=0.035)` = "Uniform discount rate (0.035)",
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
  audit_blocks[[length(audit_blocks) + 1]] <- sens_df %>%
    filter(Specification != "Baseline (effort-share)") %>%
    transmute(
      Extension = "Sensitivity",
      Scenario_Label = spec_clean[Specification],
      Climate = scenario_labels[Scenario],
      PFG_Slack_MEUR = PFG_Slack_MEUR,
      Rel_PFG_Margin_Pct = if ("Rel_PFG_Margin_Pct" %in% names(.)) Rel_PFG_Margin_Pct else 100 * PFG_Slack_MEUR / GC_Total_MEUR,
      Third_Slack_MEUR = Third_Slack_MEUR,
      PairSlack_DKPL_MEUR = PairSlack_DKPL_MEUR,
      PairSlack_DKSE_MEUR = PairSlack_DKSE_MEUR,
      PairSlack_PLSE_MEUR = PairSlack_PLSE_MEUR,
      Delta_Core_NonEmpty = Delta_Core_NonEmpty,
      PFG_Is_DeltaNucleolus = PFG_Is_DeltaNucleolus,
      PFG_DK_Tr_MEUR = PFG_DK_Transfer_MEUR,
      Exact_Nuc_DK_Tr_MEUR = Exact_Nuc_DK_Transfer_MEUR
    )
}
if (file.exists(file.path(results_dir, "Modern_Prices_Stability.csv"))) {
  mod_df <- read.csv(file.path(results_dir, "Modern_Prices_Stability.csv"), stringsAsFactors = FALSE) %>%
    filter(!grepl("^Classic", Price_Regime), !grepl("nominal", Price_Regime))
  pr_clean <- c(
    `Baltic-calibrated dockside (2020-2024, 2012 EUR, 1.20x cost)` = "Baltic dockside (2020-2024, 1.20 times cost)",
    `Baltic-calibrated dockside under cod moratorium (2020-2024, 2012 EUR, 1.20x cost)` = "Baltic dockside under cod moratorium (2020-2024, 1.20 times cost)",
    `Matched all-use (2020-2021, 2012 EUR)` = "Matched aggregate port prices (2020-2021, 2012 euros)",
    `Matched human-consumption (2022-2025, 2012 EUR)` = "Matched human-consumption prices (2022-2025, 2012 euros)",
    `All-use 2018-2025 (DK pelagic 2020-2021, 2012 EUR)` = "Aggregate port prices (2018-2025, Denmark pelagic 2020-2021, 2012 euros)",
    `Unmatched recent stress test (2023-2025 / DK 2020-2021, 2012 EUR)` = "Unmatched price inversion stress test (2012 euros)"
  )
  audit_blocks[[length(audit_blocks) + 1]] <- mod_df %>%
    transmute(
      Extension = "Prices",
      Scenario_Label = pr_clean[Price_Regime],
      Climate = scenario_labels[Scenario],
      PFG_Slack_MEUR = PFG_Slack_MEUR,
      Rel_PFG_Margin_Pct = if ("Rel_PFG_Margin_Pct" %in% names(.)) Rel_PFG_Margin_Pct else 100 * PFG_Slack_MEUR / GC_Total_MEUR,
      Third_Slack_MEUR = Third_Slack_MEUR,
      PairSlack_DKPL_MEUR = PairSlack_DKPL_MEUR,
      PairSlack_DKSE_MEUR = PairSlack_DKSE_MEUR,
      PairSlack_PLSE_MEUR = PairSlack_PLSE_MEUR,
      Delta_Core_NonEmpty = Delta_Core_NonEmpty,
      PFG_Is_DeltaNucleolus = PFG_Is_DeltaNucleolus,
      PFG_DK_Tr_MEUR = PFG_DK_Tr_MEUR,
      Exact_Nuc_DK_Tr_MEUR = Exact_Nuc_DK_Tr_MEUR
    )
}
if (file.exists(file.path(results_dir, "ICES_Precautionary_and_PostCollapse.csv"))) {
  ices_df <- read.csv(file.path(results_dir, "ICES_Precautionary_and_PostCollapse.csv"), stringsAsFactors = FALSE) %>%
    filter(!grepl("^Baseline", Experiment))
  ices_clean <- c(
    `Coalition-only limit floor (Blim, t>=10)` = "Unilateral coalition limit biomass floor",
    `Symmetric statutory limit cap (all fleets)` = "Symmetric statutory limit mortality cap",
    `Coalition-only precautionary buffer (Bpa sprat/cod)` = "Unilateral coalition precautionary threshold (sprat and cod)",
    `Composite 2023-2024 post-collapse stock` = "Composite 2023-2024 post-collapse stock",
    `Persistent cod collapse and bycatch moratorium` = "Persistent cod collapse and bycatch moratorium"
  )
  audit_blocks[[length(audit_blocks) + 1]] <- ices_df %>%
    transmute(
      Extension = "Conservation",
      Scenario_Label = ices_clean[Experiment],
      Climate = scenario_labels[Scenario],
      PFG_Slack_MEUR = PFG_Slack_MEUR,
      Rel_PFG_Margin_Pct = 100 * PFG_Slack_MEUR / GC_Total_MEUR,
      Third_Slack_MEUR = Third_Slack_MEUR,
      PairSlack_DKPL_MEUR = PairSlack_DKPL_MEUR,
      PairSlack_DKSE_MEUR = PairSlack_DKSE_MEUR,
      PairSlack_PLSE_MEUR = PairSlack_PLSE_MEUR,
      Delta_Core_NonEmpty = Delta_Core_NonEmpty,
      PFG_Is_DeltaNucleolus = PFG_Is_DeltaNucleolus,
      PFG_DK_Tr_MEUR = PFG_DK_Tr_MEUR,
      Exact_Nuc_DK_Tr_MEUR = Exact_Nuc_DK_Tr_MEUR
    )
}
ssp_labels <- c(
  SSP126 = "Low warming",
  SSP370 = "Intermediate warming",
  SSP585 = "High warming"
)
if (file.exists(file.path(results_dir, "ISIMIP3b_SSP_Stability.csv"))) {
  ssp_df <- read.csv(file.path(results_dir, "ISIMIP3b_SSP_Stability.csv"), stringsAsFactors = FALSE) %>%
    filter(GCM == "ENSEMBLE_MEAN")
  audit_blocks[[length(audit_blocks) + 1]] <- ssp_df %>%
    transmute(
      Extension = "Climate",
      Scenario_Label = "Transient warming projection (2025-2100)",
      Climate = ssp_labels[Scenario],
      PFG_Slack_MEUR = PFG_Slack_MEUR,
      Rel_PFG_Margin_Pct = if ("Rel_PFG_Margin_Pct" %in% names(.)) Rel_PFG_Margin_Pct else 100 * PFG_Slack_MEUR / GC_Total_MEUR,
      Third_Slack_MEUR = Third_Slack_MEUR,
      PairSlack_DKPL_MEUR = PairSlack_DKPL_MEUR,
      PairSlack_DKSE_MEUR = PairSlack_DKSE_MEUR,
      PairSlack_PLSE_MEUR = PairSlack_PLSE_MEUR,
      Delta_Core_NonEmpty = Delta_Core_NonEmpty,
      PFG_Is_DeltaNucleolus = PFG_Is_DeltaNucleolus,
      PFG_DK_Tr_MEUR = PFG_DK_Tr_MEUR,
      Exact_Nuc_DK_Tr_MEUR = Exact_Nuc_DK_Tr_MEUR
    )
}
if (file.exists(file.path(results_dir, "Regional_Baltic_Climate_Envelope.csv"))) {
  reg_b_df <- read.csv(file.path(results_dir, "Regional_Baltic_Climate_Envelope.csv"), stringsAsFactors = FALSE)
  audit_blocks[[length(audit_blocks) + 1]] <- reg_b_df %>%
    transmute(
      Extension = "Climate",
      Scenario_Label = "Regional Baltic coupled-ocean envelope",
      Climate = sprintf("Warming plus %.1f degrees Celsius and salinity %+.1f practical salinity units", dT_C, dS_psu),
      PFG_Slack_MEUR = PFG_Slack_MEUR,
      Rel_PFG_Margin_Pct = Rel_PFG_Margin_Pct,
      Third_Slack_MEUR = Third_Slack_MEUR,
      PairSlack_DKPL_MEUR = PairSlack_DKPL_MEUR,
      PairSlack_DKSE_MEUR = PairSlack_DKSE_MEUR,
      PairSlack_PLSE_MEUR = PairSlack_PLSE_MEUR,
      Delta_Core_NonEmpty = Delta_Core_NonEmpty,
      PFG_Is_DeltaNucleolus = PFG_Is_DeltaNucleolus,
      PFG_DK_Tr_MEUR = PFG_DK_Tr_MEUR,
      Exact_Nuc_DK_Tr_MEUR = Exact_Nuc_DK_Tr_MEUR
    )
}
if (file.exists(file.path(results_dir, "OECD_Fiscal_and_Subsidy_Distortion.csv"))) {
  oecd_df <- read.csv(file.path(results_dir, "OECD_Fiscal_and_Subsidy_Distortion.csv"), stringsAsFactors = FALSE) %>%
    filter(Analysis != "Fiscal Feasibility")
  sub_clean <- c(
    `Baltic-attributed OECD subsidy` = "Baltic fisheries public cost subsidy",
    `Stylized cost subsidy (15% uniform)` = "Stylized uniform cost subsidy (15%)",
    `Stylized cost subsidy (30% uniform)` = "Stylized uniform cost subsidy (30%)"
  )
  audit_blocks[[length(audit_blocks) + 1]] <- oecd_df %>%
    transmute(
      Extension = "Subsidies",
      Scenario_Label = sub_clean[Analysis],
      Climate = scenario_labels[Scenario],
      PFG_Slack_MEUR = PFG_Slack_MEUR,
      Rel_PFG_Margin_Pct = if ("Rel_PFG_Margin_Pct" %in% names(.)) Rel_PFG_Margin_Pct else NA_real_,
      Third_Slack_MEUR = PFG_Slack_MEUR / 3.0,
      PairSlack_DKPL_MEUR = PairSlack_DKPL_MEUR,
      PairSlack_DKSE_MEUR = PairSlack_DKSE_MEUR,
      PairSlack_PLSE_MEUR = PairSlack_PLSE_MEUR,
      Delta_Core_NonEmpty = Delta_Core_NonEmpty,
      PFG_Is_DeltaNucleolus = PFG_Is_DeltaNucleolus,
      # Note: Script 11 already populates PFG_DK_Tr_MEUR with Exact_Nuc_Tr[["DK"]] / 1e6
      # (identical to egalitarian transfer on positive-core uniform subsidy runs; pre-nucleolus on empty-core OECD rows).
      PFG_DK_Tr_MEUR = PFG_DK_Tr_MEUR,
      Exact_Nuc_DK_Tr_MEUR = PFG_DK_Tr_MEUR
    )
}

if (length(audit_blocks) > 0) {
  audit_df <- bind_rows(audit_blocks)
  write.csv(audit_df, file.path(results_dir, "All_Scenarios_Nucleolus_Audit.csv"), row.names = FALSE)
  table_s6 <- audit_df %>%
    transmute(
      `Model scenario` = Scenario_Label,
      `Climate regime` = Climate,
      `Free-rider margin` = sprintf("%.1f", PFG_Slack_MEUR),
      `Margin share (percent)` = sprintf("%.1f", Rel_PFG_Margin_Pct),
      `One-third margin` = sprintf("%.1f", Third_Slack_MEUR),
      `Denmark and Poland margin` = sprintf("%.1f", PairSlack_DKPL_MEUR),
      `Denmark and Sweden margin` = sprintf("%.1f", PairSlack_DKSE_MEUR),
      `Poland and Sweden margin` = sprintf("%.1f", PairSlack_PLSE_MEUR),
      `Core non-empty` = ifelse(Delta_Core_NonEmpty, "Yes", "No"),
      `Egalitarian nucleolus` = ifelse(PFG_Is_DeltaNucleolus, "Yes", "No"),
      `Exact nucleolus transfer` = sprintf("%.1f", Exact_Nuc_DK_Tr_MEUR)
    )
  write_pipe_table(table_s6, file.path(tbl_dir, "TableS6_All_Scenarios_Nucleolus_Audit.md"), align = c("left", "left", rep("right", 6), "left", "left", "right"))
}

## Table S7: Matched and unmatched Eurostat landings prices & constant 2012 real euros
pr_real_path <- file.path(project_dir, "Data", "eurostat_baltic_prices_matched_real2012.csv")
if (file.exists(pr_real_path)) {
  pr_real <- read.csv(pr_real_path, stringsAsFactors = FALSE)
  pr_reg_clean <- c(
    `Baltic-calibrated dockside (2020-2024, 2012 EUR)` = "Baltic dockside (2020-2024)",
    `Matched all-use (2020-2021, 2012 EUR)` = "Matched aggregate port (2020-2021)",
    `Matched human-consumption (2022-2025, 2012 EUR)` = "Matched human-consumption (2022-2025)",
    `All-use 2018-2025 (DK pelagic 2020-2021, 2012 EUR)` = "Aggregate port (2018-2025, Denmark pelagic 2020-2021)",
    `Unmatched recent stress test (2023-2025 / DK 2020-2021, 2012 EUR)` = "Unmatched recent stress test"
  )
  sp_clean <- c(SPR = "Sprat", HER = "Herring", COD = "Cod")
  cc_clean <- c(DK = "Denmark", PL = "Poland", SE = "Sweden")
  du_clean <- c(TOTAL = "All landings", HCN = "Human consumption", `IND/HCN` = "Weighted Baltic", BALTIC = "Baltic cod grade")
  table_s7 <- pr_real %>%
    transmute(
      `Price series` = pr_reg_clean[Price_Regime],
      `Landing category` = du_clean[Dest_Use],
      Species = sp_clean[Species],
      Country = cc_clean[Country],
      `Years included` = Years_Matched,
      `Price deflator` = sprintf("%.4f", Mean_Deflator_vs_2012),
      `Nominal price` = sprintf("%.4f", Nominal_EUR_kg),
      `Constant 2012 price` = sprintf("%.4f", Real2012_EUR_kg)
    )
  write_pipe_table(table_s7, file.path(tbl_dir, "TableS7_Eurostat_Matched_Prices_Real2012.md"), align = c("left", "left", "left", "left", "left", "right", "right", "right"))
}

## Table S8: Proportional versus additive quota-swap corridors and operating-cost and price-band sensitivity
sweep_path <- file.path(results_dir, "QuotaSwap_and_CostPrice_Sweep.csv")
if (file.exists(sweep_path)) {
  sw <- read.csv(sweep_path, stringsAsFactors = FALSE)
  reg_disp <- c(
    `Classic (Nieminen 2016, 2012 EUR)` = "Historical prices (2012 euros)",
    `Baltic-calibrated dockside (2020-2024, 2012 EUR, 1.20x cost)` = "Baltic dockside (2020-2024)",
    `Matched all-use (2020-2021, 2012 EUR)` = "Matched aggregate port (2020-2021)",
    `Unmatched recent stress test (2023-2025 / DK 2020-2021, 2012 EUR)` = "Unmatched stress test (Denmark 2020-2021)"
  )
  panel_disp <- c(
    Quota_Swap_Corridor = "Quota exchange corridor",
    Cost_Multiplier_Sweep = "Operating-cost multiplier",
    DK_Pelagic_Price_Band = "Danish pelagic price shift"
  )
  mode_disp <- c(
    additive = "Additive percentage-point",
    proportional = "Proportional relative-share",
    Unconstrained = "Unconstrained optimization"
  )
  table_s8 <- sw %>%
    transmute(
      `Sensitivity block` = panel_disp[Panel],
      `Price regime` = reg_disp[Price_Regime],
      `Allocation rule` = mode_disp[Corridor_Mode],
      `Exchange bound` = ifelse(Panel == "Quota_Swap_Corridor", sprintf("%.2f", Swap_Flex_eta), "Unconstrained"),
      `Cost multiplier` = sprintf("%.2f", Cost_Multiplier),
      `Danish pelagic shift (percent)` = ifelse(Panel == "DK_Pelagic_Price_Band" & DK_Pelagic_Price_Shift != 0, sprintf("%+.0f", 100 * DK_Pelagic_Price_Shift), "0"),
      `Cooperation total` = sprintf("%.1f", GC_Total_MEUR),
      `Free-rider margin` = sprintf("%.1f", PFG_Slack_MEUR),
      `Margin share (percent)` = sprintf("%.1f", Rel_PFG_Margin_Pct),
      `Exact nucleolus transfer` = ifelse(is.na(Exact_Nuc_DK_Tr_MEUR), "Not feasible", sprintf("%.1f", Exact_Nuc_DK_Tr_MEUR)),
      `Core non-empty` = ifelse(Core_NonEmpty, "Yes", "No")
    )
  write_pipe_table(table_s8, file.path(tbl_dir, "TableS8_QuotaSwap_and_CostPrice_Audit.md"), align = c("left", "left", "left", "right", "right", "right", "right", "right", "right", "right", "left"))
}

## Table S10 (SI Table S16): Empirical validation & joint-policy sensitivity suite
val_path <- file.path(results_dir, "Empirical_Validation_and_Joint_Policy.csv")
if (file.exists(val_path)) {
  val_df <- read.csv(val_path, stringsAsFactors = FALSE)
  panel_map <- c(
    A_Joint_Corridor_CodMoratorium = "Joint quota corridor and cod moratorium",
    B_Cod_Productivity_Sensitivity = "Cod collapse productivity band",
    C_Utilization_and_CostAsymmetry = "Utilization weights and fleet costs",
    D_Empirical_Subsidy_Sensitivity = "Fuel and catch-share subsidy attribution"
  )
  clean_spec <- function(s) {
    s <- gsub(" \\| ", ", ", s)
    s <- gsub("2012 EUR", "2012 euros", s, fixed = TRUE)
    s <- gsub("1\\.20x cost", "1.20 times cost", s)
    s <- gsub("Baltic-calibrated dockside", "Baltic dockside", s, fixed = TRUE)
    s <- gsub("eta=", "corridor ", s, fixed = TRUE)
    s <- gsub("cod_mult=", "cod multiplier ", s, fixed = TRUE)
    s <- gsub("mean cod SSB=", "mean cod biomass ", s, fixed = TRUE)
    s <- gsub("100% IND", "100% industrial", s, fixed = TRUE)
    s <- gsub("Eurostat TPW-weighted", "Eurostat volume-weighted", s, fixed = TRUE)
    s <- gsub("DK 1.00x, SE 0.95x, PL 0.75x", "Denmark 1.00, Sweden 0.95, Poland 0.75", s, fixed = TRUE)
    s <- gsub("OECD S03 fuel-only x SD22-32", "OECD fuel-only support, Baltic SD 22-32 shares", s, fixed = TRUE)
    s <- gsub("OECD Cap-FSE x 27.3.d shares", "OECD cost-reducing support, Area 27.3.d shares", s, fixed = TRUE)
    s <- gsub("OECD Cap-FSE x uniform 33%", "OECD cost-reducing support, uniform 33% shares", s, fixed = TRUE)
    s <- gsub("DK ", "Denmark ", s, fixed = TRUE)
    s <- gsub("PL ", "Poland ", s, fixed = TRUE)
    s <- gsub("SE ", "Sweden ", s, fixed = TRUE)
    s
  }
  table_s10 <- val_df %>%
    transmute(
      `Validation block` = panel_map[Panel],
      `Specification` = clean_spec(Specification),
      `Climate regime` = scenario_labels[Scenario],
      `Cooperative gain` = sprintf("%.1f", Surplus_MEUR),
      `Free-rider margin` = sprintf("%.1f", PFG_Slack_MEUR),
      `Margin share (%)` = sprintf("%.1f", Rel_Margin_Pct),
      `Denmark transfer` = sprintf("%.1f", Exact_Nuc_DK_Tr_MEUR),
      `Pelagic retained (%)` = ifelse(is.na(PL_SE_Pelagic_Retained_Pct), "Not applicable", sprintf("%.1f", PL_SE_Pelagic_Retained_Pct)),
      `Core stable` = ifelse(Delta_Core_NonEmpty, "Yes", "No")
    )
  write_pipe_table(table_s10, file.path(tbl_dir, "TableS10_Empirical_Validation_and_Joint_Policy.md"), align = c("left", "left", "left", rep("right", 5), "left"))
}

## Fig S3: Equilibrium annual fishing mortality rates
f_long$Scenario <- factor(f_long$Scenario, levels = names(scenario_labels), labels = scenario_labels[names(scenario_labels)])
f_long$Structure <- factor(f_long$Structure, levels = c("NC", "GC"), labels = c("Non-cooperation", "Full cooperation"))
f_long$Species <- factor(f_long$Species, levels = SPECIES_LEVELS)
f_long$Country <- factor(f_long$Country, levels = COUNTRY_LEVELS)
fig_s1 <- ggplot(f_long, aes(x = Country, y = F, fill = Structure)) +
  geom_col(width = 0.68, position = position_dodge(width = 0.72), alpha = BAR_ALPHA) +
  facet_grid(Species ~ Scenario) +
  scale_fill_manual(values = PAL_STRUCTURE[c("Non-cooperation", "Full cooperation")]) +
  scale_y_continuous(labels = label_number(accuracy = 0.01)) +
  labs(
    title = "Equilibrium annual fishing mortality rates under non-cooperation and full cooperation",
    x = "",
    y = "Annual fishing mortality rate"
  ) +
  theme_balmar() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
ggsave(file.path(fig_dir, "FigS3_Fishing_Mortalities_NC_vs_GC.png"), fig_s1, width = 10.6, height = 6.8, dpi = 300)
ggsave(file.path(fig_dir, "FigS3_Fishing_Mortalities_NC_vs_GC.pdf"), fig_s1, width = 10.6, height = 6.8)
message("Wrote abbreviation-free Supporting Information tables and FigS3.")

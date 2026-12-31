#!/usr/bin/env Rscript
# 07_Sensitivity_and_Robustness.R
# Evaluates robustness of cooperative surplus, IR violations, pairwise coalition margins,
# exact delta-core nucleolus, and zero-stock incidence across six suites:
#   1. Deterministic structural and governance specifications (common social discount rates,
#      additive and strictly convex quadratic pelagic costs, competing-risks Baranov catch,
#      autoregressive yield scaling, exogenous Baltic fleet mortality, smooth stock-recovery
#      refuge, national pelagic capacity caps, and closed-loop hockey-stick HCR)
#   2. Zero-stock incidence diagnostics across baseline, smooth-refuge, and HCR runs
#   3. Stochastic MAR(1) Monte Carlo (M = 200 CRN draws: Open-Loop vs Closed-Loop HCR)
#   4. 30-draw full per-realization re-optimized Nash equilibrium audit
#   5. Standardized +-20% bioeconomic parameter elasticity tornado (9 parameter groups x 3 climates)
#   6. 2D coalition stability phase surfaces (Discount Wedge x Pelagic Cap & External Mortality)

suppressPackageStartupMessages({
  library(dplyr)
  library(parallel)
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
source("Code/00_Solver_Helpers.R")
set.seed(2026)

results_dir <- file.path(project_dir, "Results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

n_cores <- min(6L, max(1L, parallel::detectCores() - 1L))

# Calibrate empirical non-coalition Baltic fishing mortality F_other (Eq. (2)) from ICES 2015-2024
# total catches and Eurostat 3-country catch totals: fringe mortality scales non-coalition catch share
# against observed mean ICES mortality (capped at 0.45 yr^-1), yielding (0.2005, 0.1827, 0.1219) yr^-1.
ices_df <- read.csv("Data/ices_baltic_assessments.csv", stringsAsFactors = FALSE)
eu3_df <- read.csv("Data/eurostat_baltic_catch_shares_2015_2024.csv", stringsAsFactors = FALSE)
calc_fringe_F <- function(sp_ices, sp_eu) {
  sub <- ices_df %>% filter(Species == sp_ices, Year >= 2015, Year <= 2024, !is.na(Catches_Tonnes))
  mean_tot <- mean(sub$Catches_Tonnes, na.rm = TRUE)
  c3 <- unique(eu3_df$Total_3Country_Tonnes[eu3_df$Species == sp_eu])[1]
  share_other <- max(0, 1 - c3 / mean_tot)
  # Scale relative to baseline NC total F (~0.40 sprat, ~0.60 herring, ~0.55 cod) or ICES F
  mean_f_ices <- mean(sub$F[!is.na(sub$F)], na.rm = TRUE)
  # Use conservative capped fringe rate share * min(mean_f_ices, 0.45)
  round(share_other * min(mean_f_ices, 0.45), 4)
}
# Note: historical 30% non-coalition catch share corresponds to F_other ~ 0.10-0.15
F_OTHER_HIST <- c(0.10, 0.10, 0.10)
F_OTHER_CONTEMP <- c(
  calc_fringe_F("Sprat", "SPR"),
  calc_fringe_F("Herring", "HER"),
  calc_fringe_F("Cod", "COD")
)
cat(sprintf("Calibrated empirical fringe F_other (Sprat, Herring, Cod): %.4f, %.4f, %.4f\n",
            F_OTHER_CONTEMP[1], F_OTHER_CONTEMP[2], F_OTHER_CONTEMP[3]))

# 1. Baseline from Results/Stability_Diagnostics.csv
stab <- read.csv(file.path(results_dir, "Stability_Diagnostics.csv"), check.names = FALSE)
base_df <- stab %>%
  transmute(
    Specification = "Baseline (effort-share)",
    Scenario,
    NC_Total_MEUR = (NC_Den + NC_Pol + NC_Swe) / 1e6,
    GC_Total_MEUR = (GC_Den + GC_Pol + GC_Swe) / 1e6,
    Surplus_MEUR = Coop_Surplus / 1e6,
    DK_GC_minus_NC_MEUR = (GC_Den - NC_Den) / 1e6,
    PL_GC_minus_NC_MEUR = (GC_Pol - NC_Pol) / 1e6,
    SE_GC_minus_NC_MEUR = (GC_Swe - NC_Swe) / 1e6,
    PFG_Slack_MEUR = PFG_Core_Slack / 1e6,
    NBS_DK_minus_FR_MEUR = (NBS_Alloc_Den - FR_Den) / 1e6,
    Shap_DK_minus_FR_MEUR = (Shapley_Alloc_Den - FR_Den) / 1e6,
    dShap_DK_minus_FR_MEUR = (DeltaShapley_Alloc_Den - FR_Den) / 1e6,
    PFG_DK_Transfer_MEUR = PFG_Transfer_Den / 1e6,
    Exact_Nuc_DK_Transfer_MEUR = PFG_Transfer_Den / 1e6,
    PairSlack_DKPL_MEUR = PFG_PairSlack_DKPL / 1e6,
    PairSlack_DKSE_MEUR = PFG_PairSlack_DKSE / 1e6,
    PairSlack_PLSE_MEUR = PFG_PairSlack_PLSE / 1e6,
    Third_Slack_MEUR = PFG_Core_Slack / 3e6,
    Delta_Core_NonEmpty = Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = PFG_Is_DeltaNucleolus,
    Rel_PFG_Margin_Pct = 100 * PFG_Core_Slack / (GC_Den + GC_Pol + GC_Swe),
    Max_Dev_MEUR = 0.0
  )

sols <- read.csv(file.path(results_dir, "Coalition_Solutions.csv"), check.names = FALSE)
base_warm <- lapply(names(SCENARIO_PARAMS), function(sc) {
  out <- list()
  for (st in c("NC", "GC", "C1", "C2", "C3")) {
    r <- sols %>% filter(Scenario == sc, Structure == st) %>% slice(1)
    out[[st]] <- c(r$Fs_DK, r$Fs_PL, r$Fs_SE, r$Fh_DK, r$Fh_PL, r$Fh_SE, r$Fc_DK, r$Fc_PL, r$Fc_SE)
  }
  out
})
names(base_warm) <- names(SCENARIO_PARAMS)

# Define parallel specification grid
specs <- list(
  list(label = "Common discount (delta=0.02)", cost_mode = "effort_share", discount = 0.02, F_other = c(0,0,0), bio_floor = "hard_zero", F_up = rep(1, 9), hcr_mode = "constant", catch_mode = "baranov_noM"),
  list(label = "Common discount (delta=0.03)", cost_mode = "effort_share", discount = 0.03, F_other = c(0,0,0), bio_floor = "hard_zero", F_up = rep(1, 9), hcr_mode = "constant", catch_mode = "baranov_noM"),
  list(label = "Common discount (delta=0.035)", cost_mode = "effort_share", discount = 0.035, F_other = c(0,0,0), bio_floor = "hard_zero", F_up = rep(1, 9), hcr_mode = "constant", catch_mode = "baranov_noM"),
  list(label = "Common discount (delta=0.04)", cost_mode = "effort_share", discount = 0.04, F_other = c(0,0,0), bio_floor = "hard_zero", F_up = rep(1, 9), hcr_mode = "constant", catch_mode = "baranov_noM"),
  list(label = "Common discount (delta=0.05)", cost_mode = "effort_share", discount = 0.05, F_other = c(0,0,0), bio_floor = "hard_zero", F_up = rep(1, 9), hcr_mode = "constant", catch_mode = "baranov_noM"),
  list(label = "Additive pelagic cost", cost_mode = "additive", discount = NULL, F_other = c(0,0,0), bio_floor = "hard_zero", F_up = rep(1, 9), hcr_mode = "constant", catch_mode = "baranov_noM"),
  list(label = "Strictly convex quadratic pelagic cost", cost_mode = "strict_quad", discount = NULL, F_other = c(0,0,0), bio_floor = "hard_zero", F_up = rep(1, 9), hcr_mode = "constant", catch_mode = "baranov_noM"),
  list(label = "Competing-risks Baranov catch with natural mortality", cost_mode = "effort_share", discount = NULL, F_other = c(0,0,0), bio_floor = "hard_zero", F_up = rep(1, 9), hcr_mode = "constant", catch_mode = "baranov_M"),
  list(label = "Autoregressive removal-consistent yield scaling", cost_mode = "effort_share", discount = NULL, F_other = c(0,0,0), bio_floor = "hard_zero", F_up = rep(1, 9), hcr_mode = "constant", catch_mode = "mar_linear"),
  list(label = "External Baltic fleets (F_other=0.10)", cost_mode = "effort_share", discount = NULL, F_other = F_OTHER_HIST, bio_floor = "hard_zero", F_up = rep(1, 9), hcr_mode = "constant", catch_mode = "baranov_noM"),
  list(label = "External Baltic fleets (empirical 2015-2024)", cost_mode = "effort_share", discount = NULL, F_other = F_OTHER_CONTEMP, bio_floor = "hard_zero", F_up = rep(1, 9), hcr_mode = "constant", catch_mode = "baranov_noM"),
  list(label = "Smooth stock-recovery refuge", cost_mode = "effort_share", discount = NULL, F_other = c(0,0,0), bio_floor = "soft_recovery", F_up = rep(1, 9), hcr_mode = "constant", catch_mode = "baranov_noM"),
  list(label = "National pelagic capacity limit (F<=0.22)", cost_mode = "effort_share", discount = NULL, F_other = c(0,0,0), bio_floor = "hard_zero", F_up = c(rep(0.22, 6), rep(1.0, 3)), hcr_mode = "constant", catch_mode = "baranov_noM"),
  list(label = "Closed-loop biomass feedback rule", cost_mode = "effort_share", discount = NULL, F_other = c(0,0,0), bio_floor = "hard_zero", F_up = rep(1, 9), hcr_mode = "hockey_stick", catch_mode = "baranov_noM")
)

tasks <- expand.grid(spec_idx = seq_along(specs), sc = names(SCENARIO_PARAMS), stringsAsFactors = FALSE)
incremental <- (Sys.getenv("BALMAR_INCREMENTAL") == "1") && file.exists(file.path(results_dir, "Sensitivity_Robustness.csv"))
if (incremental) {
  existing_sens <- read.csv(file.path(results_dir, "Sensitivity_Robustness.csv"), stringsAsFactors = FALSE)
  if (!"Rel_PFG_Margin_Pct" %in% names(existing_sens)) {
    existing_sens$Rel_PFG_Margin_Pct <- 100 * existing_sens$PFG_Slack_MEUR / existing_sens$GC_Total_MEUR
  }
  have_specs <- unique(existing_sens$Specification)
  keep_spec_idx <- which(vapply(specs, function(s) !(s$label %in% have_specs), logical(1)))
  tasks <- expand.grid(spec_idx = keep_spec_idx, sc = names(SCENARIO_PARAMS), stringsAsFactors = FALSE)
  cat(sprintf("BALMAR_INCREMENTAL=1: solving %d missing sensitivity regimes across %d workers...\n", nrow(tasks), n_cores))
} else {
  cat(sprintf("Solving %d sensitivity regimes across %d parallel workers...\n", nrow(tasks), n_cores))
}

sens_res <- parallel::mclapply(seq_len(nrow(tasks)), function(k) {
  set.seed(2026L + k)
  sp_cfg <- specs[[tasks$spec_idx[k]]]
  sc <- tasks$sc[k]
  p <- SCENARIO_PARAMS[[sc]]
  is_kinked <- (sp_cfg$hcr_mode == "hockey_stick" || sp_cfg$catch_mode == "mar_linear")
  eq <- solve_regime_equilibria(
    Td = p$Tdif, Sd = p$Sdif,
    cost_mode = sp_cfg$cost_mode,
    discount_override = sp_cfg$discount,
    F_other = sp_cfg$F_other,
    bio_floor_mode = sp_cfg$bio_floor,
    F_upper_vec = sp_cfg$F_up,
    hcr_mode = sp_cfg$hcr_mode,
    catch_mode = sp_cfg$catch_mode,
    fp_tol = if (is_kinked) 1e-4 else 5e-6,
    fp_damping = if (is_kinked) 0.35 else 0.4,
    fp_max_iter = if (is_kinked) 120 else 350,
    warm_sols = base_warm[[sc]],
    verify_nash = TRUE
  )
  stopifnot(eq$all_converged, eq$max_dev_meur < 0.05)
  st <- summarize_pfg_stability(eq$payoffs)

  row <- data.frame(
    Specification = sp_cfg$label,
    Scenario = sc,
    NC_Total_MEUR = st$NC_Total / 1e6,
    GC_Total_MEUR = st$GC_Total / 1e6,
    Surplus_MEUR = st$Surplus / 1e6,
    DK_GC_minus_NC_MEUR = st$GC_minus_NC[["DK"]] / 1e6,
    PL_GC_minus_NC_MEUR = st$GC_minus_NC[["PL"]] / 1e6,
    SE_GC_minus_NC_MEUR = st$GC_minus_NC[["SE"]] / 1e6,
    PFG_Slack_MEUR = st$PFG_Slack / 1e6,
    NBS_DK_minus_FR_MEUR = (st$NBS_Alloc[["DK"]] - st$FR[["DK"]]) / 1e6,
    Shap_DK_minus_FR_MEUR = (st$Shap_Alloc[["DK"]] - st$FR[["DK"]]) / 1e6,
    dShap_DK_minus_FR_MEUR = (st$dShap_Alloc[["DK"]] - st$FR[["DK"]]) / 1e6,
    PFG_DK_Transfer_MEUR = st$PFG_Tr[["DK"]] / 1e6,
    Exact_Nuc_DK_Transfer_MEUR = st$Exact_Nuc_Tr[["DK"]] / 1e6,
    PairSlack_DKPL_MEUR = st$PFG_PairSlacks[["DKPL"]] / 1e6,
    PairSlack_DKSE_MEUR = st$PFG_PairSlacks[["DKSE"]] / 1e6,
    PairSlack_PLSE_MEUR = st$PFG_PairSlacks[["PLSE"]] / 1e6,
    Third_Slack_MEUR = st$PFG_Slack / 3e6,
    Delta_Core_NonEmpty = st$Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = st$PFG_Is_DeltaNucleolus,
    Rel_PFG_Margin_Pct = st$Rel_PFG_Margin_Pct,
    Max_Dev_MEUR = eq$max_dev_meur,
    stringsAsFactors = FALSE
  )
  list(row = row, eq = eq, label = sp_cfg$label, sc = sc)
}, mc.cores = n_cores)

stopifnot(length(sens_res) == nrow(tasks), !any(vapply(sens_res, inherits, logical(1), "try-error")))

sens_new <- bind_rows(lapply(sens_res, `[[`, "row"))
if (incremental) {
  spec_order <- c("Baseline (effort-share)", vapply(specs, `[[`, character(1), "label"))
  sens_all <- bind_rows(existing_sens, sens_new) %>%
    arrange(match(Specification, spec_order), match(Scenario, c("BS", "S1", "S2")))
} else {
  sens_all <- bind_rows(base_df, sens_new)
}
write.csv(sens_all, file.path(results_dir, "Sensitivity_Robustness.csv"), row.names = FALSE)
for (item in sens_res) {
  if (item$label %in% c("Strictly convex quadratic pelagic cost", "Competing-risks Baranov catch with natural mortality", "Autoregressive removal-consistent yield scaling")) {
    cat(sprintf("GC F [%s | %s]: Fs=(%.3f, %.3f, %.3f) Fh=(%.3f, %.3f, %.3f) Fc=(%.3f, %.3f, %.3f)\n",
                item$label, item$sc,
                item$eq$solutions$GC$x[1], item$eq$solutions$GC$x[2], item$eq$solutions$GC$x[3],
                item$eq$solutions$GC$x[4], item$eq$solutions$GC$x[5], item$eq$solutions$GC$x[6],
                item$eq$solutions$GC$x[7], item$eq$solutions$GC$x[8], item$eq$solutions$GC$x[9]))
  }
}

discount_sweep <- sens_all %>%
  filter(grepl("Common discount", Specification) | Specification == "Baseline (effort-share)")
write.csv(discount_sweep, file.path(results_dir, "Discount_Rate_Sweep.csv"), row.names = FALSE)

if (incremental) {
  message("BALMAR_INCREMENTAL=1: updated Sensitivity_Robustness.csv and Discount_Rate_Sweep.csv without re-running MC/Elasticity/Phase.")
  quit(save = "no", status = 0)
}

# 2. Zero-stock incidence diagnostics across baseline equilibria + soft-recovery comparison
zero_rows <- list()
for (i in seq_len(nrow(sols))) {
  r <- sols[i, ]
  p <- SCENARIO_PARAMS[[r$Scenario]]
  X <- c(r$Fs_DK, r$Fs_PL, r$Fs_SE, r$Fh_DK, r$Fh_PL, r$Fh_SE, r$Fc_DK, r$Fc_PL, r$Fc_SE)
  ssb <- simulate_biomass(X, Td = p$Tdif, Sd = p$Sdif, t_max = 80)
  for (sp_idx in 1:3) {
    sp_name <- c("Sprat", "Herring", "Cod")[sp_idx]
    vals <- as.numeric(ssb[sp_idx, ]) / 1e9
    z_idx <- which(vals <= 1e-6)
    zero_rows[[length(zero_rows) + 1]] <- data.frame(
      Model = "Baseline (hard-zero)",
      Scenario = r$Scenario,
      Structure = r$Structure,
      Species = sp_name,
      Zero_Years = length(z_idx),
      First_Zero_Year = if (length(z_idx) > 0) z_idx[1] - 1L else NA_integer_,
      Min_SSB_Mt = min(vals),
      Terminal_SSB_Mt = vals[length(vals)],
      stringsAsFactors = FALSE
    )
  }
}
for (item in sens_res) {
  if (item$label %in% c("Smooth stock-recovery refuge", "Closed-loop biomass feedback rule")) {
    p <- SCENARIO_PARAMS[[item$sc]]
    bf_mode <- if (item$label == "Smooth stock-recovery refuge") "soft_recovery" else "hard_zero"
    hc_mode <- if (item$label == "Closed-loop biomass feedback rule") "hockey_stick" else "constant"
    for (st_name in c("NC", "GC", "C1", "C2", "C3")) {
      X <- item$eq$solutions[[st_name]]$x
      ssb <- simulate_biomass(X, Td = p$Tdif, Sd = p$Sdif, t_max = 80, bio_floor_mode = bf_mode, hcr_mode = hc_mode)
      for (sp_idx in 1:3) {
        sp_name <- c("Sprat", "Herring", "Cod")[sp_idx]
        vals <- as.numeric(ssb[sp_idx, ]) / 1e9
        z_idx <- which(vals <= 1e-6)
        zero_rows[[length(zero_rows) + 1]] <- data.frame(
          Model = item$label,
          Scenario = item$sc,
          Structure = st_name,
          Species = sp_name,
          Zero_Years = length(z_idx),
          First_Zero_Year = if (length(z_idx) > 0) z_idx[1] - 1L else NA_integer_,
          Min_SSB_Mt = min(vals),
          Terminal_SSB_Mt = vals[length(vals)],
          stringsAsFactors = FALSE
        )
      }
    }
  }
}
zero_df <- bind_rows(zero_rows)
write.csv(zero_df, file.path(results_dir, "Zero_Stock_Diagnostics.csv"), row.names = FALSE)

# 3. Stochastic MAR(1) Monte Carlo (M = 200 CRN draws, eps_t ~ N(0, I_3) entering Eq. (1) via Q*eps_t):
# Compares open-loop equilibrium policies against closed-loop hockey-stick feedback control across
# identical shock sequences (Common Random Numbers) to isolate biological stabilization gains.
cat("Running stochastic MAR(1) Monte Carlo (M = 200 CRN draws: Open-Loop vs Closed-Loop HCR)...\n")
set.seed(2026)
M_draws <- 200
eps_list_all <- list()
for (sc in names(SCENARIO_PARAMS)) {
  eps_list_all[[sc]] <- lapply(seq_len(M_draws), function(m) matrix(rnorm(3 * 81), nrow = 3, ncol = 81))
}

wilson_ci <- function(k, n, z = 1.96) {
  phat <- k / n
  denom <- 1 + z^2 / n
  center <- (phat + z^2 / (2 * n)) / denom
  half <- (z * sqrt((phat * (1 - phat) + z^2 / (4 * n)) / n)) / denom
  c(low = max(0, center - half), high = min(1, center + half))
}

hcr_sols <- list()
for (item in sens_res) {
  if (item$label == "Closed-loop biomass feedback rule") hcr_sols[[item$sc]] <- item$eq$solutions
}
blim_vec <- c(459000, 697247.7, 133034.5) * 1000

mc_records <- list()
for (ctrl_mode in c("Open_Loop", "Closed_Loop_HCR")) {
  hc_flag <- if (ctrl_mode == "Open_Loop") "constant" else "hockey_stick"
  for (sc in names(SCENARIO_PARAMS)) {
    p <- SCENARIO_PARAMS[[sc]]
    if (ctrl_mode == "Open_Loop") {
      get_X <- function(st) {
        r <- sols %>% filter(Scenario == sc, Structure == st) %>% slice(1)
        c(r$Fs_DK, r$Fs_PL, r$Fs_SE, r$Fh_DK, r$Fh_PL, r$Fh_SE, r$Fc_DK, r$Fc_PL, r$Fc_SE)
      }
      X_nc <- get_X("NC"); X_gc <- get_X("GC")
      X_c1 <- get_X("C1"); X_c2 <- get_X("C2"); X_c3 <- get_X("C3")
    } else {
      X_nc <- hcr_sols[[sc]]$NC$x; X_gc <- hcr_sols[[sc]]$GC$x
      X_c1 <- hcr_sols[[sc]]$C1$x; X_c2 <- hcr_sols[[sc]]$C2$x; X_c3 <- hcr_sols[[sc]]$C3$x
    }

    for (m in seq_len(M_draws)) {
      eps <- eps_list_all[[sc]][[m]]
      eval_pay <- function(X) {
        c(
          DK = Prof(X, "Den", Tdif = p$Tdif, Sdif = p$Sdif, eps_mat = eps, hcr_mode = hc_flag),
          PL = Prof(X, "Pol", Tdif = p$Tdif, Sdif = p$Sdif, eps_mat = eps, hcr_mode = hc_flag),
          SE = Prof(X, "Swe", Tdif = p$Tdif, Sdif = p$Sdif, eps_mat = eps, hcr_mode = hc_flag)
        )
      }
      p_nc <- eval_pay(X_nc); p_gc <- eval_pay(X_gc)
      p_c1 <- eval_pay(X_c1); p_c2 <- eval_pay(X_c2); p_c3 <- eval_pay(X_c3)
      st_m <- summarize_pfg_stability(list(NC = p_nc, GC = p_gc, C1 = p_c1, C2 = p_c2, C3 = p_c3))

      ssb_gc_m <- simulate_biomass(X_gc, Td = p$Tdif, Sd = p$Sdif, t_max = 80, eps_mat = eps, hcr_mode = hc_flag)
      ssb_nc_m <- simulate_biomass(X_nc, Td = p$Tdif, Sd = p$Sdif, t_max = 80, eps_mat = eps, hcr_mode = hc_flag)
      sprat_zero_gc <- any(ssb_gc_m[1, ] <= 1e-3)
      sprat_zero_nc <- any(ssb_nc_m[1, ] <= 1e-3)
      all_above_blim_gc <- all(ssb_gc_m[, 11:81] >= blim_vec - 1e-3)

      mc_records[[length(mc_records) + 1]] <- data.frame(
        Control_Mode = ctrl_mode,
        Scenario = sc, Draw = m,
        NC_Total_MEUR = st_m$NC_Total / 1e6,
        GC_Total_MEUR = st_m$GC_Total / 1e6,
        Surplus_MEUR = st_m$Surplus / 1e6,
        PFG_Slack_MEUR = st_m$PFG_Slack / 1e6,
        PFG_DK_Transfer_MEUR = st_m$PFG_Tr[["DK"]] / 1e6,
        PL_IR_Violated = (p_gc[["PL"]] < p_nc[["PL"]]),
        SE_IR_Violated = (p_gc[["SE"]] < p_nc[["SE"]]),
        NBS_Violates_DK_FR = (st_m$NBS_Alloc[["DK"]] < st_m$FR[["DK"]]),
        Shap_Violates_DK_FR = (st_m$Shap_Alloc[["DK"]] < st_m$FR[["DK"]]),
        Delta_Core_NonEmpty = st_m$Delta_Core_NonEmpty,
        PFG_Is_DeltaNucleolus = st_m$PFG_Is_DeltaNucleolus,
        Sprat_Hits_Zero_GC = sprat_zero_gc,
        Sprat_Hits_Zero_NC = sprat_zero_nc,
        AllSpecies_Above_Blim_GC = all_above_blim_gc,
        stringsAsFactors = FALSE
      )
    }
  }
}

mc_df <- bind_rows(mc_records)
write.csv(mc_df, file.path(results_dir, "Stochastic_MC_Draws.csv"), row.names = FALSE)
mc_summary <- mc_df %>%
  group_by(Control_Mode, Scenario) %>%
  summarise(
    Draws = n(),
    Surplus_Mean_MEUR = mean(Surplus_MEUR),
    Surplus_P05_MEUR = quantile(Surplus_MEUR, 0.05),
    Surplus_P95_MEUR = quantile(Surplus_MEUR, 0.95),
    PFG_Slack_Mean_MEUR = mean(PFG_Slack_MEUR),
    PFG_Slack_P05_MEUR = quantile(PFG_Slack_MEUR, 0.05),
    PFG_Slack_P95_MEUR = quantile(PFG_Slack_MEUR, 0.95),
    PFG_DK_Tr_Mean_MEUR = mean(PFG_DK_Transfer_MEUR),
    Prob_DeltaCore_Pos = mean(Delta_Core_NonEmpty),
    Prob_Empty_Core = 1 - mean(Delta_Core_NonEmpty),
    Prob_DeltaCore_CI_Low = wilson_ci(sum(Delta_Core_NonEmpty), n())[["low"]],
    Prob_DeltaCore_CI_High = wilson_ci(sum(Delta_Core_NonEmpty), n())[["high"]],
    Prob_PFG_Nucleolus = mean(PFG_Is_DeltaNucleolus),
    Prob_PL_IR_Viol = mean(PL_IR_Violated),
    Prob_SE_IR_Viol = mean(SE_IR_Violated),
    Prob_NBS_Fails_DK_FR = mean(NBS_Violates_DK_FR),
    Prob_Shap_Fails_DK_FR = mean(Shap_Violates_DK_FR),
    Prob_Sprat_Zero_GC = mean(Sprat_Hits_Zero_GC),
    Prob_Sprat_Zero_NC = mean(Sprat_Hits_Zero_NC),
    Prob_AllSpecies_Above_Blim_GC = mean(AllSpecies_Above_Blim_GC),
    .groups = "drop"
  )
write.csv(mc_summary, file.path(results_dir, "Stochastic_MC_Summary.csv"), row.names = FALSE)

# 4. 30-Draw Full Per-Realization Re-Optimized Nash Check (10 draws x 3 climates)
cat("Running 30-draw full per-realization re-optimized Nash check...\n")
reopt_tasks <- expand.grid(Draw = 1:10, Scenario = names(SCENARIO_PARAMS), stringsAsFactors = FALSE)
reopt_res <- parallel::mclapply(seq_len(nrow(reopt_tasks)), function(idx) {
  set.seed(8000L + idx)
  sc <- reopt_tasks$Scenario[idx]
  m <- reopt_tasks$Draw[idx]
  p <- SCENARIO_PARAMS[[sc]]
  eps <- eps_list_all[[sc]][[m]]
  eq_r <- solve_regime_equilibria(
    Td = p$Tdif, Sd = p$Sdif, eps_mat = eps,
    fp_tol = 8e-5, fp_max_iter = 60, verify_nash = FALSE,
    fast_grid = TRUE, warm_sols = base_warm[[sc]]
  )
  st_r <- summarize_pfg_stability(eq_r$payoffs)
  fx <- mc_df %>% filter(Control_Mode == "Open_Loop", Scenario == sc, Draw == m) %>% slice(1)
  data.frame(
    Scenario = sc,
    Draw = m,
    Fixed_Surplus_MEUR = fx$Surplus_MEUR,
    Reopt_Surplus_MEUR = st_r$Surplus / 1e6,
    Fixed_PFG_Slack_MEUR = fx$PFG_Slack_MEUR,
    Reopt_PFG_Slack_MEUR = st_r$PFG_Slack / 1e6,
    Diff_PFG_Slack_MEUR = (st_r$PFG_Slack / 1e6) - fx$PFG_Slack_MEUR,
    Fixed_Core_NonEmpty = fx$Delta_Core_NonEmpty,
    Reopt_Core_NonEmpty = st_r$Delta_Core_NonEmpty,
    Reopt_Is_Nucleolus = st_r$PFG_Is_DeltaNucleolus,
    stringsAsFactors = FALSE
  )
}, mc.cores = n_cores)
stopifnot(length(reopt_res) == nrow(reopt_tasks), !any(vapply(reopt_res, inherits, logical(1), "try-error")))
reopt_df <- bind_rows(reopt_res)
write.csv(reopt_df, file.path(results_dir, "Stochastic_Reopt_Check.csv"), row.names = FALSE)

# 5. Standardized +-20% Bioeconomic Parameter Elasticity Tornado (9 parameter groups x 2 x 3 climates)
cat("Running 9-parameter +-20% bioeconomic elasticity sweep...\n")
scale_prices <- function(sp_idx = 1:3, mult = 1.0) {
  pr <- ECON_PRICES
  for (i in sp_idx) pr[[i]] <- pr[[i]] * mult
  pr
}
A_pred_scaled <- function(mult) {
  A <- BALMAR_A
  A[1:2, 3] <- A[1:2, 3] * mult
  A
}
B_harv_scaled <- function(mult) {
  B <- BALMAR_B
  B[, 1:3] <- B[, 1:3] * mult
  B
}
param_grid <- expand.grid(
  Param = c(
    "Recipient discount wedge",
    "Pelagic dockside prices",
    "Cod dockside price",
    "Pelagic harvesting costs",
    "Cod harvesting costs",
    "Initial spawning biomass",
    "Hydrographic climate slopes",
    "Cod predation on pelagics",
    "Harvest mortality sensitivity"
  ),
  Direction = c("Minus_20pct", "Plus_20pct"),
  Scenario = names(SCENARIO_PARAMS),
  stringsAsFactors = FALSE
)
elas_res <- parallel::mclapply(seq_len(nrow(param_grid)), function(idx) {
  set.seed(9000L + idx)
  pm <- param_grid$Param[idx]
  dir <- param_grid$Direction[idx]
  sc <- param_grid$Scenario[idx]
  p <- SCENARIO_PARAMS[[sc]]
  mult <- if (dir == "Minus_20pct") 0.80 else 1.20

  disc_arg <- NULL; pr_arg <- NULL; pcost_arg <- 1.0; ccost_arg <- NULL
  x0_arg <- NULL; ebeta_arg <- 1.0; A_arg <- NULL; B_arg <- NULL

  if (pm == "Recipient discount wedge") {
    disc_arg <- c(
      DK = ECON_DISCOUNT[["DK"]],
      PL = ECON_DISCOUNT[["DK"]] + mult * (ECON_DISCOUNT[["PL"]] - ECON_DISCOUNT[["DK"]]),
      SE = ECON_DISCOUNT[["DK"]] + mult * (ECON_DISCOUNT[["SE"]] - ECON_DISCOUNT[["DK"]])
    )
  } else if (pm == "Pelagic dockside prices") {
    pr_arg <- scale_prices(1:2, mult)
  } else if (pm == "Cod dockside price") {
    pr_arg <- scale_prices(3, mult)
  } else if (pm == "Pelagic harvesting costs") {
    pcost_arg <- mult
  } else if (pm == "Cod harvesting costs") {
    ccost_arg <- ECON_COD_COST * mult
  } else if (pm == "Initial spawning biomass") {
    x0_arg <- BALMAR_NZERO * mult
  } else if (pm == "Hydrographic climate slopes") {
    ebeta_arg <- mult
  } else if (pm == "Cod predation on pelagics") {
    A_arg <- A_pred_scaled(mult)
  } else if (pm == "Harvest mortality sensitivity") {
    B_arg <- B_harv_scaled(mult)
  }

  eq <- solve_regime_equilibria(
    Td = p$Tdif, Sd = p$Sdif,
    discount_override = disc_arg,
    price_override = pr_arg,
    pel_cost_scale = pcost_arg,
    cod_cost_override = ccost_arg,
    x0_override = x0_arg,
    env_beta_mult = ebeta_arg,
    A_override = A_arg,
    B_override = B_arg,
    fp_tol = 8e-5, fp_max_iter = 60, verify_nash = FALSE,
    fast_grid = TRUE, warm_sols = base_warm[[sc]]
  )
  st <- summarize_pfg_stability(eq$payoffs)
  base_sc <- base_df %>% filter(Scenario == sc) %>% slice(1)
  data.frame(
    Parameter = pm,
    Direction = dir,
    Factor = mult,
    Scenario = sc,
    Baseline_PFG_Slack_MEUR = base_sc$PFG_Slack_MEUR,
    PFG_Slack_MEUR = st$PFG_Slack / 1e6,
    Shift_PFG_Slack_MEUR = (st$PFG_Slack / 1e6) - base_sc$PFG_Slack_MEUR,
    Baseline_Surplus_MEUR = base_sc$Surplus_MEUR,
    Surplus_MEUR = st$Surplus / 1e6,
    Shift_Surplus_MEUR = (st$Surplus / 1e6) - base_sc$Surplus_MEUR,
    Delta_Core_NonEmpty = st$Delta_Core_NonEmpty,
    stringsAsFactors = FALSE
  )
}, mc.cores = n_cores)
stopifnot(length(elas_res) == nrow(param_grid), !any(vapply(elas_res, inherits, logical(1), "try-error")))
elas_df <- bind_rows(elas_res)
write.csv(elas_df, file.path(results_dir, "Parameter_Elasticity_Tornado.csv"), row.names = FALSE)

# 6. 2D Coalition Stability Phase Surfaces (Discount Wedge x Pelagic Cap & Discount Wedge x External Mortality)
cat("Running 2D coalition stability phase grids (2 x 75 solves across 6 workers)...\n")
dpl_grid <- c(0.035, 0.041, 0.047, 0.053, 0.061)
fcap_grid <- c(0.18, 0.23, 0.28, 0.35, 0.44)
fext_grid <- c(0.00, 0.06, 0.12, 0.18, 0.24)

grid_a <- expand.grid(Surface = "Discount_vs_PelagicCap", Delta_PL = dpl_grid, X2_Value = fcap_grid, Scenario = names(SCENARIO_PARAMS), stringsAsFactors = FALSE)
grid_b <- expand.grid(Surface = "Discount_vs_ExternalF", Delta_PL = dpl_grid, X2_Value = fext_grid, Scenario = names(SCENARIO_PARAMS), stringsAsFactors = FALSE)
phase_tasks <- bind_rows(grid_a, grid_b)

phase_res <- parallel::mclapply(seq_len(nrow(phase_tasks)), function(idx) {
  set.seed(12000L + idx)
  surf <- phase_tasks$Surface[idx]
  dpl <- phase_tasks$Delta_PL[idx]
  dse <- 0.035 + (dpl - 0.035) / 3
  x2 <- phase_tasks$X2_Value[idx]
  sc <- phase_tasks$Scenario[idx]
  p <- SCENARIO_PARAMS[[sc]]
  disc_v <- c(DK = 0.035, PL = dpl, SE = dse)

  fup <- if (surf == "Discount_vs_PelagicCap") c(rep(x2, 6), rep(1.0, 3)) else rep(1.0, 9)
  foth <- if (surf == "Discount_vs_ExternalF") rep(x2, 3) else c(0, 0, 0)

  eq <- solve_regime_equilibria(
    Td = p$Tdif, Sd = p$Sdif,
    discount_override = disc_v,
    F_upper_vec = fup,
    F_other = foth,
    fp_tol = 8e-5, fp_max_iter = 60, verify_nash = FALSE,
    fast_grid = TRUE, warm_sols = base_warm[[sc]]
  )
  st <- summarize_pfg_stability(eq$payoffs)
  data.frame(
    Surface = surf,
    Scenario = sc,
    Delta_DK = 0.035,
    Delta_PL = dpl,
    Delta_SE = dse,
    X2_Value = x2,
    NC_Total_MEUR = st$NC_Total / 1e6,
    GC_Total_MEUR = st$GC_Total / 1e6,
    Surplus_MEUR = st$Surplus / 1e6,
    PFG_Slack_MEUR = st$PFG_Slack / 1e6,
    Delta_Core_NonEmpty = st$Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = st$PFG_Is_DeltaNucleolus,
    Min_Pair_Over_Third_MEUR = (min(st$PFG_PairSlacks) - st$PFG_Slack / 3) / 1e6,
    PFG_DK_Transfer_MEUR = st$PFG_Tr[["DK"]] / 1e6,
    stringsAsFactors = FALSE
  )
}, mc.cores = n_cores)
stopifnot(length(phase_res) == nrow(phase_tasks), !any(vapply(phase_res, inherits, logical(1), "try-error")))
phase_df <- bind_rows(phase_res)
write.csv(phase_df, file.path(results_dir, "Stability_Phase_Grid.csv"), row.names = FALSE)
message("Completed sensitivity, feedback HCR, stochastic MC/reopt, parameter elasticity, and 2D stability phase grids.")

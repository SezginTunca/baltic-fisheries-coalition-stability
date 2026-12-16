#!/usr/bin/env Rscript
# 10_ISIMIP3b_Transient_IDP_Stability.R
# Transient CMIP6 projections, continuation stability, and regional Baltic envelope:
#   1. Solves the 5-coalition PFG game along transient CMIP6 ISIMIP3b trajectories
#      (SSP1-2.6, SSP3-7.0, SSP5-8.5, 2025-2100) using a causal two-year salinity lag
#      (pscal_mode = "lag2", zero circular wrapping) for Multi-GCM Ensemble Mean
#      and individual GCMs (GFDL-ESM4, IPSL-CM6A-LR, MPI-ESM1-2-HR).
#   2. Evaluates transient forcing sensitivity on ENSEMBLE_MEAN comparing:
#        - pscal_mode in {"lag2", "contemp", "lead2_clamp"}
#        - climate sensitivity scaling env_beta_mult in {0.8, 1.0, 1.2}
#   3. Computes piecewise open-loop decadal continuation subgames (2025..2085) along GC
#      biomass state, testing both remaining-horizon core margins and annually balanced
#      initial treaty escrow schedules.
#   4. Evaluates individual-GCM continuation spreads and closed-loop HCR continuation (2025..2085).
#   5. Evaluates the stationary regional Baltic coupled-ocean hydrographic envelope (+1.8/+3.6 C).

suppressPackageStartupMessages({
  library(dplyr)
  library(parallel)
})

get_script_path <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) return(normalizePath(sub("^--file=", "", file_arg[1])))
  NULL
}
sp <- get_script_path()
if (!is.null(sp)) setwd(normalizePath(file.path(dirname(sp), "..")))

source("Code/00_Model_Core.R")
source("Code/00_Solver_Helpers.R")
set.seed(2026)

dir.create("Results", recursive = TRUE, showWarnings = FALSE)

clim <- read.csv("Data/isimip3b_baltic_climate_trajectories.csv", stringsAsFactors = FALSE)
t_max_ssp <- 75

ssp_list <- c("SSP126", "SSP370", "SSP585")
gcms_all <- c("ENSEMBLE_MEAN", "gfdl-esm4", "ipsl-cm6a-lr", "mpi-esm1-2-hr")
n_cores <- min(6L, max(1L, parallel::detectCores() - 1L))
cat(sprintf("Running Pillar 3 ISIMIP3b (pscal_mode='lag2') + decadal checkpoints across %d workers...\n", n_cores))
incremental <- (Sys.getenv("BALMAR_INCREMENTAL") == "1") && file.exists("Results/ISIMIP3b_SSP_Stability.csv")

if (!incremental) {

  tasks_grid <- expand.grid(Scenario = ssp_list, GCM = gcms_all, stringsAsFactors = FALSE)
  res_list <- parallel::mclapply(seq_len(nrow(tasks_grid)), function(idx) {
    set.seed(2026L + idx)
    gcm <- tasks_grid$GCM[idx]
    sc <- tasks_grid$Scenario[idx]
    sub <- clim %>% filter(GCM == gcm, Scenario == sc) %>% arrange(Year)
    stopifnot(nrow(sub) == 76, sub$Year[1] == 2025, sub$Year[76] == 2100)
    S0_anom <- sub$dS_JJA_psu[1]
    T_vec <- sub$dT_MAM_C[2:76]
    S_vec <- sub$dS_JJA_psu[2:76]

    verify_flag <- (gcm == "ENSEMBLE_MEAN")
    eq <- solve_regime_equilibria(
      Td = 0, Sd = 0, t_max = t_max_ssp,
      T_anom_vec = T_vec, S_anom_vec = S_vec,
      pscal_mode = "lag2", S0_anom = S0_anom,
      verify_nash = verify_flag
    )
    if (verify_flag) stopifnot(eq$all_converged, eq$max_dev_meur < 0.05)
    st <- summarize_pfg_stability(eq$payoffs)

    row_df <- data.frame(
      GCM = gcm,
      Scenario = sc,
      dT_2050_C = sub$dT_MAM_C[sub$Year == 2050],
      dT_2100_C = sub$dT_MAM_C[sub$Year == 2100],
      dS_2100_psu = sub$dS_JJA_psu[sub$Year == 2100],
      dT_2041_2060_C = mean(sub$dT_MAM_C[sub$Year >= 2041 & sub$Year <= 2060]),
      dS_2041_2060_psu = mean(sub$dS_JJA_psu[sub$Year >= 2041 & sub$Year <= 2060]),
      dT_2081_2100_C = mean(sub$dT_MAM_C[sub$Year >= 2081 & sub$Year <= 2100]),
      dS_2081_2100_psu = mean(sub$dS_JJA_psu[sub$Year >= 2081 & sub$Year <= 2100]),
      NC_Total_MEUR = st$NC_Total / 1e6,
      GC_Total_MEUR = st$GC_Total / 1e6,
      Surplus_MEUR = st$Surplus / 1e6,
      PL_IR_MEUR = st$GC_minus_NC[["PL"]] / 1e6,
      SE_IR_MEUR = st$GC_minus_NC[["SE"]] / 1e6,
      PFG_Slack_MEUR = st$PFG_Slack / 1e6,
      NBS_DK_gap_MEUR = (st$NBS_Alloc[["DK"]] - st$FR[["DK"]]) / 1e6,
      Shap_DK_gap_MEUR = (st$Shap_Alloc[["DK"]] - st$FR[["DK"]]) / 1e6,
      PFG_DK_Tr_MEUR = st$PFG_Tr[["DK"]] / 1e6,
      PFG_PL_Tr_MEUR = st$PFG_Tr[["PL"]] / 1e6,
      PFG_SE_Tr_MEUR = st$PFG_Tr[["SE"]] / 1e6,
      Exact_Nuc_DK_Tr_MEUR = st$Exact_Nuc_Tr[["DK"]] / 1e6,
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
    list(gcm = gcm, sc = sc, row_df = row_df,
         bundle = list(eq = eq, st = st, T_vec = T_vec, S_vec = S_vec, S0_anom = S0_anom, years = sub$Year))
  }, mc.cores = n_cores)

  stopifnot(length(res_list) == nrow(tasks_grid), !any(vapply(res_list, inherits, logical(1), "try-error")))

  ssp_df <- bind_rows(lapply(res_list, `[[`, "row_df"))
  write.csv(ssp_df, "Results/ISIMIP3b_SSP_Stability.csv", row.names = FALSE)

  all_bundles <- list()
  ens_solutions <- list()
  for (item in res_list) {
    all_bundles[[paste(item$gcm, item$sc, sep = "__")]] <- item$bundle
    if (item$gcm == "ENSEMBLE_MEAN") ens_solutions[[item$sc]] <- item$bundle
  }

  # 2. Forcing specification & coefficient sensitivity on ENSEMBLE_MEAN
  sens_grid <- expand.grid(
    Scenario = ssp_list,
    Spec = c("lag2_beta1.0", "contemp_beta1.0", "lead2_clamp_beta1.0", "lag2_beta0.8", "lag2_beta1.2"),
    stringsAsFactors = FALSE
  )
  cat(sprintf("Running %d transient salinity-lag & beta sensitivity checks...\n", nrow(sens_grid)))
  forc_rows <- parallel::mclapply(seq_len(nrow(sens_grid)), function(idx) {
    set.seed(5000L + idx)
    sc <- sens_grid$Scenario[idx]
    spec <- sens_grid$Spec[idx]
    bundle <- ens_solutions[[sc]]
    pmode <- if (grepl("^contemp", spec)) "contemp" else if (grepl("^lead2_clamp", spec)) "lead2_clamp" else "lag2"
    bmult <- if (grepl("beta0.8", spec)) 0.8 else if (grepl("beta1.2", spec)) 1.2 else 1.0

    if (spec == "lag2_beta1.0") {
      st <- bundle$st; eq <- bundle$eq
    } else {
      eq <- solve_regime_equilibria(
        Td = 0, Sd = 0, t_max = t_max_ssp,
        T_anom_vec = bundle$T_vec, S_anom_vec = bundle$S_vec,
        pscal_mode = pmode, env_beta_mult = bmult, S0_anom = bundle$S0_anom,
        verify_nash = FALSE
      )
      st <- summarize_pfg_stability(eq$payoffs)
    }
    data.frame(
      Scenario = sc, Spec = spec, Pscal_Mode = pmode, Env_Beta_Mult = bmult,
      NC_Total_MEUR = st$NC_Total / 1e6,
      GC_Total_MEUR = st$GC_Total / 1e6,
      Surplus_MEUR = st$Surplus / 1e6,
      PFG_Slack_MEUR = st$PFG_Slack / 1e6,
      PFG_DK_Tr_MEUR = st$PFG_Tr[["DK"]] / 1e6,
      Delta_Core_NonEmpty = st$Delta_Core_NonEmpty,
      PFG_Is_DeltaNucleolus = st$PFG_Is_DeltaNucleolus,
      stringsAsFactors = FALSE
    )
  }, mc.cores = n_cores)
  stopifnot(length(forc_rows) == nrow(sens_grid), !any(vapply(forc_rows, inherits, logical(1), "try-error")))
  write.csv(bind_rows(forc_rows), "Results/ISIMIP3b_Forcing_Sensitivity.csv", row.names = FALSE)

  # 3. Piecewise Open-Loop Decadal Continuation Subgames (2025..2085)
  checkpoints_k <- c(0, 10, 20, 30, 40, 50, 60)
  pv_factor <- function(r, T_len) sum(1 / (1 + r)^(0:T_len))

  idp_tasks <- expand.grid(k = checkpoints_k, Scenario = ssp_list, stringsAsFactors = FALSE)
  idp_rows <- parallel::mclapply(seq_len(nrow(idp_tasks)), function(idx) {
    set.seed(3000L + idx)
    sc <- idp_tasks$Scenario[idx]
    k <- idp_tasks$k[idx]
    bundle <- ens_solutions[[sc]]
    x_gc <- bundle$eq$solutions$GC$x
    ssb_gc <- simulate_biomass(
      x_gc, t_max = t_max_ssp, T_anom_vec = bundle$T_vec, S_anom_vec = bundle$S_vec,
      pscal_mode = "lag2", S0_anom = bundle$S0_anom
    )
    x_state_gc <- ssb_gc / BALMAR_KAPPA

    tr0 <- bundle$st$PFG_Tr
    # Country-specific annuity equivalents (reference) and common-rate escrow cash-balanced flow
    ann_static <- c(
      DK = tr0[["DK"]] / pv_factor(ECON_DISCOUNT[["DK"]], t_max_ssp),
      PL = tr0[["PL"]] / pv_factor(ECON_DISCOUNT[["PL"]], t_max_ssp),
      SE = tr0[["SE"]] / pv_factor(ECON_DISCOUNT[["SE"]], t_max_ssp)
    )
    escrow_static <- tr0 / pv_factor(ECON_DISCOUNT[["DK"]], t_max_ssp)

    tau_yr <- 2025 + k
    t_rem <- t_max_ssp - k
    x_k <- as.numeric(x_state_gc[, k + 1])
    T_rem <- bundle$T_vec[(k + 1):t_max_ssp]
    S_rem <- bundle$S_vec[(k + 1):t_max_ssp]
    S0_k <- if (k == 0) bundle$S0_anom else bundle$S_vec[k]

    if (k == 0) {
      st_k <- bundle$st; eq_k <- bundle$eq
    } else {
      eq_k <- solve_regime_equilibria(
        Td = 0, Sd = 0, t_max = t_rem,
        T_anom_vec = T_rem, S_anom_vec = S_rem,
        x0_override = x_k, pscal_mode = "lag2", S0_anom = S0_k,
        u0_mode = "endogenous",
        verify_nash = FALSE
      )
      st_k <- summarize_pfg_stability(eq_k$payoffs)
    }

    cont_static <- c(
      DK = eq_k$payoffs$GC[["DK"]] + ann_static[["DK"]] * pv_factor(ECON_DISCOUNT[["DK"]], t_rem),
      PL = eq_k$payoffs$GC[["PL"]] + ann_static[["PL"]] * pv_factor(ECON_DISCOUNT[["PL"]], t_rem),
      SE = eq_k$payoffs$GC[["SE"]] + ann_static[["SE"]] * pv_factor(ECON_DISCOUNT[["SE"]], t_rem)
    )
    min_static_vs_fr <- min(cont_static - st_k$FR) / 1e6
    dk_static_vs_fr <- (cont_static[["DK"]] - st_k$FR[["DK"]]) / 1e6

    cont_escrow <- c(
      DK = eq_k$payoffs$GC[["DK"]] + escrow_static[["DK"]] * pv_factor(ECON_DISCOUNT[["DK"]], t_rem),
      PL = eq_k$payoffs$GC[["PL"]] + escrow_static[["PL"]] * pv_factor(ECON_DISCOUNT[["PL"]], t_rem),
      SE = eq_k$payoffs$GC[["SE"]] + escrow_static[["SE"]] * pv_factor(ECON_DISCOUNT[["SE"]], t_rem)
    )
    min_escrow_vs_fr <- min(cont_escrow - st_k$FR) / 1e6

    ann_pfg_k <- c(
      DK = st_k$PFG_Tr[["DK"]] / pv_factor(ECON_DISCOUNT[["DK"]], t_rem),
      PL = st_k$PFG_Tr[["PL"]] / pv_factor(ECON_DISCOUNT[["PL"]], t_rem),
      SE = st_k$PFG_Tr[["SE"]] / pv_factor(ECON_DISCOUNT[["SE"]], t_rem)
    )

    data.frame(
      Scenario = sc,
      Checkpoint_Year = tau_yr,
      Remaining_Horizon = t_rem,
      Cod_SSB_Mt = ssb_gc[3, k + 1] / 1e9,
      Cont_Surplus_MEUR = st_k$Surplus / 1e6,
      Cont_PFG_Slack_MEUR = st_k$PFG_Slack / 1e6,
      Cont_PFG_DK_Tr_MEUR = st_k$PFG_Tr[["DK"]] / 1e6,
      Cont_Ann_DK_Tr_MEUR_yr = ann_pfg_k[["DK"]] / 1e6,
      Cont_Delta_Core_OK = st_k$Delta_Core_NonEmpty,
      Static_DK_vs_FR_MEUR = dk_static_vs_fr,
      Static_Min_vs_FR_MEUR = min_static_vs_fr,
      Static_Escrow_Min_vs_FR_MEUR = min_escrow_vs_fr,
      Static_Schedule_Stable = (min_static_vs_fr >= -1e-3),
      stringsAsFactors = FALSE
    )
  }, mc.cores = n_cores)

  stopifnot(length(idp_rows) == nrow(idp_tasks), !any(vapply(idp_rows, inherits, logical(1), "try-error")))
  idp_df <- bind_rows(idp_rows) %>% arrange(Scenario, Checkpoint_Year)
  write.csv(idp_df, "Results/ISIMIP3b_IDP_Checkpoints.csv", row.names = FALSE)

  # 4. Individual CMIP6 GCM Continuation Band + Closed-Loop Feedback HCR Continuation (2025..2085)
  cat("Computing individual GCM decadal continuation bands & closed-loop HCR continuation...\n")
  ens_hcr_solutions <- parallel::mclapply(ssp_list, function(sc) {
    set.seed(7000L + match(sc, ssp_list))
    b <- ens_solutions[[sc]]
    eq <- solve_regime_equilibria(
      Td = 0, Sd = 0, t_max = t_max_ssp,
      T_anom_vec = b$T_vec, S_anom_vec = b$S_vec,
      pscal_mode = "lag2", S0_anom = b$S0_anom,
      hcr_mode = "hockey_stick", fp_tol = 1e-4, fp_damping = 0.35, fp_max_iter = 70,
      verify_nash = FALSE, fast_grid = TRUE, warm_sols = b$eq$solutions
    )
    st <- summarize_pfg_stability(eq$payoffs)
    list(eq = eq, st = st, T_vec = b$T_vec, S_vec = b$S_vec, S0_anom = b$S0_anom)
  }, mc.cores = min(3L, n_cores))
  names(ens_hcr_solutions) <- ssp_list

  band_series <- c("gfdl-esm4", "ipsl-cm6a-lr", "mpi-esm1-2-hr", "ENSEMBLE_MEAN_HCR")
  band_tasks <- expand.grid(k = checkpoints_k, Scenario = ssp_list, Series = band_series, stringsAsFactors = FALSE)
  band_rows <- parallel::mclapply(seq_len(nrow(band_tasks)), function(idx) {
    set.seed(7500L + idx)
    sc <- band_tasks$Scenario[idx]
    k <- band_tasks$k[idx]
    ser_name <- band_tasks$Series[idx]
    is_hcr <- (ser_name == "ENSEMBLE_MEAN_HCR")
    hmode <- if (is_hcr) "hockey_stick" else "constant"
    bundle <- if (is_hcr) ens_hcr_solutions[[sc]] else all_bundles[[paste(ser_name, sc, sep = "__")]]

    x_gc <- bundle$eq$solutions$GC$x
    ssb_gc <- simulate_biomass(
      x_gc, t_max = t_max_ssp, T_anom_vec = bundle$T_vec, S_anom_vec = bundle$S_vec,
      pscal_mode = "lag2", S0_anom = bundle$S0_anom, hcr_mode = hmode
    )
    x_state_gc <- ssb_gc / BALMAR_KAPPA
    tau_yr <- 2025 + k
    t_rem <- t_max_ssp - k
    x_k <- as.numeric(x_state_gc[, k + 1])
    T_rem <- bundle$T_vec[(k + 1):t_max_ssp]
    S_rem <- bundle$S_vec[(k + 1):t_max_ssp]
    S0_k <- if (k == 0) bundle$S0_anom else bundle$S_vec[k]

    if (k == 0) {
      st_k <- bundle$st
    } else {
      eq_k <- solve_regime_equilibria(
        Td = 0, Sd = 0, t_max = t_rem,
        T_anom_vec = T_rem, S_anom_vec = S_rem,
        x0_override = x_k, pscal_mode = "lag2", S0_anom = S0_k,
        u0_mode = "endogenous", hcr_mode = hmode,
        fp_tol = 1e-4, fp_max_iter = 70, fp_damping = if (is_hcr) 0.35 else 0.5,
        verify_nash = FALSE, fast_grid = TRUE, warm_sols = bundle$eq$solutions
      )
      st_k <- summarize_pfg_stability(eq_k$payoffs)
    }

    data.frame(
      Series = ser_name,
      Control_Mode = if (is_hcr) "Closed_Loop_HCR" else "Open_Loop",
      Scenario = sc,
      Checkpoint_Year = tau_yr,
      Remaining_Horizon = t_rem,
      Cont_Surplus_MEUR = st_k$Surplus / 1e6,
      Cont_PFG_Slack_MEUR = st_k$PFG_Slack / 1e6,
      Cont_Delta_Core_OK = st_k$Delta_Core_NonEmpty,
      stringsAsFactors = FALSE
    )
  }, mc.cores = n_cores)
  stopifnot(length(band_rows) == nrow(band_tasks), !any(vapply(band_rows, inherits, logical(1), "try-error")))

  ens_ol_rows <- idp_df %>%
    transmute(
      Series = "ENSEMBLE_MEAN",
      Control_Mode = "Open_Loop",
      Scenario, Checkpoint_Year, Remaining_Horizon,
      Cont_Surplus_MEUR, Cont_PFG_Slack_MEUR, Cont_Delta_Core_OK
    )
  gcm_band_df <- bind_rows(ens_ol_rows, bind_rows(band_rows)) %>% arrange(Series, Scenario, Checkpoint_Year)
  write.csv(gcm_band_df, "Results/ISIMIP3b_IDP_GCM_Band.csv", row.names = FALSE)
} else {
  cat("BALMAR_INCREMENTAL=1: enriching ISIMIP3b_SSP_Stability.csv with 20-year climate window means & Rel_PFG_Margin_Pct...\n")
  ssp_prev <- read.csv("Results/ISIMIP3b_SSP_Stability.csv", stringsAsFactors = FALSE) %>%
    select(-any_of(c("dT_2041_2060_C", "dS_2041_2060_psu", "dT_2081_2100_C", "dS_2081_2100_psu", "Rel_PFG_Margin_Pct")))
  clim_win <- clim %>%
    group_by(GCM, Scenario) %>%
    summarise(
      dT_2041_2060_C = mean(dT_MAM_C[Year >= 2041 & Year <= 2060]),
      dS_2041_2060_psu = mean(dS_JJA_psu[Year >= 2041 & Year <= 2060]),
      dT_2081_2100_C = mean(dT_MAM_C[Year >= 2081 & Year <= 2100]),
      dS_2081_2100_psu = mean(dS_JJA_psu[Year >= 2081 & Year <= 2100]),
      .groups = "drop"
    )
  ssp_prev <- ssp_prev %>%
    left_join(clim_win, by = c("GCM", "Scenario")) %>%
    mutate(Rel_PFG_Margin_Pct = 100 * PFG_Slack_MEUR / GC_Total_MEUR) %>%
    relocate(dT_2041_2060_C, dS_2041_2060_psu, dT_2081_2100_C, dS_2081_2100_psu, .after = dS_2100_psu)
  write.csv(ssp_prev, "Results/ISIMIP3b_SSP_Stability.csv", row.names = FALSE)
}

# 5. Regional Baltic coupled-ocean hydrographic envelope (Meier et al., 2022)
cat("Solving 6 regional Baltic coupled-ocean hydrographic envelope regimes...\n")
sols_v2 <- read.csv("Results/Coalition_Solutions.csv", stringsAsFactors = FALSE)
warm_s2 <- lapply(c("NC", "GC", "C1", "C2", "C3"), function(stt) {
  r <- sols_v2[sols_v2$Scenario == "S2" & sols_v2$Structure == stt, ]
  c(r$Fs_DK, r$Fs_PL, r$Fs_SE, r$Fh_DK, r$Fh_PL, r$Fh_SE, r$Fc_DK, r$Fc_PL, r$Fc_SE)
})
names(warm_s2) <- c("NC", "GC", "C1", "C2", "C3")

reg_grid <- expand.grid(
  dT_C = c(1.8, 3.6),
  dS_psu = c(-1.0, -0.4, 0.0),
  stringsAsFactors = FALSE
)
reg_rows <- parallel::mclapply(seq_len(nrow(reg_grid)), function(idx) {
  set.seed(8800L + idx)
  dt <- reg_grid$dT_C[idx]
  ds <- reg_grid$dS_psu[idx]
  eq <- solve_regime_equilibria(Td = dt, Sd = ds, warm_sols = warm_s2, verify_nash = TRUE)
  stopifnot(eq$all_converged, eq$max_dev_meur < 0.05)
  st <- summarize_pfg_stability(eq$payoffs)
  data.frame(
    Envelope_Case = sprintf("Regional Baltic (+%.1f C, %+.1f psu)", dt, ds),
    dT_C = dt,
    dS_psu = ds,
    NC_Total_MEUR = st$NC_Total / 1e6,
    GC_Total_MEUR = st$GC_Total / 1e6,
    Surplus_MEUR = st$Surplus / 1e6,
    PL_IR_MEUR = st$GC_minus_NC[["PL"]] / 1e6,
    SE_IR_MEUR = st$GC_minus_NC[["SE"]] / 1e6,
    PFG_Slack_MEUR = st$PFG_Slack / 1e6,
    Third_Slack_MEUR = st$PFG_Slack / 3e6,
    Rel_PFG_Margin_Pct = st$Rel_PFG_Margin_Pct,
    PFG_DK_Tr_MEUR = st$PFG_Tr[["DK"]] / 1e6,
    Exact_Nuc_DK_Tr_MEUR = st$Exact_Nuc_Tr[["DK"]] / 1e6,
    PairSlack_DKPL_MEUR = st$PFG_PairSlacks[["DKPL"]] / 1e6,
    PairSlack_DKSE_MEUR = st$PFG_PairSlacks[["DKSE"]] / 1e6,
    PairSlack_PLSE_MEUR = st$PFG_PairSlacks[["PLSE"]] / 1e6,
    Delta_Core_NonEmpty = st$Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = st$PFG_Is_DeltaNucleolus,
    Max_Dev_MEUR = eq$max_dev_meur,
    stringsAsFactors = FALSE
  )
}, mc.cores = n_cores)
stopifnot(length(reg_rows) == nrow(reg_grid), !any(vapply(reg_rows, inherits, logical(1), "try-error")))
write.csv(bind_rows(reg_rows), "Results/Regional_Baltic_Climate_Envelope.csv", row.names = FALSE)
cat("Completed Pillar 3: ISIMIP3b Transient CMIP6 (lag2), GCM Band, Closed-Loop HCR, Decadal Continuation, & Regional Envelope.\n")

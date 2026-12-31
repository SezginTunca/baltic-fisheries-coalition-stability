#!/usr/bin/env Rscript
# 10_ISIMIP3b_Transient_IDP_Stability.R
# Transient CMIP6 projections, continuation stability, cod-collapse climate test, and regional envelope:
#   1. Solves the 5-coalition PFG game along 2025-2100 transient pathways (SSP1-2.6, SSP3-7.0, SSP5-8.5)
#      using uncorrected ISIMIP3b 1-degree CMIP6 spring SST anomalies (dT_MAM_C relative to each model's
#      1975-2010 historical climatology) paired with a regional coupled-ocean bottom-salinity linear ramp
#      (central dS_end = -0.4 psu by 2100, causal 2-year salinity lag pscal_mode = "lag2", S0_anom = 0).
#      Every run starts in 2025 from the observed composite 2023-2024 Baltic stock state x0_2024 with
#      endogenous step-0 forcing (u0_mode = "endogenous"), and verifies Nash optimality (max_dev < 0.05 M EUR)
#      across ALL series (Multi-GCM Ensemble Mean, GFDL-ESM4, IPSL-CM6A-LR, and MPI-ESM1-2-HR).
#   2. Evaluates 24 forcing-sensitivity specifications on ENSEMBLE_MEAN comparing:
#        - bottom-salinity ramp brackets: 0.0 psu, -0.4 psu (primary), -1.0 psu (Meier et al., 2022)
#        - uncorrected ESM sea-surface salinity (dS_JJA_psu) as an explicitly labelled stress test
#        - salinity-lag timing (lag2, contemp, lead2_clamp) and climate-forcing slopes (env_beta_mult = 0.8, 1.2)
#   3. Computes piecewise open-loop decadal continuation subgames (2025..2085) along the GC biomass state
#      (simulated from x0_2024 with endogenous step-0 forcing), testing remaining-horizon core margins and
#      fixed 2025 payment schedules.
#   4. Evaluates individual-GCM continuation spreads and closed-loop HCR continuation (2025..2085).
#   4b. Evaluates persistent Eastern Baltic cod collapse (cod_prod_mult = 0.22) plus the statutory EU
#      bycatch moratorium (F_c^tot <= 0.015) under the primary transient warming pathways (3 SSPs).
#   5. Preserves the stationary regional Baltic coupled-ocean hydrographic envelope (+1.8/+3.6 C;
#      Meier et al., 2022) unless BALMAR_RERUN_ENVELOPE=1 or the CSV is missing.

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

# Load shared reference archives: observed composite 2023-2024 Baltic stock state and Eurostat cod shares
ref_ices <- read.csv("Data/ices_reference_points.csv", stringsAsFactors = FALSE)
x0_2024 <- setNames(ref_ices$x0_Init_BALMAR, ref_ices$Species)[c("Sprat", "Herring", "Cod")]
stopifnot(length(x0_2024) == 3, all(is.finite(x0_2024)), all(x0_2024 > 0))

rs_df <- read.csv("Data/eurostat_baltic_catch_shares_2015_2024.csv", stringsAsFactors = FALSE)
rs_cod_sub <- rs_df[rs_df$Species == "COD", ]
RS_SHARES_COD <- setNames(rs_cod_sub$RS_Share, rs_cod_sub$Country)[c("DK", "PL", "SE")]
stopifnot(length(RS_SHARES_COD) == 3, abs(sum(RS_SHARES_COD) - 1.0) < 1e-4)

clim <- read.csv("Data/isimip3b_baltic_climate_trajectories.csv", stringsAsFactors = FALSE)
t_max_ssp <- 75L
years_future <- 2026:2100

# Linear bottom-salinity anomaly ramp dS_t = dS_end * (year - 2025) / 75 for years 2026..2100 (S0_anom = 0)
make_salinity_ramp <- function(dS_end) {
  dS_end * (years_future - 2025) / t_max_ssp
}

PRIMARY_DS_END <- -0.4
S_RAMP_PRIMARY <- make_salinity_ramp(PRIMARY_DS_END)
S_RAMP_2041_2060 <- mean(S_RAMP_PRIMARY[years_future >= 2041 & years_future <= 2060])
S_RAMP_2081_2100 <- mean(S_RAMP_PRIMARY[years_future >= 2081 & years_future <= 2100])

# Robust equilibrium solver wrapper: runs full Nash verification and retries once with heavier damping
solve_verified_climate <- function(..., fp_tol = 5e-6) {
  eq <- solve_regime_equilibria(..., fp_tol = fp_tol, verify_nash = TRUE)
  if (!eq$all_converged || eq$max_dev_meur >= 0.05) {
    eq2 <- solve_regime_equilibria(
      ...,
      fp_tol = 2e-5, fp_damping = 0.25, fp_max_iter = 350,
      verify_nash = TRUE, warm_sols = eq$solutions
    )
    if (eq2$max_dev_meur < eq$max_dev_meur || (eq2$all_converged && !eq$all_converged)) eq <- eq2
  }
  if (eq$max_dev_meur >= 0.05) {
    stop(sprintf("Climate solver failed Nash optimality: converged=%s, max_dev=%.5f", eq$all_converged, eq$max_dev_meur))
  }
  eq
}

ssp_list <- c("SSP126", "SSP370", "SSP585")
gcms_all <- c("ENSEMBLE_MEAN", "gfdl-esm4", "ipsl-cm6a-lr", "mpi-esm1-2-hr")
n_cores <- min(6L, max(1L, parallel::detectCores() - 1L))
cat(sprintf(
  "Running Pillar 3 ISIMIP3b (x0_2024, endogenous u0, central dS_end=%.1f psu ramp, all-GCM Nash checks) across %d workers...\n",
  PRIMARY_DS_END, n_cores
))

# ==============================================================================
# 1. Main Grid: 3 SSPs x 4 Series (Ensemble Mean + 3 Individual CMIP6 GCMs)
# ==============================================================================
tasks_grid <- expand.grid(Scenario = ssp_list, GCM = gcms_all, stringsAsFactors = FALSE)
res_list <- parallel::mclapply(seq_len(nrow(tasks_grid)), function(idx) {
  set.seed(2026L + idx)
  gcm <- tasks_grid$GCM[idx]
  sc <- tasks_grid$Scenario[idx]
  sub <- clim %>% filter(GCM == gcm, Scenario == sc) %>% arrange(Year)
  stopifnot(nrow(sub) == 76L, sub$Year[1] == 2025L, sub$Year[76] == 2100L)

  # Uncorrected ISIMIP3b spring SST anomalies (years 2026..2100) paired with central -0.4 psu bottom-salinity ramp
  T_vec <- sub$dT_MAM_C[2:76]
  S_vec <- S_RAMP_PRIMARY
  S0_anom <- 0.0
  S_esm_vec <- sub$dS_JJA_psu[2:76]
  S0_esm <- sub$dS_JJA_psu[1]

  eq <- solve_verified_climate(
    Td = 0, Sd = 0, t_max = t_max_ssp,
    T_anom_vec = T_vec, S_anom_vec = S_vec,
    x0_override = x0_2024, u0_mode = "endogenous",
    pscal_mode = "lag2", S0_anom = S0_anom
  )
  st <- summarize_pfg_stability(eq$payoffs)

  row_df <- data.frame(
    GCM = gcm,
    Scenario = sc,
    dT_2050_C = sub$dT_MAM_C[sub$Year == 2050],
    dT_2100_C = sub$dT_MAM_C[sub$Year == 2100],
    dS_2100_psu = PRIMARY_DS_END,
    dT_2041_2060_C = mean(sub$dT_MAM_C[sub$Year >= 2041 & sub$Year <= 2060]),
    dS_2041_2060_psu = S_RAMP_2041_2060,
    dT_2081_2100_C = mean(sub$dT_MAM_C[sub$Year >= 2081 & sub$Year <= 2100]),
    dS_2081_2100_psu = S_RAMP_2081_2100,
    dS_ESM_surface_2081_2100_psu = mean(sub$dS_JJA_psu[sub$Year >= 2081 & sub$Year <= 2100]),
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
  list(
    gcm = gcm, sc = sc, row_df = row_df,
    bundle = list(
      eq = eq, st = st, x0 = x0_2024,
      T_vec = T_vec, S_vec = S_vec, S0_anom = S0_anom,
      S_esm_vec = S_esm_vec, S0_esm = S0_esm,
      years = sub$Year
    )
  )
}, mc.cores = n_cores)

errs1 <- which(vapply(res_list, inherits, logical(1), "try-error"))
if (length(errs1) > 0) {
  for (i in errs1) cat("Section 1 worker error idx=", i, ":", as.character(res_list[[i]]), "\n")
  stop("Section 1 failed on workers: ", paste(errs1, collapse = ", "))
}
stopifnot(length(res_list) == nrow(tasks_grid))

ssp_df <- bind_rows(lapply(res_list, `[[`, "row_df"))
write.csv(ssp_df, "Results/ISIMIP3b_SSP_Stability.csv", row.names = FALSE)
cat(sprintf("Saved Results/ISIMIP3b_SSP_Stability.csv (%d rows, max_dev=%.5f MEUR)\n",
            nrow(ssp_df), max(ssp_df$Max_Dev_MEUR)))

all_bundles <- list()
ens_solutions <- list()
for (item in res_list) {
  all_bundles[[paste(item$gcm, item$sc, sep = "__")]] <- item$bundle
  if (item$gcm == "ENSEMBLE_MEAN") ens_solutions[[item$sc]] <- item$bundle
}

# ==============================================================================
# 2. Forcing Sensitivity on ENSEMBLE_MEAN (24 runs: Salinity Brackets, ESM Surface
#    Stress Test, Salinity Lag Timing, and Environmental Forcing Slopes)
# ==============================================================================
sens_specs <- c(
  "primary_ramp-0.4_lag2_beta1.0",
  "ramp0.0",
  "ramp-1.0",
  "esm_surface_salinity_stress",
  "contemp_beta1.0",
  "lead2_clamp_beta1.0",
  "lag2_beta0.8",
  "lag2_beta1.2"
)
sens_grid <- expand.grid(Scenario = ssp_list, Spec = sens_specs, stringsAsFactors = FALSE)
cat(sprintf("Running %d transient salinity-bracket, ESM-surface stress, lag, and slope checks...\n", nrow(sens_grid)))

forc_rows <- parallel::mclapply(seq_len(nrow(sens_grid)), function(idx) {
  set.seed(5000L + idx)
  sc <- sens_grid$Scenario[idx]
  spec <- sens_grid$Spec[idx]
  bundle <- ens_solutions[[sc]]

  pmode <- if (spec == "contemp_beta1.0") "contemp" else if (spec == "lead2_clamp_beta1.0") "lead2_clamp" else "lag2"
  bmult <- if (spec == "lag2_beta0.8") 0.8 else if (spec == "lag2_beta1.2") 1.2 else 1.0

  if (spec == "ramp0.0") {
    s_use <- make_salinity_ramp(0.0); s0_use <- 0.0; sal_lbl <- "Ramp 0.0 psu (zero freshening)"
  } else if (spec == "ramp-1.0") {
    s_use <- make_salinity_ramp(-1.0); s0_use <- 0.0; sal_lbl <- "Ramp -1.0 psu (strong freshening)"
  } else if (spec == "esm_surface_salinity_stress") {
    s_use <- bundle$S_esm_vec; s0_use <- bundle$S0_esm; sal_lbl <- "ESM sea-surface salinity (stress test)"
  } else {
    s_use <- bundle$S_vec; s0_use <- bundle$S0_anom; sal_lbl <- "Ramp -0.4 psu (primary)"
  }

  if (spec == "primary_ramp-0.4_lag2_beta1.0") {
    st <- bundle$st
  } else {
    eq <- solve_regime_equilibria(
      Td = 0, Sd = 0, t_max = t_max_ssp,
      T_anom_vec = bundle$T_vec, S_anom_vec = s_use,
      x0_override = x0_2024, u0_mode = "endogenous",
      pscal_mode = pmode, env_beta_mult = bmult, S0_anom = s0_use,
      warm_sols = bundle$eq$solutions,
      verify_nash = FALSE
    )
    st <- summarize_pfg_stability(eq$payoffs)
  }

  data.frame(
    Scenario = sc, Spec = spec, Salinity_Forcing = sal_lbl, Pscal_Mode = pmode, Env_Beta_Mult = bmult,
    NC_Total_MEUR = st$NC_Total / 1e6,
    GC_Total_MEUR = st$GC_Total / 1e6,
    Surplus_MEUR = st$Surplus / 1e6,
    PFG_Slack_MEUR = st$PFG_Slack / 1e6,
    PFG_DK_Tr_MEUR = st$PFG_Tr[["DK"]] / 1e6,
    Exact_Nuc_DK_Tr_MEUR = st$Exact_Nuc_Tr[["DK"]] / 1e6,
    Delta_Core_NonEmpty = st$Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = st$PFG_Is_DeltaNucleolus,
    stringsAsFactors = FALSE
  )
}, mc.cores = n_cores)

stopifnot(length(forc_rows) == nrow(sens_grid), !any(vapply(forc_rows, inherits, logical(1), "try-error")))
write.csv(bind_rows(forc_rows), "Results/ISIMIP3b_Forcing_Sensitivity.csv", row.names = FALSE)
cat(sprintf("Saved Results/ISIMIP3b_Forcing_Sensitivity.csv (%d rows)\n", nrow(sens_grid)))

# ==============================================================================
# 3. Piecewise Open-Loop Decadal Continuation Subgames (2025..2085)
# ==============================================================================
# At each checkpoint tau = 2025 + k, remaining horizon t_rem = 75 - k spans (t_rem + 1) annual cash flows,
# matching pv_factor(r, T_len) = sum_{t=0}^{T_len} (1 + r)^-t. The k = 0 GC biomass trajectory is simulated
# from x0_2024 with u0_mode = "endogenous", and every subgame k > 0 restarts from state x_k with endogenous u0.
checkpoints_k <- c(0L, 10L, 20L, 30L, 40L, 50L, 60L)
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
    x0_override = bundle$x0, u0_mode = "endogenous",
    pscal_mode = "lag2", S0_anom = bundle$S0_anom
  )
  x_state_gc <- ssb_gc / BALMAR_KAPPA

  tr0 <- bundle$st$PFG_Tr
  ann_static <- c(
    DK = tr0[["DK"]] / pv_factor(ECON_DISCOUNT[["DK"]], t_max_ssp),
    PL = tr0[["PL"]] / pv_factor(ECON_DISCOUNT[["PL"]], t_max_ssp),
    SE = tr0[["SE"]] / pv_factor(ECON_DISCOUNT[["SE"]], t_max_ssp)
  )
  escrow_static <- tr0 / pv_factor(ECON_DISCOUNT[["DK"]], t_max_ssp)

  tau_yr <- 2025L + k
  t_rem <- t_max_ssp - k
  x_k <- as.numeric(x_state_gc[, k + 1L])
  T_rem <- bundle$T_vec[(k + 1L):t_max_ssp]
  S_rem <- bundle$S_vec[(k + 1L):t_max_ssp]
  S0_k <- if (k == 0L) bundle$S0_anom else bundle$S_vec[k]

  if (k == 0L) {
    st_k <- bundle$st; eq_k <- bundle$eq
  } else {
    eq_k <- solve_regime_equilibria(
      Td = 0, Sd = 0, t_max = t_rem,
      T_anom_vec = T_rem, S_anom_vec = S_rem,
      x0_override = x_k, pscal_mode = "lag2", S0_anom = S0_k,
      u0_mode = "endogenous",
      warm_sols = bundle$eq$solutions,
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
    Cod_SSB_Mt = ssb_gc[3, k + 1L] / 1e9,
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
cat(sprintf("Saved Results/ISIMIP3b_IDP_Checkpoints.csv (%d rows)\n", nrow(idp_df)))

# ==============================================================================
# 4. Individual CMIP6 GCM Continuation Band + Closed-Loop HCR Continuation
# ==============================================================================
cat("Computing individual GCM decadal continuation bands & closed-loop HCR continuation...\n")
ens_hcr_solutions <- parallel::mclapply(ssp_list, function(sc) {
  set.seed(7000L + match(sc, ssp_list))
  b <- ens_solutions[[sc]]
  eq <- solve_regime_equilibria(
    Td = 0, Sd = 0, t_max = t_max_ssp,
    T_anom_vec = b$T_vec, S_anom_vec = b$S_vec,
    x0_override = b$x0, u0_mode = "endogenous",
    pscal_mode = "lag2", S0_anom = b$S0_anom,
    hcr_mode = "hockey_stick", fp_tol = 1e-4, fp_damping = 0.35, fp_max_iter = 70,
    verify_nash = FALSE, fast_grid = TRUE, warm_sols = b$eq$solutions
  )
  st <- summarize_pfg_stability(eq$payoffs)
  list(eq = eq, st = st, x0 = b$x0, T_vec = b$T_vec, S_vec = b$S_vec, S0_anom = b$S0_anom)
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
    x0_override = bundle$x0, u0_mode = "endogenous",
    pscal_mode = "lag2", S0_anom = bundle$S0_anom, hcr_mode = hmode
  )
  x_state_gc <- ssb_gc / BALMAR_KAPPA
  tau_yr <- 2025L + k
  t_rem <- t_max_ssp - k
  x_k <- as.numeric(x_state_gc[, k + 1L])
  T_rem <- bundle$T_vec[(k + 1L):t_max_ssp]
  S_rem <- bundle$S_vec[(k + 1L):t_max_ssp]
  S0_k <- if (k == 0L) bundle$S0_anom else bundle$S_vec[k]

  if (k == 0L) {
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
cat(sprintf("Saved Results/ISIMIP3b_IDP_GCM_Band.csv (%d rows)\n", nrow(gcm_band_df)))

# ==============================================================================
# 4b. Persistent Cod Collapse + EU Bycatch Moratorium Under Transient Warming
# ==============================================================================
cat("Running Section 4b: Persistent cod collapse (0.22x) + EU bycatch moratorium under primary transient warming...\n")
solve_cod_moratorium_climate <- function(T_vec, S_vec, S0_anom, cod_mult = 0.22) {
  F_cap_bycatch <- c(rep(1.0, 6), 0.015 * RS_SHARES_COD)
  cod_cap_tot <- 0.015 * sum(RS_SHARES_COD)

  eq_mor <- solve_verified_climate(
    Td = 0, Sd = 0, t_max = t_max_ssp,
    T_anom_vec = T_vec, S_anom_vec = S_vec,
    x0_override = x0_2024, u0_mode = "endogenous",
    pscal_mode = "lag2", S0_anom = S0_anom,
    cod_prod_mult = cod_mult,
    F_upper_vec = F_cap_bycatch
  )

  eval_prof_clim <- function(v, target) {
    Prof(
      v, target,
      Tdif = 0, Sdif = 0, t_max = t_max_ssp,
      T_anom_vec = T_vec, S_anom_vec = S_vec,
      x0_override = x0_2024, u0_mode = "endogenous",
      pscal_mode = "lag2", S0_anom = S0_anom,
      cod_prod_mult = cod_mult
    )
  }

  solve_mor_coal <- function(pair_idx, out_idx, pair_target, out_target, is_gc = FALSE) {
    if (is_gc) {
      eval_gc <- function(v) {
        pen <- 1e11 * pmax(0, sum(v[7:9]) - cod_cap_tot)^2
        eval_prof_clim(v, "All") - pen
      }
      best <- NULL
      starts <- list(
        eq_mor$solutions$GC$x,
        c(0.3, 0, 0, 0.3, 0, 0, cod_cap_tot, 0, 0),
        rep(0.1, 9) * c(rep(1, 6), rep(0.05, 3))
      )
      for (s0 in starts) {
        o <- optim(
          pmin(c(rep(1, 6), rep(cod_cap_tot, 3)), s0),
          function(v) eval_gc(v) / 1e9,
          method = "L-BFGS-B", lower = rep(0, 9),
          upper = c(rep(1, 6), rep(cod_cap_tot, 3)),
          control = list(fnscale = -1, maxit = 1000)
        )
        if (is.null(best) || o$value > best$value) best <- o
      }
      x_gc <- best$par; x_gc[x_gc < 1e-10] <- 0
      return(list(x = x_gc, dev = max(0, (best$value * 1e9 - eval_gc(x_gc)) / 1e6)))
    }
    cod_pair_pos <- pair_idx[pair_idx >= 7]
    cod_pair_cap <- sum(F_cap_bycatch[cod_pair_pos])
    pair_eval <- function(v, X) {
      Xu <- X; Xu[pair_idx] <- v
      pen <- 1e11 * pmax(0, sum(Xu[cod_pair_pos]) - cod_pair_cap)^2
      eval_prof_clim(Xu, pair_target) - pen
    }
    x <- eq_mor$solutions$NC$x
    ub_p <- c(rep(1, 4), rep(cod_pair_cap, 2))
    for (iter in 1:160) {
      o_p <- optim(
        pmin(ub_p, x[pair_idx]),
        function(v) pair_eval(v, x) / 1e9,
        method = "L-BFGS-B", lower = rep(0, 6), upper = ub_p,
        control = list(fnscale = -1, maxit = 700)
      )
      o_o <- optim(
        pmin(F_cap_bycatch[out_idx], x[out_idx]),
        function(v) {
          Xu <- x; Xu[out_idx] <- v
          eval_prof_clim(Xu, out_target) / 1e9
        },
        method = "L-BFGS-B", lower = rep(0, 3), upper = F_cap_bycatch[out_idx],
        control = list(fnscale = -1, maxit = 500)
      )
      xn <- x; xn[pair_idx] <- o_p$par; xn[out_idx] <- o_o$par
      st <- xn - x; x <- x + 0.5 * st
      if (max(abs(st)) < 5e-6) break
    }
    dev_p <- (o_p$value * 1e9 - pair_eval(x[pair_idx], x)) / 1e6
    dev_o <- (o_o$value * 1e9 - eval_prof_clim(x, out_target)) / 1e6
    list(x = x, dev = max(0, dev_p, dev_o))
  }

  gc_m <- solve_mor_coal(NULL, NULL, NULL, NULL, is_gc = TRUE)
  c1_m <- solve_mor_coal(c(1, 2, 4, 5, 7, 8), c(3, 6, 9), "DenPol", "Swe")
  c2_m <- solve_mor_coal(c(1, 3, 4, 6, 7, 9), c(2, 5, 8), "DenSwe", "Pol")
  c3_m <- solve_mor_coal(c(2, 3, 5, 6, 8, 9), c(1, 4, 7), "PolSwe", "Den")

  pay_m <- function(x) c(
    DK = eval_prof_clim(x, "Den"),
    PL = eval_prof_clim(x, "Pol"),
    SE = eval_prof_clim(x, "Swe")
  )
  payoffs_m <- list(NC = eq_mor$payoffs$NC, GC = pay_m(gc_m$x), C1 = pay_m(c1_m$x), C2 = pay_m(c2_m$x), C3 = pay_m(c3_m$x))
  st <- summarize_pfg_stability(payoffs_m)
  ssb_gc <- simulate_biomass(
    gc_m$x, Td = 0, Sd = 0, t_max = t_max_ssp,
    T_anom_vec = T_vec, S_anom_vec = S_vec,
    x0_override = x0_2024, u0_mode = "endogenous",
    pscal_mode = "lag2", S0_anom = S0_anom,
    cod_prod_mult = cod_mult
  )
  max_dev <- max(eq_mor$max_dev_meur, gc_m$dev, c1_m$dev, c2_m$dev, c3_m$dev)
  stopifnot(max_dev < 0.05)

  list(st = st, mean_cod_ssb_kt = mean(ssb_gc[3, -1]) / 1e6, max_dev = max_dev)
}

cod_clim_res <- parallel::mclapply(ssp_list, function(sc) {
  set.seed(8200L + match(sc, ssp_list))
  b <- ens_solutions[[sc]]
  ens_row <- ssp_df[ssp_df$GCM == "ENSEMBLE_MEAN" & ssp_df$Scenario == sc, ]
  gm <- solve_cod_moratorium_climate(b$T_vec, b$S_vec, b$S0_anom, cod_mult = 0.22)
  data.frame(
    Scenario = sc,
    dT_2081_2100_C = ens_row$dT_2081_2100_C[1],
    dS_2081_2100_psu = ens_row$dS_2081_2100_psu[1],
    NC_Total_MEUR = gm$st$NC_Total / 1e6,
    GC_Total_MEUR = gm$st$GC_Total / 1e6,
    Surplus_MEUR = gm$st$Surplus / 1e6,
    PL_IR_MEUR = gm$st$GC_minus_NC[["PL"]] / 1e6,
    SE_IR_MEUR = gm$st$GC_minus_NC[["SE"]] / 1e6,
    PFG_Slack_MEUR = gm$st$PFG_Slack / 1e6,
    PFG_DK_Tr_MEUR = gm$st$PFG_Tr[["DK"]] / 1e6,
    Exact_Nuc_DK_Tr_MEUR = gm$st$Exact_Nuc_Tr[["DK"]] / 1e6,
    Delta_Core_NonEmpty = gm$st$Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = gm$st$PFG_Is_DeltaNucleolus,
    Rel_PFG_Margin_Pct = gm$st$Rel_PFG_Margin_Pct,
    Mean_Cod_SSB_kt = gm$mean_cod_ssb_kt,
    Max_Dev_MEUR = gm$max_dev,
    stringsAsFactors = FALSE
  )
}, mc.cores = min(3L, n_cores))

errs4b <- which(vapply(cod_clim_res, inherits, logical(1), "try-error"))
if (length(errs4b) > 0) {
  for (i in errs4b) cat("Section 4b worker error idx=", i, ":", as.character(cod_clim_res[[i]]), "\n")
  stop("Section 4b failed on workers: ", paste(errs4b, collapse = ", "))
}
cod_clim_df <- bind_rows(cod_clim_res)
stopifnot(nrow(cod_clim_df) == 3L, all(cod_clim_df$Max_Dev_MEUR < 0.05))
write.csv(cod_clim_df, "Results/ISIMIP3b_CodCollapse_Stability.csv", row.names = FALSE)
cat(sprintf("Saved Results/ISIMIP3b_CodCollapse_Stability.csv (%d rows, max_dev=%.5f MEUR)\n",
            nrow(cod_clim_df), max(cod_clim_df$Max_Dev_MEUR)))

# ==============================================================================
# 5. Regional Baltic Coupled-Ocean Hydrographic Envelope (Meier et al., 2022)
# ==============================================================================
env_path <- "Results/Regional_Baltic_Climate_Envelope.csv"
if (Sys.getenv("BALMAR_RERUN_ENVELOPE") == "1" || !file.exists(env_path)) {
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
  write.csv(bind_rows(reg_rows), env_path, row.names = FALSE)
} else {
  cat("Preserving existing Results/Regional_Baltic_Climate_Envelope.csv (set BALMAR_RERUN_ENVELOPE=1 to recompute).\n")
}

cat("Completed Pillar 3: Redesigned ISIMIP3b Transient CMIP6 (x0_2024, -0.4 psu ramp, all-GCM Nash checks, cod-collapse test).\n")

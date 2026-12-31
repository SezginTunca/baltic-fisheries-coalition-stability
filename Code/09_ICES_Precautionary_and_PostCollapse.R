#!/usr/bin/env Rscript
# 09_ICES_Precautionary_and_PostCollapse.R
# Biological conservation limits, post-collapse initialization, and cod moratorium analysis:
#   1. Unilateral coalition limit spawning-biomass floor (SSB >= Blim from year 10) vs unconstrained outsiders.
#   2. Symmetric statutory limit-compliant mortality caps (EU Baltic Multiannual Plan statutory TAC
#      caps F_bar_{i,n}^MAP = s_{i,n} * F_i^lim where outsiders are capped at F_bar_{i,m}^MAP and
#      cooperating partners pool their combined statutory cap).
#   3. Unilateral coalition precautionary buffer (Bpa for Sprat & Cod + Blim for Herring, noting
#      single-species herring Bpa = 1.394 Mt exceeds stationary BALMAR multispecies carrying capacity)
#      plus stochastic annual limit-avoidance diagnostics across 200 MAR(1) draws.
#   4. Composite 2023-2024 post-collapse stock initialization (2024 sprat & Central Baltic herring +
#      terminal 2023 Eastern Baltic cod SSB = 93,606.1 t, x0_cod = 0.4494).
#   5. Persistent cod collapse (cod_prod_mult = 0.22) and EU statutory bycatch moratorium (F_c <= 0.015).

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
n_cores <- min(6L, max(1L, parallel::detectCores() - 1L))

ref <- read.csv("Data/ices_reference_points.csv", stringsAsFactors = FALSE)
rs_df <- read.csv("Data/eurostat_baltic_catch_shares_2015_2024.csv", stringsAsFactors = FALSE)
get_rs_vec <- function(sp_code) {
  s <- rs_df[rs_df$Species == sp_code, ]
  v <- setNames(s$RS_Share, s$Country)
  v[c("DK", "PL", "SE")]
}
RS_SHARES <- c(get_rs_vec("SPR"), get_rs_vec("HER"), get_rs_vec("COD"))

blim_kg <- setNames(ref$Blim_Tonnes * 1000, ref$Species)[c("Sprat", "Herring", "Cod")]
bpa_kg <- setNames(ref$Bpa_Tonnes * 1000, ref$Species)[c("Sprat", "Herring", "Cod")]
bpa_sc_kg <- c(Sprat = bpa_kg[["Sprat"]], Herring = blim_kg[["Herring"]], Cod = bpa_kg[["Cod"]])
x0_2024 <- setNames(ref$x0_Init_BALMAR, ref$Species)[c("Sprat", "Herring", "Cod")]

stab_v2 <- read.csv("Results/Stability_Diagnostics.csv", stringsAsFactors = FALSE)
payoffs_v2 <- read.csv("Results/Coalition_Payoffs.csv", stringsAsFactors = FALSE)

out_rows <- list()

# 1. Baseline Unconstrained
for (i in seq_len(nrow(stab_v2))) {
  r <- stab_v2[i, ]
  out_rows[[length(out_rows) + 1]] <- data.frame(
    Experiment = "Baseline (1975-2010 init, unconstrained)",
    Scenario = r$Scenario,
    NC_Total_MEUR = (r$NC_Den + r$NC_Pol + r$NC_Swe) / 1e6,
    GC_Total_MEUR = (r$GC_Den + r$GC_Pol + r$GC_Swe) / 1e6,
    Prec_Cost_MEUR = 0.0,
    Surplus_MEUR = r$Coop_Surplus / 1e6,
    PL_IR_MEUR = (r$GC_Pol - r$NC_Pol) / 1e6,
    SE_IR_MEUR = (r$GC_Swe - r$NC_Swe) / 1e6,
    PFG_Slack_MEUR = r$PFG_Core_Slack / 1e6,
    PFG_DK_Tr_MEUR = r$PFG_Transfer_Den / 1e6,
    Exact_Nuc_DK_Tr_MEUR = r$PFG_Transfer_Den / 1e6,
    PairSlack_DKPL_MEUR = r$PFG_PairSlack_DKPL / 1e6,
    PairSlack_DKSE_MEUR = r$PFG_PairSlack_DKSE / 1e6,
    PairSlack_PLSE_MEUR = r$PFG_PairSlack_PLSE / 1e6,
    Third_Slack_MEUR = r$PFG_Core_Slack / 3e6,
    Delta_Core_NonEmpty = r$Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = r$PFG_Is_DeltaNucleolus,
    Blim_Status = "Unconstrained",
    Min_Blim_Annual_Avoidance_Pct = NA_real_,
    Max_Dev_MEUR = 0.0,
    stringsAsFactors = FALSE
  )
}

solve_constrained_gc <- function(Td, Sd, floor_kg, start_yr = 10) {
  starts_prec <- list(
    c(0.2, 0, 0, 0, 0, 0, 0.8, 0, 0),
    c(0.0, 0, 0, 0, 0, 0, 0.4, 0, 0),
    c(0.5, 0, 0, 0, 0, 0, 0.7, 0, 0),
    c(0.2, 0, 0, 0, 0, 0, 0.4, 0.1, 0.1),
    c(0.3, 0, 0, 0, 0, 0, 0.5, 0.1, 0.1),
    c(0.15, 0, 0, 0, 0, 0, 0.55, 0.05, 0.05)
  )
  for (k in 1:4) starts_prec[[length(starts_prec) + 1]] <- runif(9, 0.02, 0.65)
  best_gc <- NULL
  for (s0 in starts_prec) {
    o1 <- optim(
      s0,
      function(v) Prof(v, "All", Tdif = Td, Sdif = Sd, Blim_kg = floor_kg, Blim_start_yr = start_yr, penalty_weight = 1e10) / 1e9,
      method = "L-BFGS-B", lower = rep(0, 9), upper = rep(1, 9),
      control = list(fnscale = -1, maxit = 500)
    )
    o2 <- optim(
      pmin(1, pmax(0, o1$par)),
      function(v) {
        if (any(v < 0) || any(v > 1)) return(-1e6)
        Prof(v, "All", Tdif = Td, Sdif = Sd, Blim_kg = floor_kg, Blim_start_yr = start_yr, penalty_weight = 1e12) / 1e9
      },
      method = "Nelder-Mead",
      control = list(fnscale = -1, maxit = 5000, reltol = 1e-10)
    )
    par_c <- pmin(1, pmax(0, o2$par))
    val_c <- Prof(par_c, "All", Tdif = Td, Sdif = Sd, Blim_kg = floor_kg, Blim_start_yr = start_yr, penalty_weight = 1e12)
    if (is.null(best_gc) || val_c > best_gc$val) best_gc <- list(par = par_c, val = val_c)
  }
  best_gc$par
}

calc_annual_blim_avoidance <- function(x_gc, Td, Sd, floor_kg, start_yr = 10) {
  set.seed(2026)
  viol_mat <- matrix(0, nrow = 3, ncol = 81 - start_yr)
  for (m in 1:200) {
    eps <- matrix(rnorm(3 * 81), nrow = 3, ncol = 81)
    ssb <- simulate_biomass(x_gc, Td = Td, Sd = Sd, t_max = 80, eps_mat = eps)
    for (k in 1:3) viol_mat[k, ] <- viol_mat[k, ] + (ssb[k, (start_yr + 1):81] < floor_kg[k])
  }
  100 * (1 - max(rowMeans(viol_mat / 200)))
}

# 2. Coalition-Only Blim Floor (t >= 10)
cat("Running Coalition-only Blim floor (t >= 10)...\n")
coal_only_res <- parallel::mclapply(names(SCENARIO_PARAMS), function(sc) {
  set.seed(2026L + match(sc, names(SCENARIO_PARAMS)))
  sp <- SCENARIO_PARAMS[[sc]]
  par_gc <- solve_constrained_gc(sp$Tdif, sp$Sdif, blim_kg, 10)
  ssb_pgc <- simulate_biomass(par_gc, Td = sp$Tdif, Sd = sp$Sdif, t_max = 80)
  for (k in 1:3) stopifnot(min(ssb_pgc[k, 11:81]) >= blim_kg[k] * 0.998)
  avoid_pct <- calc_annual_blim_avoidance(par_gc, sp$Tdif, sp$Sdif, blim_kg, 10)

  gc_prec_pay <- c(
    DK = Prof(par_gc, "Den", Tdif = sp$Tdif, Sdif = sp$Sdif),
    PL = Prof(par_gc, "Pol", Tdif = sp$Tdif, Sdif = sp$Sdif),
    SE = Prof(par_gc, "Swe", Tdif = sp$Tdif, Sdif = sp$Sdif)
  )
  get_v2_pay <- function(struct) {
    rw <- payoffs_v2[payoffs_v2$Scenario == sc & payoffs_v2$Structure == struct, ]
    c(DK = rw$Denmark_NPV, PL = rw$Poland_NPV, SE = rw$Sweden_NPV)
  }
  st_prec <- summarize_pfg_stability(list(NC = get_v2_pay("NC"), GC = gc_prec_pay, C1 = get_v2_pay("C1"), C2 = get_v2_pay("C2"), C3 = get_v2_pay("C3")))
  gc_v2_total <- sum(get_v2_pay("GC"))

  row <- data.frame(
    Experiment = "Coalition-only limit floor (Blim, t>=10)",
    Scenario = sc,
    NC_Total_MEUR = st_prec$NC_Total / 1e6,
    GC_Total_MEUR = st_prec$GC_Total / 1e6,
    Prec_Cost_MEUR = (st_prec$GC_Total - gc_v2_total) / 1e6,
    Surplus_MEUR = st_prec$Surplus / 1e6,
    PL_IR_MEUR = st_prec$GC_minus_NC[["PL"]] / 1e6,
    SE_IR_MEUR = st_prec$GC_minus_NC[["SE"]] / 1e6,
    PFG_Slack_MEUR = st_prec$PFG_Slack / 1e6,
    PFG_DK_Tr_MEUR = st_prec$PFG_Tr[["DK"]] / 1e6,
    Exact_Nuc_DK_Tr_MEUR = st_prec$Exact_Nuc_Tr[["DK"]] / 1e6,
    PairSlack_DKPL_MEUR = st_prec$PFG_PairSlacks[["DKPL"]] / 1e6,
    PairSlack_DKSE_MEUR = st_prec$PFG_PairSlacks[["DKSE"]] / 1e6,
    PairSlack_PLSE_MEUR = st_prec$PFG_PairSlacks[["PLSE"]] / 1e6,
    Third_Slack_MEUR = st_prec$PFG_Slack / 3e6,
    Delta_Core_NonEmpty = st_prec$Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = st_prec$PFG_Is_DeltaNucleolus,
    Blim_Status = "Coalition only >= Blim",
    Min_Blim_Annual_Avoidance_Pct = avoid_pct,
    Max_Dev_MEUR = 0.0,
    stringsAsFactors = FALSE
  )
  list(sc = sc, row = row, par_gc = par_gc, gc_pay = gc_prec_pay, avoid_pct = avoid_pct)
}, mc.cores = min(3L, n_cores))
stopifnot(length(coal_only_res) == 3, !any(vapply(coal_only_res, inherits, logical(1), "try-error")))
out_rows <- c(out_rows, lapply(coal_only_res, `[[`, "row"))

# 3. Symmetric Statutory Limit Mortality Caps (EU Baltic MAP Regulation (EU) 2016/1139, Section 2.4 & 4.2).
# Endogenous total limit mortalities F_lim are extracted from the Blim-compliant grand coalition (t >= 10,
# R columns 11:81) and apportioned by historical catch shares bar_F_{i,n}^MAP = s_bar_{i,n} * F_i^lim.
# Independent outsiders face their national cap bar_F, whereas cooperating pairs pool sum(bar_F[pair]).
cat("Running Symmetric statutory limit mortality caps across all 5 coalition structures...\n")
solve_sym_map_game <- function(Td, Sd, par_gc_lim, sc_label = "") {
  F_lim <- c(sum(par_gc_lim[1:3]), sum(par_gc_lim[4:6]), sum(par_gc_lim[7:9]))
  cat(sprintf("Sym-MAP endogenous F_lim [%s] = (Spr=%.4f, Her=%.4f, Cod=%.4f)\n",
              sc_label, F_lim[1], F_lim[2], F_lim[3]))
  bar_F <- pmax(1e-6, c(F_lim[1] * RS_SHARES[1:3], F_lim[2] * RS_SHARES[4:6], F_lim[3] * RS_SHARES[7:9]))

  # NC: singleton box caps [0, bar_F]
  nc_eq <- solve_regime_equilibria(Td = Td, Sd = Sd, F_upper_vec = bar_F, verify_nash = TRUE)
  stopifnot(nc_eq$all_converged)

  # Partial 2-player coalitions: outsider capped at bar_F[out], pair pools cap sum <= sum(bar_F[pair])
  solve_pair_game <- function(pair_idx, out_idx, pair_target, out_target) {
    pair_caps <- pmax(1e-6, c(
      sum(bar_F[pair_idx[1:2]]),
      sum(bar_F[pair_idx[3:4]]),
      sum(bar_F[pair_idx[5:6]])
    ))
    pair_eval <- function(v, X) {
      Xu <- X; Xu[pair_idx] <- v
      pen <- 1e11 * (
        pmax(0, Xu[pair_idx[1]] + Xu[pair_idx[2]] - pair_caps[1])^2 +
        pmax(0, Xu[pair_idx[3]] + Xu[pair_idx[4]] - pair_caps[2])^2 +
        pmax(0, Xu[pair_idx[5]] + Xu[pair_idx[6]] - pair_caps[3])^2
      )
      Prof(Xu, pair_target, Tdif = Td, Sdif = Sd) - pen
    }
    clamp_pair <- function(v) pmin(1.0, pmax(0, v))
    x <- bar_F
    for (iter in 1:150) {
      # Pair best response
      starts_p <- list(clamp_pair(x[pair_idx]), clamp_pair(bar_F[pair_idx]), clamp_pair(par_gc_lim[pair_idx]))
      best_p <- NULL
      for (s0 in starts_p) {
        o <- optim(s0, fn = function(v) pair_eval(v, x) / 1e9, method = "L-BFGS-B",
                   lower = rep(0, 6), upper = c(rep(pair_caps[1], 2), rep(pair_caps[2], 2), rep(pair_caps[3], 2)),
                   control = list(fnscale = -1, maxit = 800))
        if (is.null(best_p) || o$value > best_p$value) best_p <- o
      }
      # Outsider best response within bar_F[out_idx]
      o_out <- optim(pmin(bar_F[out_idx], x[out_idx]),
                     fn = function(v) { Xu <- x; Xu[out_idx] <- v; Prof(Xu, out_target, Tdif = Td, Sdif = Sd) / 1e9 },
                     method = "L-BFGS-B", lower = rep(0, 3), upper = bar_F[out_idx],
                     control = list(fnscale = -1, maxit = 600))
      x_new <- x
      x_new[pair_idx] <- best_p$par
      x_new[out_idx] <- o_out$par
      st <- x_new - x
      x <- x + 0.5 * st
      if (max(abs(st)) < 5e-6) break
    }
    # Verify pair & outsider deviation
    dev_p <- (best_p$value * 1e9 - pair_eval(x[pair_idx], x)) / 1e6
    dev_o <- (o_out$value * 1e9 - Prof(x, out_target, Tdif = Td, Sdif = Sd)) / 1e6
    list(x = x, max_dev = max(0, dev_p, dev_o))
  }

  c1 <- solve_pair_game(c(1, 2, 4, 5, 7, 8), c(3, 6, 9), "DenPol", "Swe")
  c2 <- solve_pair_game(c(1, 3, 4, 6, 7, 9), c(2, 5, 8), "DenSwe", "Pol")
  c3 <- solve_pair_game(c(2, 3, 5, 6, 8, 9), c(1, 4, 7), "PolSwe", "Den")

  pay_of <- function(x) {
    c(DK = Prof(x, "Den", Tdif = Td, Sdif = Sd), PL = Prof(x, "Pol", Tdif = Td, Sdif = Sd), SE = Prof(x, "Swe", Tdif = Td, Sdif = Sd))
  }
  list(
    payoffs = list(NC = nc_eq$payoffs$NC, GC = pay_of(par_gc_lim), C1 = pay_of(c1$x), C2 = pay_of(c2$x), C3 = pay_of(c3$x)),
    max_dev_meur = max(nc_eq$max_dev_meur, c1$max_dev, c2$max_dev, c3$max_dev)
  )
}

sym_rows <- parallel::mclapply(coal_only_res, function(item) {
  sc <- item$sc
  set.seed(3026L + match(sc, names(SCENARIO_PARAMS)))
  sp <- SCENARIO_PARAMS[[sc]]
  sym_res <- solve_sym_map_game(sp$Tdif, sp$Sdif, item$par_gc, sc)
  stopifnot(sym_res$max_dev_meur < 0.05)
  # Persist exact Cool (S1) symmetric-cap payoffs for Script 03 Figure 1a Panel 4 (0.0000 M EUR drift)
  if (sc == "S1") saveRDS(sym_res$payoffs, "Results/.canonical_sym_s1_payoffs.rds")
  st_sym <- summarize_pfg_stability(sym_res$payoffs)
  gc_v2_total <- sum(payoffs_v2[payoffs_v2$Scenario == sc & payoffs_v2$Structure == "GC", c("Denmark_NPV", "Poland_NPV", "Sweden_NPV")])

  data.frame(
    Experiment = "Symmetric statutory limit cap (all fleets)",
    Scenario = sc,
    NC_Total_MEUR = st_sym$NC_Total / 1e6,
    GC_Total_MEUR = st_sym$GC_Total / 1e6,
    Prec_Cost_MEUR = (st_sym$GC_Total - gc_v2_total) / 1e6,
    Surplus_MEUR = st_sym$Surplus / 1e6,
    PL_IR_MEUR = st_sym$GC_minus_NC[["PL"]] / 1e6,
    SE_IR_MEUR = st_sym$GC_minus_NC[["SE"]] / 1e6,
    PFG_Slack_MEUR = st_sym$PFG_Slack / 1e6,
    PFG_DK_Tr_MEUR = st_sym$PFG_Tr[["DK"]] / 1e6,
    Exact_Nuc_DK_Tr_MEUR = st_sym$Exact_Nuc_Tr[["DK"]] / 1e6,
    PairSlack_DKPL_MEUR = st_sym$PFG_PairSlacks[["DKPL"]] / 1e6,
    PairSlack_DKSE_MEUR = st_sym$PFG_PairSlacks[["DKSE"]] / 1e6,
    PairSlack_PLSE_MEUR = st_sym$PFG_PairSlacks[["PLSE"]] / 1e6,
    Third_Slack_MEUR = st_sym$PFG_Slack / 3e6,
    Delta_Core_NonEmpty = st_sym$Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = st_sym$PFG_Is_DeltaNucleolus,
    Blim_Status = "Statutory TAC cap",
    Min_Blim_Annual_Avoidance_Pct = item$avoid_pct,
    Max_Dev_MEUR = sym_res$max_dev_meur,
    stringsAsFactors = FALSE
  )
}, mc.cores = min(3L, n_cores))
stopifnot(length(sym_rows) == 3, !any(vapply(sym_rows, inherits, logical(1), "try-error")))
out_rows <- c(out_rows, sym_rows)

# 4. Coalition-Only Precautionary Buffer (Bpa for Sprat & Cod + Blim for Herring, BS & S1)
cat("Running Coalition-only precautionary Bpa buffer check (Sprat & Cod Bpa + Herring Blim) under BS & S1...\n")
bpa_rows <- parallel::mclapply(c("BS", "S1"), function(sc) {
  set.seed(4026L + match(sc, c("BS", "S1")))
  sp <- SCENARIO_PARAMS[[sc]]
  par_bpa <- solve_constrained_gc(sp$Tdif, sp$Sdif, bpa_sc_kg, 10)
  ssb_bpa <- simulate_biomass(par_bpa, Td = sp$Tdif, Sd = sp$Sdif, t_max = 80)
  for (k in 1:3) stopifnot(min(ssb_bpa[k, 11:81]) >= bpa_sc_kg[k] * 0.998)
  avoid_pct <- calc_annual_blim_avoidance(par_bpa, sp$Tdif, sp$Sdif, blim_kg, 10)

  gc_bpa_pay <- c(
    DK = Prof(par_bpa, "Den", Tdif = sp$Tdif, Sdif = sp$Sdif),
    PL = Prof(par_bpa, "Pol", Tdif = sp$Tdif, Sdif = sp$Sdif),
    SE = Prof(par_bpa, "Swe", Tdif = sp$Tdif, Sdif = sp$Sdif)
  )
  get_v2_pay <- function(struct) {
    rw <- payoffs_v2[payoffs_v2$Scenario == sc & payoffs_v2$Structure == struct, ]
    c(DK = rw$Denmark_NPV, PL = rw$Poland_NPV, SE = rw$Sweden_NPV)
  }
  st_bpa <- summarize_pfg_stability(list(NC = get_v2_pay("NC"), GC = gc_bpa_pay, C1 = get_v2_pay("C1"), C2 = get_v2_pay("C2"), C3 = get_v2_pay("C3")))
  gc_v2_total <- sum(get_v2_pay("GC"))

  data.frame(
    Experiment = "Coalition-only precautionary buffer (Bpa sprat/cod)",
    Scenario = sc,
    NC_Total_MEUR = st_bpa$NC_Total / 1e6,
    GC_Total_MEUR = st_bpa$GC_Total / 1e6,
    Prec_Cost_MEUR = (st_bpa$GC_Total - gc_v2_total) / 1e6,
    Surplus_MEUR = st_bpa$Surplus / 1e6,
    PL_IR_MEUR = st_bpa$GC_minus_NC[["PL"]] / 1e6,
    SE_IR_MEUR = st_bpa$GC_minus_NC[["SE"]] / 1e6,
    PFG_Slack_MEUR = st_bpa$PFG_Slack / 1e6,
    PFG_DK_Tr_MEUR = st_bpa$PFG_Tr[["DK"]] / 1e6,
    Exact_Nuc_DK_Tr_MEUR = st_bpa$Exact_Nuc_Tr[["DK"]] / 1e6,
    PairSlack_DKPL_MEUR = st_bpa$PFG_PairSlacks[["DKPL"]] / 1e6,
    PairSlack_DKSE_MEUR = st_bpa$PFG_PairSlacks[["DKSE"]] / 1e6,
    PairSlack_PLSE_MEUR = st_bpa$PFG_PairSlacks[["PLSE"]] / 1e6,
    Third_Slack_MEUR = st_bpa$PFG_Slack / 3e6,
    Delta_Core_NonEmpty = st_bpa$Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = st_bpa$PFG_Is_DeltaNucleolus,
    Blim_Status = "Bpa(S,C)+Blim(H)",
    Min_Blim_Annual_Avoidance_Pct = avoid_pct,
    Max_Dev_MEUR = 0.0,
    stringsAsFactors = FALSE
  )
}, mc.cores = 2L)
stopifnot(length(bpa_rows) == 2, !any(vapply(bpa_rows, inherits, logical(1), "try-error")))
out_rows <- c(out_rows, bpa_rows)

# 5-6. Composite 2023-2024 Post-Collapse & Persistent Cod Collapse Moratorium
cat("Running Composite 2023-2024 Post-Collapse & Persistent Cod Collapse Moratorium...\n")
pc_rows <- parallel::mclapply(names(SCENARIO_PARAMS), function(sc) {
  set.seed(5026L + match(sc, names(SCENARIO_PARAMS)))
  sp <- SCENARIO_PARAMS[[sc]]
  eq_24 <- solve_regime_equilibria(Td = sp$Tdif, Sd = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous", verify_nash = TRUE)
  stopifnot(eq_24$all_converged, eq_24$max_dev_meur < 0.05)
  st_24 <- summarize_pfg_stability(eq_24$payoffs)
  ssb_24 <- simulate_biomass(eq_24$solutions$GC$x, Td = sp$Tdif, Sd = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous")
  ser_24 <- compute_fleet_series(ssb_24, eq_24$solutions$GC$x)
  mean_cod_ssb_24 <- mean(ssb_24[3, -1]) / 1e6
  mean_cod_cat_24 <- mean((ser_24$DK$Lc + ser_24$PL$Lc + ser_24$SE$Lc)[-1]) / 1e6

  r_comp <- data.frame(
    Experiment = "Composite 2023-2024 post-collapse stock",
    Scenario = sc,
    NC_Total_MEUR = st_24$NC_Total / 1e6,
    GC_Total_MEUR = st_24$GC_Total / 1e6,
    Prec_Cost_MEUR = 0.0,
    Surplus_MEUR = st_24$Surplus / 1e6,
    PL_IR_MEUR = st_24$GC_minus_NC[["PL"]] / 1e6,
    SE_IR_MEUR = st_24$GC_minus_NC[["SE"]] / 1e6,
    PFG_Slack_MEUR = st_24$PFG_Slack / 1e6,
    PFG_DK_Tr_MEUR = st_24$PFG_Tr[["DK"]] / 1e6,
    Exact_Nuc_DK_Tr_MEUR = st_24$Exact_Nuc_Tr[["DK"]] / 1e6,
    PairSlack_DKPL_MEUR = st_24$PFG_PairSlacks[["DKPL"]] / 1e6,
    PairSlack_DKSE_MEUR = st_24$PFG_PairSlacks[["DKSE"]] / 1e6,
    PairSlack_PLSE_MEUR = st_24$PFG_PairSlacks[["PLSE"]] / 1e6,
    Third_Slack_MEUR = st_24$PFG_Slack / 3e6,
    Delta_Core_NonEmpty = st_24$Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = st_24$PFG_Is_DeltaNucleolus,
    Blim_Status = "x0_cod=0.449 (endog u0)",
    Min_Blim_Annual_Avoidance_Pct = NA_real_,
    Mean_Cod_SSB_kt = mean_cod_ssb_24,
    Mean_Cod_Catch_kt = mean_cod_cat_24,
    Max_Dev_MEUR = eq_24$max_dev_meur,
    stringsAsFactors = FALSE
  )

  # 6. Persistent cod collapse & EU statutory bycatch moratorium (Council Regs 2023/2638, 2024/2903, 2025/2454):
  # Scaling (a_{ch}, b_{c,S}) by cod_prod_mult = 0.22 traps Eastern Baltic cod below Blim = 133 kt;
  # pooled statutory block caps enforce sum_{n in S} F_{c,n} <= 0.015 * sum_{n in S} s_bar_{c,n} (F_c^tot <= 0.015).
  F_cap_bycatch <- c(rep(1.0, 6), 0.015 * RS_SHARES[7:9])
  eq_mor <- solve_regime_equilibria(
    Td = sp$Tdif, Sd = sp$Sdif, x0_override = x0_2024,
    u0_mode = "endogenous", cod_prod_mult = 0.22,
    F_upper_vec = F_cap_bycatch, verify_nash = TRUE
  )
  stopifnot(eq_mor$all_converged, eq_mor$max_dev_meur < 0.05)
  # Also solve pooled-cap GC and partial coalitions allowing pooled national cod bycatch sum <= sum(bar_F_cod)
  solve_mor_coal <- function(pair_idx, out_idx, pair_target, out_target, is_gc = FALSE) {
    cod_cap_tot <- 0.015 * sum(RS_SHARES[7:9])
    if (is_gc) {
      eval_gc <- function(v) {
        pen <- 1e11 * pmax(0, sum(v[7:9]) - cod_cap_tot)^2
        Prof(v, "All", Tdif = sp$Tdif, Sdif = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = 0.22) - pen
      }
      best <- NULL
      for (s0 in list(eq_mor$solutions$GC$x, c(0.3, 0, 0, 0.3, 0, 0, cod_cap_tot, 0, 0), rep(0.1, 9) * c(rep(1, 6), rep(0.05, 3)))) {
        o <- optim(pmin(c(rep(1, 6), rep(cod_cap_tot, 3)), s0), function(v) eval_gc(v) / 1e9,
                   method = "L-BFGS-B", lower = rep(0, 9), upper = c(rep(1, 6), rep(cod_cap_tot, 3)), control = list(fnscale = -1, maxit = 1000))
        if (is.null(best) || o$value > best$value) best <- o
      }
      x_gc <- best$par
      x_gc[x_gc < 1e-10] <- 0
      return(list(x = x_gc, dev = (best$value * 1e9 - eval_gc(x_gc)) / 1e6))
    }
    cod_pair_pos <- pair_idx[pair_idx >= 7]
    cod_pair_cap <- sum(F_cap_bycatch[cod_pair_pos])
    pair_eval <- function(v, X) {
      Xu <- X; Xu[pair_idx] <- v
      pen <- 1e11 * pmax(0, sum(Xu[cod_pair_pos]) - cod_pair_cap)^2
      Prof(Xu, pair_target, Tdif = sp$Tdif, Sdif = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = 0.22) - pen
    }
    x <- eq_mor$solutions$NC$x
    ub_p <- c(rep(1, 4), rep(cod_pair_cap, 2))
    for (iter in 1:120) {
      o_p <- optim(pmin(ub_p, x[pair_idx]), function(v) pair_eval(v, x) / 1e9, method = "L-BFGS-B", lower = rep(0, 6), upper = ub_p, control = list(fnscale = -1, maxit = 700))
      o_o <- optim(pmin(F_cap_bycatch[out_idx], x[out_idx]), function(v) { Xu <- x; Xu[out_idx] <- v; Prof(Xu, out_target, Tdif = sp$Tdif, Sdif = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = 0.22) / 1e9 },
                   method = "L-BFGS-B", lower = rep(0, 3), upper = F_cap_bycatch[out_idx], control = list(fnscale = -1, maxit = 500))
      xn <- x; xn[pair_idx] <- o_p$par; xn[out_idx] <- o_o$par
      st <- xn - x; x <- x + 0.5 * st
      if (max(abs(st)) < 5e-6) break
    }
    dev_p <- (o_p$value * 1e9 - pair_eval(x[pair_idx], x)) / 1e6
    dev_o <- (o_o$value * 1e9 - Prof(x, out_target, Tdif = sp$Tdif, Sdif = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = 0.22)) / 1e6
    list(x = x, dev = max(0, dev_p, dev_o))
  }
  gc_m <- solve_mor_coal(NULL, NULL, NULL, NULL, is_gc = TRUE)
  c1_m <- solve_mor_coal(c(1,2,4,5,7,8), c(3,6,9), "DenPol", "Swe")
  c2_m <- solve_mor_coal(c(1,3,4,6,7,9), c(2,5,8), "DenSwe", "Pol")
  c3_m <- solve_mor_coal(c(2,3,5,6,8,9), c(1,4,7), "PolSwe", "Den")
  pay_m <- function(x) c(
    DK = Prof(x, "Den", Tdif = sp$Tdif, Sdif = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = 0.22),
    PL = Prof(x, "Pol", Tdif = sp$Tdif, Sdif = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = 0.22),
    SE = Prof(x, "Swe", Tdif = sp$Tdif, Sdif = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = 0.22)
  )
  st_m <- summarize_pfg_stability(list(NC = eq_mor$payoffs$NC, GC = pay_m(gc_m$x), C1 = pay_m(c1_m$x), C2 = pay_m(c2_m$x), C3 = pay_m(c3_m$x)))
  ssb_m <- simulate_biomass(gc_m$x, Td = sp$Tdif, Sd = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = 0.22)
  ser_m <- compute_fleet_series(ssb_m, gc_m$x)
  r_mor <- data.frame(
    Experiment = "Persistent cod collapse and bycatch moratorium",
    Scenario = sc,
    NC_Total_MEUR = st_m$NC_Total / 1e6,
    GC_Total_MEUR = st_m$GC_Total / 1e6,
    Prec_Cost_MEUR = 0.0,
    Surplus_MEUR = st_m$Surplus / 1e6,
    PL_IR_MEUR = st_m$GC_minus_NC[["PL"]] / 1e6,
    SE_IR_MEUR = st_m$GC_minus_NC[["SE"]] / 1e6,
    PFG_Slack_MEUR = st_m$PFG_Slack / 1e6,
    PFG_DK_Tr_MEUR = st_m$PFG_Tr[["DK"]] / 1e6,
    Exact_Nuc_DK_Tr_MEUR = st_m$Exact_Nuc_Tr[["DK"]] / 1e6,
    PairSlack_DKPL_MEUR = st_m$PFG_PairSlacks[["DKPL"]] / 1e6,
    PairSlack_DKSE_MEUR = st_m$PFG_PairSlacks[["DKSE"]] / 1e6,
    PairSlack_PLSE_MEUR = st_m$PFG_PairSlacks[["PLSE"]] / 1e6,
    Third_Slack_MEUR = st_m$PFG_Slack / 3e6,
    Delta_Core_NonEmpty = st_m$Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = st_m$PFG_Is_DeltaNucleolus,
    Blim_Status = "cod_prod=0.22, Fc<=0.015",
    Min_Blim_Annual_Avoidance_Pct = NA_real_,
    Mean_Cod_SSB_kt = mean(ssb_m[3, -1]) / 1e6,
    Mean_Cod_Catch_kt = mean((ser_m$DK$Lc + ser_m$PL$Lc + ser_m$SE$Lc)[-1]) / 1e6,
    Max_Dev_MEUR = max(eq_mor$max_dev_meur, gc_m$dev, c1_m$dev, c2_m$dev, c3_m$dev),
    stringsAsFactors = FALSE
  )
  list(comp = r_comp, mor = r_mor)
}, mc.cores = min(3L, n_cores))
stopifnot(length(pc_rows) == 3, !any(vapply(pc_rows, inherits, logical(1), "try-error")))
out_rows <- c(out_rows, lapply(pc_rows, `[[`, "comp"), lapply(pc_rows, `[[`, "mor"))

ices_df <- bind_rows(out_rows)
write.csv(ices_df, "Results/ICES_Precautionary_and_PostCollapse.csv", row.names = FALSE)
cat("Completed Pillar 2: Limit Floors, Symmetric Statutory Caps, Bpa Buffer & Composite Post-Collapse.\n")

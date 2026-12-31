#!/usr/bin/env Rscript
# 17_Empirical_Validation_and_Joint_Policy.R
# Deep empirical validation and joint-policy robustness suite addressing:
#   Panel A: Joint EU Policy — Bounded CFP Art. 16(8) additive quota corridors (eta in {0, 0.25, 0.50, 0.75, 1})
#            UNDER Persistent Eastern Baltic Cod Collapse & EU Bycatch Moratorium (F_c <= 0.015), across BS/S1/S2
#            for both Historical (2012 EUR) and Baltic-calibrated dockside (2020-2024, 1.20x cost) prices.
#   Panel B: Empirical ICES Cod-Collapse Productivity Sensitivity (cod_prod_mult in {0.15, 0.22, 0.29, 0.36, 0.50})
#            anchored to observed ICES 2019-2023 (0.287) and 2015-2023 (0.362) cod SSB ratios.
#   Panel C: Empirical Eurostat TPW-weighted utilization prices, Pure Industrial (100% IND) pelagic prices,
#            and Asymmetric National Fleet Operating Costs (PL 0.75x, SE 0.95x, DK 1.00x; effort-share & strict_quad).
#   Panel D: Empirical OECD S03 Fuel-Only Subsidies & Attribution-Weight Sensitivity (SD 22-32, 27.3.d, uniform).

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

# Robust multistart equilibrium wrapper with automatic damping fallback for stiff asymmetric regimes
solve_robust <- function(..., fp_tol = 5e-6) {
  eq <- solve_regime_equilibria(..., fp_tol = fp_tol, fp_damping = 0.4, fp_max_iter = 250, verify_nash = TRUE)
  if (!eq$all_converged && eq$max_dev_meur >= 0.01) {
    eq2 <- solve_regime_equilibria(..., fp_tol = 2e-5, fp_damping = 0.25, fp_max_iter = 350, verify_nash = TRUE, warm_sols = eq$solutions)
    if (eq2$max_dev_meur < eq$max_dev_meur || (eq2$all_converged && !eq$all_converged)) eq <- eq2
  }
  if (eq$max_dev_meur >= 0.05) {
    stop(sprintf("Solver failed Nash optimality: all_converged=%s, max_dev=%.5f", eq$all_converged, eq$max_dev_meur))
  }
  eq
}

n_cores <- min(6L, max(1L, parallel::detectCores() - 1L))
dir.create("Results", recursive = TRUE, showWarnings = FALSE)

# Load shared reference archives
ref_ices <- read.csv("Data/ices_reference_points.csv", stringsAsFactors = FALSE)
x0_2024 <- setNames(ref_ices$x0_Init_BALMAR, ref_ices$Species)[c("Sprat", "Herring", "Cod")]
stopifnot(length(x0_2024) == 3, all(x0_2024 > 0))

rs_df <- read.csv("Data/eurostat_baltic_catch_shares_2015_2024.csv", stringsAsFactors = FALSE)
get_rs_vec <- function(sp_code) {
  s <- rs_df[rs_df$Species == sp_code, ]
  setNames(s$RS_Share, s$Country)[c("DK", "PL", "SE")]
}
RS_SHARES <- list(sprat = get_rs_vec("SPR"), herring = get_rs_vec("HER"), cod = get_rs_vec("COD"))
ALPHA_VEC <- c(RS_SHARES$sprat, RS_SHARES$herring, RS_SHARES$cod)

pr_real <- read.csv("Data/eurostat_baltic_prices_matched_real2012.csv", stringsAsFactors = FALSE)
get_pr_list <- function(reg_nm) {
  sub_r <- pr_real[pr_real$Price_Regime == reg_nm, ]
  list(
    sprat = setNames(sub_r$Real2012_EUR_kg[sub_r$Species == "SPR"], sub_r$Country[sub_r$Species == "SPR"])[c("DK","PL","SE")],
    herring = setNames(sub_r$Real2012_EUR_kg[sub_r$Species == "HER"], sub_r$Country[sub_r$Species == "HER"])[c("DK","PL","SE")],
    cod = setNames(sub_r$Real2012_EUR_kg[sub_r$Species == "COD"], sub_r$Country[sub_r$Species == "COD"])[c("DK","PL","SE")]
  )
}
p_dock <- get_pr_list("Baltic-calibrated dockside (2020-2024, 2012 EUR)")
cm_dock <- c(DK = 1.20, PL = 1.20, SE = 1.20)

# Build Eurostat TPW-weighted and Pure-IND (100% IND) pelagic price regimes in constant 2012 EUR
ann_pr <- read.csv("Data/eurostat_baltic_prices_annual_deflated.csv", stringsAsFactors = FALSE)
tpw_df <- read.csv("Data/eurostat_landings_volumes_tpw_2020_2024.csv", stringsAsFactors = FALSE)

get_dest_mean_2020_2024 <- function(dest, sp_code, cc) {
  sub <- ann_pr[ann_pr$Dest_Use == dest & ann_pr$Species == sp_code & ann_pr$Country == cc & ann_pr$Year >= 2020 & ann_pr$Year <= 2024, ]
  if (nrow(sub) == 0) sub <- ann_pr[ann_pr$Dest_Use == dest & ann_pr$Species == sp_code & ann_pr$Country == cc, ]
  mean(sub$Price_Real2012_EUR_per_kg)
}

build_tpw_prices <- function() {
  out <- list(sprat = numeric(3), herring = numeric(3), cod = p_dock$cod)
  names(out$sprat) <- c("DK", "PL", "SE")
  names(out$herring) <- c("DK", "PL", "SE")
  for (sp_pair in list(c("SPR", "sprat"), c("HER", "herring"))) {
    sp_code <- sp_pair[1]; sp_nm <- sp_pair[2]
    for (cc in c("DK", "PL", "SE")) {
      rw <- tpw_df[tpw_df$Species == sp_code & tpw_df$Country == cc, ]
      w_ind <- rw$IND_Share_Observed[1]
      w_hcn <- rw$HCN_Share_Observed[1]
      p_ind <- get_dest_mean_2020_2024("IND", sp_code, cc)
      p_hcn <- get_dest_mean_2020_2024("HCN", sp_code, cc)
      out[[sp_nm]][[cc]] <- w_ind * p_ind + w_hcn * p_hcn
    }
  }
  out
}

build_pure_ind_prices <- function() {
  out <- list(sprat = numeric(3), herring = numeric(3), cod = p_dock$cod)
  names(out$sprat) <- c("DK", "PL", "SE")
  names(out$herring) <- c("DK", "PL", "SE")
  for (sp_pair in list(c("SPR", "sprat"), c("HER", "herring"))) {
    sp_code <- sp_pair[1]; sp_nm <- sp_pair[2]
    for (cc in c("DK", "PL", "SE")) {
      out[[sp_nm]][[cc]] <- get_dest_mean_2020_2024("IND", sp_code, cc)
    }
  }
  out
}

p_tpw <- build_tpw_prices()
p_ind <- build_pure_ind_prices()
cat("TPW-weighted 2020-2024 prices (2012 EUR/kg):\n")
print(p_tpw)
cat("Pure-IND 2020-2024 pelagic prices (2012 EUR/kg):\n")
print(p_ind)

# Helper: solve full 5-partition pooled-cap cod-moratorium game
solve_cod_moratorium_game <- function(Td, Sd, cod_mult = 0.22, p_ovr = NULL, cm_ovr = NULL) {
  F_cap_bycatch <- c(rep(1.0, 6), 0.015 * RS_SHARES$cod)
  cod_cap_tot <- 0.015 * sum(RS_SHARES$cod)
  eq_mor <- solve_regime_equilibria(
    Td = Td, Sd = Sd, x0_override = x0_2024,
    u0_mode = "endogenous", cod_prod_mult = cod_mult,
    price_override = p_ovr, cost_mult = cm_ovr,
    F_upper_vec = F_cap_bycatch, verify_nash = TRUE
  )
  stopifnot(eq_mor$all_converged, eq_mor$max_dev_meur < 0.05)

  solve_mor_coal <- function(pair_idx, out_idx, pair_target, out_target, is_gc = FALSE) {
    if (is_gc) {
      eval_gc <- function(v) {
        pen <- 1e11 * pmax(0, sum(v[7:9]) - cod_cap_tot)^2
        Prof(v, "All", Tdif = Td, Sdif = Sd, x0_override = x0_2024, u0_mode = "endogenous",
             cod_prod_mult = cod_mult, price_override = p_ovr, cost_mult = cm_ovr) - pen
      }
      best <- NULL
      for (s0 in list(eq_mor$solutions$GC$x, c(0.3, 0, 0, 0.3, 0, 0, cod_cap_tot, 0, 0), rep(0.1, 9) * c(rep(1, 6), rep(0.05, 3)))) {
        o <- optim(pmin(c(rep(1, 6), rep(cod_cap_tot, 3)), s0), function(v) eval_gc(v) / 1e9,
                   method = "L-BFGS-B", lower = rep(0, 9), upper = c(rep(1, 6), rep(cod_cap_tot, 3)), control = list(fnscale = -1, maxit = 1000))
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
      Prof(Xu, pair_target, Tdif = Td, Sdif = Sd, x0_override = x0_2024, u0_mode = "endogenous",
           cod_prod_mult = cod_mult, price_override = p_ovr, cost_mult = cm_ovr) - pen
    }
    x <- eq_mor$solutions$NC$x
    ub_p <- c(rep(1, 4), rep(cod_pair_cap, 2))
    for (iter in 1:140) {
      o_p <- optim(pmin(ub_p, x[pair_idx]), function(v) pair_eval(v, x) / 1e9, method = "L-BFGS-B", lower = rep(0, 6), upper = ub_p, control = list(fnscale = -1, maxit = 700))
      o_o <- optim(pmin(F_cap_bycatch[out_idx], x[out_idx]), function(v) {
        Xu <- x; Xu[out_idx] <- v
        Prof(Xu, out_target, Tdif = Td, Sdif = Sd, x0_override = x0_2024, u0_mode = "endogenous",
             cod_prod_mult = cod_mult, price_override = p_ovr, cost_mult = cm_ovr) / 1e9
      }, method = "L-BFGS-B", lower = rep(0, 3), upper = F_cap_bycatch[out_idx], control = list(fnscale = -1, maxit = 500))
      xn <- x; xn[pair_idx] <- o_p$par; xn[out_idx] <- o_o$par
      st <- xn - x; x <- x + 0.5 * st
      if (max(abs(st)) < 5e-6) break
    }
    dev_p <- (o_p$value * 1e9 - pair_eval(x[pair_idx], x)) / 1e6
    dev_o <- (o_o$value * 1e9 - Prof(x, out_target, Tdif = Td, Sdif = Sd, x0_override = x0_2024, u0_mode = "endogenous",
                                      cod_prod_mult = cod_mult, price_override = p_ovr, cost_mult = cm_ovr)) / 1e6
    list(x = x, dev = max(0, dev_p, dev_o))
  }

  gc_m <- solve_mor_coal(NULL, NULL, NULL, NULL, is_gc = TRUE)
  c1_m <- solve_mor_coal(c(1,2,4,5,7,8), c(3,6,9), "DenPol", "Swe")
  c2_m <- solve_mor_coal(c(1,3,4,6,7,9), c(2,5,8), "DenSwe", "Pol")
  c3_m <- solve_mor_coal(c(2,3,5,6,8,9), c(1,4,7), "PolSwe", "Den")
  pay_m <- function(x) c(
    DK = Prof(x, "Den", Tdif = Td, Sdif = Sd, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = cod_mult, price_override = p_ovr, cost_mult = cm_ovr),
    PL = Prof(x, "Pol", Tdif = Td, Sdif = Sd, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = cod_mult, price_override = p_ovr, cost_mult = cm_ovr),
    SE = Prof(x, "Swe", Tdif = Td, Sdif = Sd, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = cod_mult, price_override = p_ovr, cost_mult = cm_ovr)
  )
  payoffs_m <- list(NC = eq_mor$payoffs$NC, GC = pay_m(gc_m$x), C1 = pay_m(c1_m$x), C2 = pay_m(c2_m$x), C3 = pay_m(c3_m$x))
  st <- summarize_pfg_stability(payoffs_m)
  list(
    payoffs = payoffs_m, st = st,
    x_nc = eq_mor$solutions$NC$x, x_gc = gc_m$x,
    max_dev = max(eq_mor$max_dev_meur, gc_m$dev, c1_m$dev, c2_m$dev, c3_m$dev)
  )
}

# Helper: solve bounded additive Art. 16(8) corridor GC UNDER cod moratorium
solve_moratorium_corridor_gc <- function(eta, Td, Sd, p_ovr, cm_ovr, cod_mult = 0.22, x_gc_uncon = NULL) {
  cod_cap_tot <- 0.015 * sum(RS_SHARES$cod)
  ub <- c(rep(1, 6), rep(cod_cap_tot, 3))
  if (eta == 0) {
    map3_to_9 <- function(f3) c(f3[1] * RS_SHARES$sprat, f3[2] * RS_SHARES$herring, min(cod_cap_tot, f3[3]) * RS_SHARES$cod)
    best <- NULL
    for (s0 in list(c(0.25, 0.25, 0.015), c(0.4, 0.35, 0.015), c(0.15, 0.2, 0.01))) {
      o <- optim(s0, fn = function(v) Prof(map3_to_9(v), "All", Tdif = Td, Sdif = Sd, x0_override = x0_2024,
                                           u0_mode = "endogenous", cod_prod_mult = cod_mult,
                                           price_override = p_ovr, cost_mult = cm_ovr) / 1e9,
                 method = "L-BFGS-B", lower = c(0, 0, 0), upper = c(1, 1, 0.015), control = list(fnscale = -1, maxit = 1000))
      if (is.null(best) || o$value > best$value) best <- o
    }
    x_opt <- map3_to_9(best$par)
  } else if (eta >= 1.0 && !is.null(x_gc_uncon)) {
    x_opt <- x_gc_uncon
  } else {
    fn_pen <- function(v) {
      v <- pmin(ub, pmax(0, v))
      pen <- 1e11 * pmax(0, sum(v[7:9]) - cod_cap_tot)^2
      for (k in 0:2) {
        idx <- (k * 3 + 1):(k * 3 + 3)
        ftot <- sum(v[idx])
        if (ftot > 1e-8) {
          w <- v[idx] / ftot
          al <- ALPHA_VEC[idx]
          lo <- pmax(0, al - eta)
          hi <- pmin(1, al + eta)
          viol <- pmax(0, lo - w) + pmax(0, w - hi)
          pen <- pen + 1e12 * sum(viol^2)
        }
      }
      Prof(v, "All", Tdif = Td, Sdif = Sd, x0_override = x0_2024, u0_mode = "endogenous",
           cod_prod_mult = cod_mult, price_override = p_ovr, cost_mult = cm_ovr) - pen
    }
    rs0 <- solve_moratorium_corridor_gc(0, Td, Sd, p_ovr, cm_ovr, cod_mult = cod_mult)$x
    starts <- list(rs0, pmin(ub, c(0.3, 0.05, 0.05, 0.25, 0.05, 0.05, cod_cap_tot, 0, 0)))
    if (!is.null(x_gc_uncon)) starts[[length(starts) + 1]] <- pmin(ub, 0.5 * rs0 + 0.5 * x_gc_uncon)
    best <- NULL
    for (s0 in starts) {
      o <- optim(s0, fn = function(v) fn_pen(v) / 1e9, method = "L-BFGS-B", lower = rep(0, 9), upper = ub, control = list(fnscale = -1, maxit = 1200))
      if (is.null(best) || o$value > best$value) best <- o
    }
    x_opt <- best$par; x_opt[x_opt < 1e-10] <- 0
  }
  pay <- c(
    DK = Prof(x_opt, "Den", Tdif = Td, Sdif = Sd, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = cod_mult, price_override = p_ovr, cost_mult = cm_ovr),
    PL = Prof(x_opt, "Pol", Tdif = Td, Sdif = Sd, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = cod_mult, price_override = p_ovr, cost_mult = cm_ovr),
    SE = Prof(x_opt, "Swe", Tdif = Td, Sdif = Sd, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = cod_mult, price_override = p_ovr, cost_mult = cm_ovr)
  )
  ssb_opt <- simulate_biomass(x_opt, Td = Td, Sd = Sd, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = cod_mult)
  ser_opt <- compute_fleet_series(ssb_opt, x_opt, price_override = p_ovr, cost_mult = cm_ovr)
  pl_pel_kt <- mean((ser_opt$PL$Ls + ser_opt$PL$Lh)[-1]) / 1e6
  se_pel_kt <- mean((ser_opt$SE$Ls + ser_opt$SE$Lh)[-1]) / 1e6
  list(x = x_opt, pay = pay, total = sum(pay), pl_pel_kt = pl_pel_kt, se_pel_kt = se_pel_kt)
}

all_rows <- list()

# ===========================================================================
# PANEL A: Joint EU Policy — Art. 16(8) Corridors UNDER Cod Bycatch Moratorium
# ===========================================================================
# Panel A tests whether combining EU Article 16(8) additive quota corridors (|F_{i,n}/F_i^tot - s_bar| <= eta)
# with the statutory Eastern Baltic cod bycatch moratorium (F_c^tot <= 0.015) stabilizes pelagic treaties
# under full Bondareva-Shapley core checks (Eq. (8)) while retaining domestic Polish and Swedish landings.
cache_A <- "Results/.cache_17_panelA.rds"
if (file.exists(cache_A)) {
  cat("[Panel A] Loaded from cache.\n")
  all_rows[[length(all_rows) + 1]] <- readRDS(cache_A)
} else {
  cat("[Panel A] Solving Joint Art. 16(8) Quota Corridors + Cod Moratorium across BS/S1/S2...\n")
  panelA_cfgs <- expand.grid(
    price_nm = c("Historical prices (2012 EUR)", "Baltic-calibrated dockside (2020-2024, 1.20x cost)"),
    sc = names(SCENARIO_PARAMS),
    stringsAsFactors = FALSE
  )
  panelA_res <- parallel::mclapply(seq_len(nrow(panelA_cfgs)), function(idx) {
    set.seed(7100L + idx)
    pnm <- panelA_cfgs$price_nm[idx]
    sc <- panelA_cfgs$sc[idx]
    sp <- SCENARIO_PARAMS[[sc]]
    p_ovr <- if (grepl("Baltic-calibrated", pnm)) p_dock else NULL
    cm_ovr <- if (grepl("Baltic-calibrated", pnm)) cm_dock else c(DK = 1, PL = 1, SE = 1)
    gm <- solve_cod_moratorium_game(sp$Tdif, sp$Sdif, cod_mult = 0.22, p_ovr = p_ovr, cm_ovr = cm_ovr)
    ssb_nc <- simulate_biomass(gm$x_nc, Td = sp$Tdif, Sd = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = 0.22)
    ser_nc <- compute_fleet_series(ssb_nc, gm$x_nc, price_override = p_ovr, cost_mult = cm_ovr)
    nc_pl_se_kt <- mean((ser_nc$PL$Ls + ser_nc$PL$Lh + ser_nc$SE$Ls + ser_nc$SE$Lh)[-1]) / 1e6

    rows <- list()
    for (eta in c(0.00, 0.25, 0.50, 0.75, 1.00)) {
      res <- solve_moratorium_corridor_gc(eta, sp$Tdif, sp$Sdif, p_ovr, cm_ovr, cod_mult = 0.22, x_gc_uncon = gm$x_gc)
      pay_alt <- gm$payoffs
      pay_alt$GC <- res$pay
      st_alt <- summarize_pfg_stability(pay_alt)
      ret_pct <- if (nc_pl_se_kt > 0) 100 * (res$pl_pel_kt + res$se_pel_kt) / nc_pl_se_kt else 0
      rows[[length(rows) + 1]] <- data.frame(
        Panel = "A_Joint_Corridor_CodMoratorium",
        Specification = sprintf("%s | eta=%.2f", pnm, eta),
        Scenario = sc,
        Param_Value = eta,
        NC_Total_MEUR = st_alt$NC_Total / 1e6,
        GC_Total_MEUR = st_alt$GC_Total / 1e6,
        Surplus_MEUR = st_alt$Surplus / 1e6,
        PFG_Slack_MEUR = st_alt$PFG_Slack / 1e6,
        Rel_Margin_Pct = st_alt$Rel_PFG_Margin_Pct,
        Exact_Nuc_DK_Tr_MEUR = st_alt$Exact_Nuc_Tr[["DK"]] / 1e6,
        PL_SE_Pelagic_Retained_Pct = ret_pct,
        Min_Pelagic_F_PL_SE = min(res$x[c(2, 3, 5, 6)]),
        Delta_Core_NonEmpty = st_alt$Delta_Core_NonEmpty,
        PFG_Is_DeltaNucleolus = st_alt$PFG_Is_DeltaNucleolus,
        Max_Dev_MEUR = gm$max_dev,
        stringsAsFactors = FALSE
      )
    }
    bind_rows(rows)
  }, mc.cores = n_cores)
  stopifnot(!any(vapply(panelA_res, inherits, logical(1), "try-error")))
  dfA <- bind_rows(panelA_res)
  saveRDS(dfA, cache_A)
  all_rows[[length(all_rows) + 1]] <- dfA
}

# ===========================================================================
# PANEL B: Empirical ICES Cod-Collapse Productivity Sensitivity Band
# ===========================================================================
# Panel B sweeps cod_prod_mult in {0.15, 0.22, 0.29, 0.36, 0.50} on (a_{ch}, b_{c,S}), bracketing
# observed ICES Eastern Baltic cod SSB ratios (0.287 in 2019-2023; 0.362 in 2015-2023 vs 1975-2010).
cache_B <- "Results/.cache_17_panelB.rds"
if (file.exists(cache_B)) {
  cat("[Panel B] Loaded from cache.\n")
  all_rows[[length(all_rows) + 1]] <- readRDS(cache_B)
} else {
  cat("[Panel B] Solving Cod-Collapse Productivity Sensitivity (0.15..0.50) under BS...\n")
  panelB_cfgs <- expand.grid(
    price_nm = c("Historical prices (2012 EUR)", "Baltic-calibrated dockside (2020-2024, 1.20x cost)"),
    cod_mult = c(0.15, 0.22, 0.29, 0.36, 0.50),
    stringsAsFactors = FALSE
  )
  panelB_res <- parallel::mclapply(seq_len(nrow(panelB_cfgs)), function(idx) {
    set.seed(7200L + idx)
    pnm <- panelB_cfgs$price_nm[idx]
    cmult_cod <- panelB_cfgs$cod_mult[idx]
    p_ovr <- if (grepl("Baltic-calibrated", pnm)) p_dock else NULL
    cm_ovr <- if (grepl("Baltic-calibrated", pnm)) cm_dock else c(DK = 1, PL = 1, SE = 1)
    gm <- solve_cod_moratorium_game(0, 0, cod_mult = cmult_cod, p_ovr = p_ovr, cm_ovr = cm_ovr)
    ssb_gc <- simulate_biomass(gm$x_gc, Td = 0, Sd = 0, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = cmult_cod)
    mean_cod_kt <- mean(ssb_gc[3, -1]) / 1e6
    data.frame(
      Panel = "B_Cod_Productivity_Sensitivity",
      Specification = sprintf("%s | cod_mult=%.2f (mean cod SSB=%.1f kt)", pnm, cmult_cod, mean_cod_kt),
      Scenario = "BS",
      Param_Value = cmult_cod,
      NC_Total_MEUR = gm$st$NC_Total / 1e6,
      GC_Total_MEUR = gm$st$GC_Total / 1e6,
      Surplus_MEUR = gm$st$Surplus / 1e6,
      PFG_Slack_MEUR = gm$st$PFG_Slack / 1e6,
      Rel_Margin_Pct = gm$st$Rel_PFG_Margin_Pct,
      Exact_Nuc_DK_Tr_MEUR = gm$st$Exact_Nuc_Tr[["DK"]] / 1e6,
      PL_SE_Pelagic_Retained_Pct = NA_real_,
      Min_Pelagic_F_PL_SE = NA_real_,
      Delta_Core_NonEmpty = gm$st$Delta_Core_NonEmpty,
      PFG_Is_DeltaNucleolus = gm$st$PFG_Is_DeltaNucleolus,
      Max_Dev_MEUR = gm$max_dev,
      stringsAsFactors = FALSE
    )
  }, mc.cores = n_cores)
  stopifnot(!any(vapply(panelB_res, inherits, logical(1), "try-error")))
  dfB <- bind_rows(panelB_res)
  saveRDS(dfB, cache_B)
  all_rows[[length(all_rows) + 1]] <- dfB
}

# ===========================================================================
# PANEL C: Empirical Utilization Weights & Asymmetric Pelagic Fleet Costs
# ===========================================================================
# Panel C replaces judgmental Baltic dockside utilization weights with official 2020-2024 Eurostat TPW
# volume shares and pure 100% industrial prices, and tests national cost asymmetry (PL 0.75x, SE 0.95x,
# DK 1.00x) under both linear effort-share costs (Eq. (5)) and strictly convex quadratic congestion.
cache_C <- "Results/.cache_17_panelC.rds"
if (file.exists(cache_C)) {
  cat("[Panel C] Loaded from cache.\n")
  all_rows[[length(all_rows) + 1]] <- readRDS(cache_C)
} else {
  cat("[Panel C] Solving Eurostat TPW-Weighted, Pure-IND, & Asymmetric Fleet Cost regimes...\n")
  panelC_specs <- list(
    list(nm = "Eurostat TPW-weighted prices (2020-2024, 1.20x cost)", pr = p_tpw, cm = c(DK=1.20, PL=1.20, SE=1.20), cost_mode = "effort_share"),
    list(nm = "Pure industrial Baltic pelagic prices (100% IND, 1.20x cost)", pr = p_ind, cm = c(DK=1.20, PL=1.20, SE=1.20), cost_mode = "effort_share"),
    list(nm = "Asymmetric fleet costs (DK 1.00x, SE 0.95x, PL 0.75x; effort-share)", pr = NULL, cm = c(DK=1.00, PL=0.75, SE=0.95), cost_mode = "effort_share"),
    list(nm = "Asymmetric fleet costs + strictly convex quadratic (interior harvests)", pr = NULL, cm = c(DK=1.00, PL=0.75, SE=0.95), cost_mode = "strict_quad")
  )
  panelC_grid <- expand.grid(cfg_i = seq_along(panelC_specs), sc = names(SCENARIO_PARAMS), stringsAsFactors = FALSE)
  panelC_res <- parallel::mclapply(seq_len(nrow(panelC_grid)), function(idx) {
    set.seed(7300L + idx)
    cfg <- panelC_specs[[panelC_grid$cfg_i[idx]]]
    sc <- panelC_grid$sc[idx]
    sp <- SCENARIO_PARAMS[[sc]]
    eq <- solve_robust(Td = sp$Tdif, Sd = sp$Sdif, price_override = cfg$pr, cost_mult = cfg$cm, cost_mode = cfg$cost_mode)
    st <- summarize_pfg_stability(eq$payoffs)
    ssb_nc <- simulate_biomass(eq$solutions$NC$x, Td = sp$Tdif, Sd = sp$Sdif)
    ser_nc <- compute_fleet_series(ssb_nc, eq$solutions$NC$x, price_override = cfg$pr, cost_mult = cfg$cm, cost_mode = cfg$cost_mode)
    ssb_gc <- simulate_biomass(eq$solutions$GC$x, Td = sp$Tdif, Sd = sp$Sdif)
    ser_gc <- compute_fleet_series(ssb_gc, eq$solutions$GC$x, price_override = cfg$pr, cost_mult = cfg$cm, cost_mode = cfg$cost_mode)
    nc_kt <- mean((ser_nc$PL$Ls + ser_nc$PL$Lh + ser_nc$SE$Ls + ser_nc$SE$Lh)[-1]) / 1e6
    gc_kt <- mean((ser_gc$PL$Ls + ser_gc$PL$Lh + ser_gc$SE$Ls + ser_gc$SE$Lh)[-1]) / 1e6
    data.frame(
      Panel = "C_Utilization_and_CostAsymmetry",
      Specification = cfg$nm,
      Scenario = sc,
      Param_Value = NA_real_,
      NC_Total_MEUR = st$NC_Total / 1e6,
      GC_Total_MEUR = st$GC_Total / 1e6,
      Surplus_MEUR = st$Surplus / 1e6,
      PFG_Slack_MEUR = st$PFG_Slack / 1e6,
      Rel_Margin_Pct = st$Rel_PFG_Margin_Pct,
      Exact_Nuc_DK_Tr_MEUR = st$Exact_Nuc_Tr[["DK"]] / 1e6,
      PL_SE_Pelagic_Retained_Pct = if (nc_kt > 0) 100 * gc_kt / nc_kt else 0,
      Min_Pelagic_F_PL_SE = min(eq$solutions$GC$x[c(2, 3, 5, 6)]),
      Delta_Core_NonEmpty = st$Delta_Core_NonEmpty,
      PFG_Is_DeltaNucleolus = st$PFG_Is_DeltaNucleolus,
      Max_Dev_MEUR = eq$max_dev_meur,
      stringsAsFactors = FALSE
    )
  }, mc.cores = n_cores)
  stopifnot(!any(vapply(panelC_res, inherits, logical(1), "try-error")))
  dfC <- bind_rows(panelC_res)
  saveRDS(dfC, cache_C)
  all_rows[[length(all_rows) + 1]] <- dfC
}

# ===========================================================================
# PANEL D: Empirical OECD S03 Fuel-Only & Attribution-Weight Sensitivity
# ===========================================================================
# Panel D tests the operating-cost subsidy distortion mechanism (Eq. (11) & Eq. (A.6)) across narrower
# OECD S03 fuel-tax concessions alone, Baltic Proper (Area 27.3.d) catch shares, and uniform 33% weights.
cat("[Panel D] Solving OECD S03 Fuel-Only & Attribution-Weight Subsidy Sensitivity...\n")
oecd_raw <- read.csv("Data/oecd_fse_baltic_2008_2022.csv", stringsAsFactors = FALSE)
oecd_sum <- read.csv("Data/oecd_fse_baltic_summary.csv", stringsAsFactors = FALSE)
sh_df <- read.csv("Data/eurostat_baltic_area27_shares_2015_2024.csv", stringsAsFactors = FALSE)
oecd_defl <- c(DK = 1.0489, PL = 1.0768, SE = 1.0768)
fse_cap_real <- setNames(oecd_sum$Cap_CostReducing_MEUR_yr, oecd_sum$Country)[c("DK", "PL", "SE")] / oecd_defl

# Compute S03 annual mean (EUR M/yr, 2012 EUR) over matched windows (DK 2015-2020, PL/SE 2015-2022)
s03_real <- sapply(c("DK", "PL", "SE"), function(cc) {
  max_yr <- if (cc == "DK") 2020 else 2022
  n_yr <- if (cc == "DK") 6 else 8
  sub <- oecd_raw[oecd_raw$Country == cc & oecd_raw$Support_Cat == "S03" & oecd_raw$Year >= 2015 & oecd_raw$Year <= max_yr, ]
  (sum(sub$Value_EUR) / n_yr / 1e6) / oecd_defl[[cc]]
})

sols_v2 <- read.csv("Results/Coalition_Solutions.csv", stringsAsFactors = FALSE)
r_bs_nc <- sols_v2[sols_v2$Scenario == "BS" & sols_v2$Structure == "NC", ]
X_bs_nc <- c(r_bs_nc$Fs_DK, r_bs_nc$Fs_PL, r_bs_nc$Fs_SE, r_bs_nc$Fh_DK, r_bs_nc$Fh_PL, r_bs_nc$Fh_SE, r_bs_nc$Fc_DK, r_bs_nc$Fc_PL, r_bs_nc$Fc_SE)
ssb_bs_nc <- simulate_biomass(X_bs_nc, Td = 0, Sd = 0, t_max = 80)
ser_bs_nc <- compute_fleet_series(ssb_bs_nc, X_bs_nc, t_max = 80)
pv_factor <- function(r, n_yrs) sum(1 / (1 + r)^(0:(n_yrs - 1)))
ann_cost_meur <- sapply(c("DK", "PL", "SE"), function(cc) {
  s_cc <- ser_bs_nc[[cc]]
  rev_npv <- sum((s_cc$Ls * ECON_PRICES$sprat[[cc]] + s_cc$Lh * ECON_PRICES$herring[[cc]] + s_cc$Lc * ECON_PRICES$cod[[cc]]) / (1 + ECON_DISCOUNT[[cc]])^(0:80))
  ((rev_npv - s_cc$total_npv) / pv_factor(ECON_DISCOUNT[[cc]], 81)) / 1e6
})

w_sd22_32 <- setNames(sh_df$Baltic_SD22_32_Share, sh_df$Country)[c("DK", "PL", "SE")]
w_27_3_d <- setNames(sh_df$Baltic_27_3_d_Share, sh_df$Country)[c("DK", "PL", "SE")]
sub_s03_sd <- setNames(pmin(0.45, (w_sd22_32 * s03_real) / ann_cost_meur), c("DK", "PL", "SE"))
sub_cap_273d <- setNames(pmin(0.45, (w_27_3_d * fse_cap_real) / ann_cost_meur), c("DK", "PL", "SE"))
sub_cap_unif33 <- setNames(pmin(0.45, (c(DK=1/3, PL=1/3, SE=1/3) * fse_cap_real) / ann_cost_meur), c("DK", "PL", "SE"))

cat("S03 fuel-only subsidy ratios (SD 22-32):", paste(names(sub_s03_sd), sprintf("%.1f%%", 100 * sub_s03_sd), collapse = ", "), "\n")
cat("Cap/cost-reducing FSE (27.3.d only):", paste(names(sub_cap_273d), sprintf("%.1f%%", 100 * sub_cap_273d), collapse = ", "), "\n")
cat("Cap/cost-reducing FSE (uniform 33%):", paste(names(sub_cap_unif33), sprintf("%.1f%%", 100 * sub_cap_unif33), collapse = ", "), "\n")

panelD_specs <- list(
  list(nm = sprintf("OECD S03 fuel-only x SD22-32 (DK %.1f%%, PL %.1f%%, SE %.1f%%)", 100*sub_s03_sd["DK"], 100*sub_s03_sd["PL"], 100*sub_s03_sd["SE"]), cm = 1 - sub_s03_sd),
  list(nm = sprintf("OECD Cap-FSE x 27.3.d shares (DK %.1f%%, PL %.1f%%, SE %.1f%%)", 100*sub_cap_273d["DK"], 100*sub_cap_273d["PL"], 100*sub_cap_273d["SE"]), cm = 1 - sub_cap_273d),
  list(nm = sprintf("OECD Cap-FSE x uniform 33%% (DK %.1f%%, PL %.1f%%, SE %.1f%%)", 100*sub_cap_unif33["DK"], 100*sub_cap_unif33["PL"], 100*sub_cap_unif33["SE"]), cm = 1 - sub_cap_unif33)
)
panelD_grid <- expand.grid(cfg_i = seq_along(panelD_specs), sc = names(SCENARIO_PARAMS), stringsAsFactors = FALSE)
panelD_res <- parallel::mclapply(seq_len(nrow(panelD_grid)), function(idx) {
  set.seed(7400L + idx)
  cfg <- panelD_specs[[panelD_grid$cfg_i[idx]]]
  sc <- panelD_grid$sc[idx]
  sp <- SCENARIO_PARAMS[[sc]]
  eq <- solve_robust(Td = sp$Tdif, Sd = sp$Sdif, cost_mult = cfg$cm)
  st <- summarize_pfg_stability(eq$payoffs)
  data.frame(
    Panel = "D_Empirical_Subsidy_Sensitivity",
    Specification = cfg$nm,
    Scenario = sc,
    Param_Value = NA_real_,
    NC_Total_MEUR = st$NC_Total / 1e6,
    GC_Total_MEUR = st$GC_Total / 1e6,
    Surplus_MEUR = st$Surplus / 1e6,
    PFG_Slack_MEUR = st$PFG_Slack / 1e6,
    Rel_Margin_Pct = st$Rel_PFG_Margin_Pct,
    Exact_Nuc_DK_Tr_MEUR = st$Exact_Nuc_Tr[["DK"]] / 1e6,
    PL_SE_Pelagic_Retained_Pct = NA_real_,
    Min_Pelagic_F_PL_SE = NA_real_,
    Delta_Core_NonEmpty = st$Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = st$PFG_Is_DeltaNucleolus,
    Max_Dev_MEUR = eq$max_dev_meur,
    stringsAsFactors = FALSE
  )
}, mc.cores = n_cores)
errsD <- which(vapply(panelD_res, inherits, logical(1), "try-error"))
if (length(errsD) > 0) {
  for (i in errsD) cat("Panel D worker error idx=", i, ":", as.character(panelD_res[[i]]), "\n")
  stop("Panel D failed on workers: ", paste(errsD, collapse = ", "))
}
all_rows[[length(all_rows) + 1]] <- bind_rows(panelD_res)

out_df <- bind_rows(all_rows)
write.csv(out_df, "Results/Empirical_Validation_and_Joint_Policy.csv", row.names = FALSE)
unlink(c("Results/.cache_17_panelA.rds", "Results/.cache_17_panelB.rds", "Results/.cache_17_panelC.rds"))
cat(sprintf("DONE: Saved %d verified rows to Results/Empirical_Validation_and_Joint_Policy.csv (max_dev=%.5f MEUR)\n",
            nrow(out_df), max(out_df$Max_Dev_MEUR, na.rm = TRUE)))

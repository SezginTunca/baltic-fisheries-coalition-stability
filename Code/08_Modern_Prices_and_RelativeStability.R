#!/usr/bin/env Rscript
# 08_Modern_Prices_and_RelativeStability.R
# Market prices and EU Common Fisheries Policy quota-exchange analysis:
#   1. Solves all 5 coalition equilibria (BS, S1, S2 x NC, GC, C1, C2, C3) under
#      HICP-deflated constant-2012-euro Eurostat ex-vessel price regimes (Baltic-calibrated
#      dockside, matched 2020-2021 aggregate port, matched human-consumption, 2018-2025,
#      unmatched recent stress test, and Baltic-calibrated dockside under cod moratorium)
#      plus an un-deflated 2023-2025 nominal reference check.
#   2. Evaluates EU-CFP Relative Stability (alpha_RS from Eurostat 2015-2024 Baltic 27.3.d)
#      and bounded quota-exchange regimes (eta in {0, 0.25, 0.50, 0.75, 1.00}) plus
#      proportional vs additive quota-exchange corridors and cost/price-band sensitivity sweeps.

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

pr_real <- read.csv("Data/eurostat_baltic_prices_matched_real2012.csv", stringsAsFactors = FALSE)
pr_nom <- read.csv("Data/eurostat_baltic_prices_2018_2025.csv", stringsAsFactors = FALSE)
rs_df <- read.csv("Data/eurostat_baltic_catch_shares_2015_2024.csv", stringsAsFactors = FALSE)

build_price_list_real <- function(regime_name) {
  sub_r <- pr_real[pr_real$Price_Regime == regime_name, ]
  get_sp <- function(sp_code) {
    s <- sub_r[sub_r$Species == sp_code, ]
    v <- setNames(s$Real2012_EUR_kg, s$Country)
    v[c("DK", "PL", "SE")]
  }
  list(sprat = get_sp("SPR"), herring = get_sp("HER"), cod = get_sp("COD"))
}

build_price_list_nom <- function(col_name) {
  get_sp <- function(sp_code) {
    s <- pr_nom[pr_nom$Species == sp_code, ]
    v <- setNames(s[[col_name]], s$Country)
    v[c("DK", "PL", "SE")]
  }
  list(sprat = get_sp("SPR"), herring = get_sp("HER"), cod = get_sp("COD"))
}

get_rs_vec <- function(sp_code) {
  s <- rs_df[rs_df$Species == sp_code, ]
  v <- setNames(s$RS_Share, s$Country)
  v[c("DK", "PL", "SE")]
}
RS_SHARES <- list(sprat = get_rs_vec("SPR"), herring = get_rs_vec("HER"), cod = get_rs_vec("COD"))

regimes_cfg <- list(
  "Baltic-calibrated dockside (2020-2024, 2012 EUR, 1.20x cost)" = list(
    pr = build_price_list_real("Baltic-calibrated dockside (2020-2024, 2012 EUR)"),
    cm = c(DK = 1.20, PL = 1.20, SE = 1.20)
  ),
  "Matched all-use (2020-2021, 2012 EUR)" = list(
    pr = build_price_list_real("Matched all-use (2020-2021, 2012 EUR)"),
    cm = c(DK = 1, PL = 1, SE = 1)
  ),
  "Matched human-consumption (2022-2025, 2012 EUR)" = list(
    pr = build_price_list_real("Matched human-consumption (2022-2025, 2012 EUR)"),
    cm = c(DK = 1, PL = 1, SE = 1)
  ),
  "All-use 2018-2025 (DK pelagic 2020-2021, 2012 EUR)" = list(
    pr = build_price_list_real("All-use 2018-2025 (DK pelagic 2020-2021, 2012 EUR)"),
    cm = c(DK = 1, PL = 1, SE = 1)
  ),
  "Unmatched recent stress test (2023-2025 / DK 2020-2021, 2012 EUR)" = list(
    pr = build_price_list_real("Unmatched recent stress test (2023-2025 / DK 2020-2021, 2012 EUR)"),
    cm = c(DK = 1, PL = 1, SE = 1)
  ),
  "Unmatched recent nominal (2023-2025 / DK 2020-2021, nominal EUR)" = list(
    pr = build_price_list_nom("Recent_2023_2025_EUR_kg"),
    cm = c(DK = 1, PL = 1, SE = 1)
  )
)

stab_v2 <- read.csv("Results/Stability_Diagnostics.csv", stringsAsFactors = FALSE)
base_rows <- lapply(seq_len(nrow(stab_v2)), function(i) {
  r <- stab_v2[i, ]
  data.frame(
    Price_Regime = "Classic (Nieminen 2016, 2012 EUR)",
    Scenario = r$Scenario,
    NC_Total_MEUR = (r$NC_Den + r$NC_Pol + r$NC_Swe) / 1e6,
    GC_Total_MEUR = (r$GC_Den + r$GC_Pol + r$GC_Swe) / 1e6,
    Surplus_MEUR = r$Coop_Surplus / 1e6,
    DK_GC_minus_NC_MEUR = (r$GC_Den - r$NC_Den) / 1e6,
    PL_GC_minus_NC_MEUR = (r$GC_Pol - r$NC_Pol) / 1e6,
    SE_GC_minus_NC_MEUR = (r$GC_Swe - r$NC_Swe) / 1e6,
    PFG_Slack_MEUR = r$PFG_Core_Slack / 1e6,
    NBS_DK_gap_MEUR = (r$NBS_Alloc_Den - r$FR_Den) / 1e6,
    Shap_DK_gap_MEUR = (r$Shapley_Alloc_Den - r$FR_Den) / 1e6,
    dShap_Min_FR_gap_MEUR = min(r$DeltaShapley_Alloc_Den - r$FR_Den, r$DeltaShapley_Alloc_Pol - r$FR_Pol, r$DeltaShapley_Alloc_Swe - r$FR_Swe) / 1e6,
    PFG_DK_Tr_MEUR = r$PFG_Transfer_Den / 1e6,
    PFG_PL_Tr_MEUR = r$PFG_Transfer_Pol / 1e6,
    PFG_SE_Tr_MEUR = r$PFG_Transfer_Swe / 1e6,
    Exact_Nuc_DK_Tr_MEUR = r$PFG_Transfer_Den / 1e6,
    PairSlack_DKPL_MEUR = r$PFG_PairSlack_DKPL / 1e6,
    PairSlack_DKSE_MEUR = r$PFG_PairSlack_DKSE / 1e6,
    PairSlack_PLSE_MEUR = r$PFG_PairSlack_PLSE / 1e6,
    Third_Slack_MEUR = r$PFG_Core_Slack / 3e6,
    Delta_Core_NonEmpty = r$Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = r$PFG_Is_DeltaNucleolus,
    Rel_PFG_Margin_Pct = 100 * r$PFG_Core_Slack / (r$GC_Den + r$GC_Pol + r$GC_Swe),
    Max_Dev_MEUR = 0.0,
    stringsAsFactors = FALSE
  )
})

incremental <- (Sys.getenv("BALMAR_INCREMENTAL") == "1") && file.exists("Results/Modern_Prices_Stability.csv") && file.exists("Results/RelativeStability_Frontier.csv")
tasks <- expand.grid(reg_name = names(regimes_cfg), sc = names(SCENARIO_PARAMS), stringsAsFactors = FALSE)
if (incremental) {
  existing_mod <- read.csv("Results/Modern_Prices_Stability.csv", stringsAsFactors = FALSE) %>%
    filter(Price_Regime != "Baltic-calibrated dockside under cod moratorium (2020-2024, 2012 EUR, 1.20x cost)")
  if (!"Rel_PFG_Margin_Pct" %in% names(existing_mod)) {
    existing_mod$Rel_PFG_Margin_Pct <- 100 * existing_mod$PFG_Slack_MEUR / existing_mod$GC_Total_MEUR
  }
  tasks <- tasks %>%
    filter(
      sc == "BS",
      reg_name %in% c(
        "Baltic-calibrated dockside (2020-2024, 2012 EUR, 1.20x cost)",
        "Matched all-use (2020-2021, 2012 EUR)",
        "Unmatched recent stress test (2023-2025 / DK 2020-2021, 2012 EUR)"
      )
    )
  cat(sprintf("BALMAR_INCREMENTAL=1: caching %d BS modern-price equilibria + 3 cod-moratorium runs across %d workers...\n", nrow(tasks), n_cores))
} else {
  cat(sprintf("Solving %d contemporary price games across %d parallel workers...\n", nrow(tasks), n_cores))
}

mod_res <- parallel::mclapply(seq_len(nrow(tasks)), function(idx) {
  set.seed(2026L + idx)
  reg_name <- tasks$reg_name[idx]
  sc <- tasks$sc[idx]
  sp <- SCENARIO_PARAMS[[sc]]
  p_ovr <- regimes_cfg[[reg_name]]$pr
  cm_ovr <- regimes_cfg[[reg_name]]$cm
  eq <- solve_regime_equilibria(Td = sp$Tdif, Sd = sp$Sdif, price_override = p_ovr, cost_mult = cm_ovr, verify_nash = TRUE)
  stopifnot(eq$all_converged, eq$max_dev_meur < 0.05)
  st <- summarize_pfg_stability(eq$payoffs)
  dshap_min_gap <- min(st$dShap_Alloc - st$FR) / 1e6

  row <- data.frame(
    Price_Regime = reg_name,
    Scenario = sc,
    NC_Total_MEUR = st$NC_Total / 1e6,
    GC_Total_MEUR = st$GC_Total / 1e6,
    Surplus_MEUR = st$Surplus / 1e6,
    DK_GC_minus_NC_MEUR = st$GC_minus_NC[["DK"]] / 1e6,
    PL_GC_minus_NC_MEUR = st$GC_minus_NC[["PL"]] / 1e6,
    SE_GC_minus_NC_MEUR = st$GC_minus_NC[["SE"]] / 1e6,
    PFG_Slack_MEUR = st$PFG_Slack / 1e6,
    NBS_DK_gap_MEUR = (st$NBS_Alloc[["DK"]] - st$FR[["DK"]]) / 1e6,
    Shap_DK_gap_MEUR = (st$Shap_Alloc[["DK"]] - st$FR[["DK"]]) / 1e6,
    dShap_Min_FR_gap_MEUR = dshap_min_gap,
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
  list(key = paste(reg_name, sc, sep = "|"), row = row, eq = eq, st = st)
}, mc.cores = n_cores)

stopifnot(length(mod_res) == nrow(tasks), !any(vapply(mod_res, inherits, logical(1), "try-error")))

# 1b. Joint Baltic-calibrated dockside prices + persistent cod collapse & EU bycatch moratorium (BS, S1, S2)
# Use the exact ICES/RAM composite 2023-2024 post-collapse state from Data/ices_reference_points.csv
# (consistent with 09_ICES_Precautionary_and_PostCollapse.R; strictly non-negative linear BALMAR indices).
ref_ices <- read.csv("Data/ices_reference_points.csv", stringsAsFactors = FALSE)
x0_2024 <- setNames(ref_ices$x0_Init_BALMAR, ref_ices$Species)[c("Sprat", "Herring", "Cod")]
stopifnot(length(x0_2024) == 3, all(is.finite(x0_2024)), all(x0_2024 > 0))
p_dock <- regimes_cfg[["Baltic-calibrated dockside (2020-2024, 2012 EUR, 1.20x cost)"]]$pr
cm_dock <- regimes_cfg[["Baltic-calibrated dockside (2020-2024, 2012 EUR, 1.20x cost)"]]$cm
F_cap_bycatch <- c(rep(1.0, 6), 0.015 * RS_SHARES$cod)
cod_cap_tot <- 0.015 * sum(RS_SHARES$cod)

cat("Solving 3 joint Baltic-dockside + cod-moratorium regimes across 3 workers...\n")
mor_dock_res <- parallel::mclapply(names(SCENARIO_PARAMS), function(sc) {
  set.seed(2500L + match(sc, names(SCENARIO_PARAMS)))
  sp <- SCENARIO_PARAMS[[sc]]
  eq_mor <- solve_regime_equilibria(
    Td = sp$Tdif, Sd = sp$Sdif, x0_override = x0_2024,
    u0_mode = "endogenous", cod_prod_mult = 0.22,
    price_override = p_dock, cost_mult = cm_dock,
    F_upper_vec = F_cap_bycatch, verify_nash = TRUE
  )
  stopifnot(eq_mor$all_converged, eq_mor$max_dev_meur < 0.05)

  solve_mor_coal <- function(pair_idx, out_idx, pair_target, out_target, is_gc = FALSE) {
    if (is_gc) {
      eval_gc <- function(v) {
        pen <- 1e11 * pmax(0, sum(v[7:9]) - cod_cap_tot)^2
        Prof(v, "All", Tdif = sp$Tdif, Sdif = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous",
             cod_prod_mult = 0.22, price_override = p_dock, cost_mult = cm_dock) - pen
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
      Prof(Xu, pair_target, Tdif = sp$Tdif, Sdif = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous",
           cod_prod_mult = 0.22, price_override = p_dock, cost_mult = cm_dock) - pen
    }
    x <- eq_mor$solutions$NC$x
    ub_p <- c(rep(1, 4), rep(cod_pair_cap, 2))
    for (iter in 1:120) {
      o_p <- optim(pmin(ub_p, x[pair_idx]), function(v) pair_eval(v, x) / 1e9, method = "L-BFGS-B", lower = rep(0, 6), upper = ub_p, control = list(fnscale = -1, maxit = 700))
      o_o <- optim(pmin(F_cap_bycatch[out_idx], x[out_idx]), function(v) {
        Xu <- x; Xu[out_idx] <- v
        Prof(Xu, out_target, Tdif = sp$Tdif, Sdif = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous",
             cod_prod_mult = 0.22, price_override = p_dock, cost_mult = cm_dock) / 1e9
      }, method = "L-BFGS-B", lower = rep(0, 3), upper = F_cap_bycatch[out_idx], control = list(fnscale = -1, maxit = 500))
      xn <- x; xn[pair_idx] <- o_p$par; xn[out_idx] <- o_o$par
      st <- xn - x; x <- x + 0.5 * st
      if (max(abs(st)) < 5e-6) break
    }
    dev_p <- (o_p$value * 1e9 - pair_eval(x[pair_idx], x)) / 1e6
    dev_o <- (o_o$value * 1e9 - Prof(x, out_target, Tdif = sp$Tdif, Sdif = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous",
                                      cod_prod_mult = 0.22, price_override = p_dock, cost_mult = cm_dock)) / 1e6
    list(x = x, dev = max(0, dev_p, dev_o))
  }

  gc_m <- solve_mor_coal(NULL, NULL, NULL, NULL, is_gc = TRUE)
  c1_m <- solve_mor_coal(c(1,2,4,5,7,8), c(3,6,9), "DenPol", "Swe")
  c2_m <- solve_mor_coal(c(1,3,4,6,7,9), c(2,5,8), "DenSwe", "Pol")
  c3_m <- solve_mor_coal(c(2,3,5,6,8,9), c(1,4,7), "PolSwe", "Den")
  pay_m <- function(x) c(
    DK = Prof(x, "Den", Tdif = sp$Tdif, Sdif = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = 0.22, price_override = p_dock, cost_mult = cm_dock),
    PL = Prof(x, "Pol", Tdif = sp$Tdif, Sdif = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = 0.22, price_override = p_dock, cost_mult = cm_dock),
    SE = Prof(x, "Swe", Tdif = sp$Tdif, Sdif = sp$Sdif, x0_override = x0_2024, u0_mode = "endogenous", cod_prod_mult = 0.22, price_override = p_dock, cost_mult = cm_dock)
  )
  payoffs_m <- list(NC = eq_mor$payoffs$NC, GC = pay_m(gc_m$x), C1 = pay_m(c1_m$x), C2 = pay_m(c2_m$x), C3 = pay_m(c3_m$x))
  st <- summarize_pfg_stability(payoffs_m)
  dshap_min_gap <- min(st$dShap_Alloc - st$FR) / 1e6
  max_dev_tot <- max(eq_mor$max_dev_meur, gc_m$dev, c1_m$dev, c2_m$dev, c3_m$dev)
  stopifnot(max_dev_tot < 0.05)

  data.frame(
    Price_Regime = "Baltic-calibrated dockside under cod moratorium (2020-2024, 2012 EUR, 1.20x cost)",
    Scenario = sc,
    NC_Total_MEUR = st$NC_Total / 1e6,
    GC_Total_MEUR = st$GC_Total / 1e6,
    Surplus_MEUR = st$Surplus / 1e6,
    DK_GC_minus_NC_MEUR = st$GC_minus_NC[["DK"]] / 1e6,
    PL_GC_minus_NC_MEUR = st$GC_minus_NC[["PL"]] / 1e6,
    SE_GC_minus_NC_MEUR = st$GC_minus_NC[["SE"]] / 1e6,
    PFG_Slack_MEUR = st$PFG_Slack / 1e6,
    NBS_DK_gap_MEUR = (st$NBS_Alloc[["DK"]] - st$FR[["DK"]]) / 1e6,
    Shap_DK_gap_MEUR = (st$Shap_Alloc[["DK"]] - st$FR[["DK"]]) / 1e6,
    dShap_Min_FR_gap_MEUR = dshap_min_gap,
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
    Max_Dev_MEUR = max_dev_tot,
    stringsAsFactors = FALSE
  )
}, mc.cores = min(3L, n_cores))
stopifnot(length(mor_dock_res) == 3, !any(vapply(mor_dock_res, inherits, logical(1), "try-error")))

if (incremental) {
  mod_df <- bind_rows(existing_mod, mor_dock_res)
} else {
  mod_df <- bind_rows(c(base_rows, lapply(mod_res, `[[`, "row"), mor_dock_res))
}
write.csv(mod_df, "Results/Modern_Prices_Stability.csv", row.names = FALSE)

modern_eq_cache <- list()
for (item in mod_res) modern_eq_cache[[item$key]] <- list(eq = item$eq, st = item$st)
# Persist canonical payoffs for downstream Script 11 so all tables share exact identical equilibria
canonical_payoffs <- lapply(modern_eq_cache, function(z) list(payoffs = z$eq$payoffs, max_dev_meur = z$eq$max_dev_meur))
saveRDS(canonical_payoffs, "Results/.canonical_modern_payoffs.rds")

# 2. EU-CFP Article 16(8) Relative Stability & Bounded Quota-Exchange Frontier (Section 2.4 & 4.1).
# Under eta = 0, national fishing shares remain locked to 2015-2024 Eurostat Baltic shares s_bar_{i,n}.
# For 0 < eta < 1, additive corridors enforce |F_{i,n}/F_i^tot - s_bar_{i,n}| <= eta (clamped to [0, 1]),
# while proportional corridors enforce (1 - eta)*s_bar_{i,n} <= F_{i,n}/F_i^tot <= (1 + eta)*s_bar_{i,n}.
# Retained pelagic landings average operational years t = 1..80 and divide kg by 1e6 to report kt.
solve_bounded_rs_gc <- function(eta, Td, Sd, p_ovr, cm_ovr, corridor_mode = "additive") {
  alpha_vec <- c(RS_SHARES$sprat, RS_SHARES$herring, RS_SHARES$cod)
  if (eta == 0) {
    map3_to_9 <- function(f3) c(f3[1] * RS_SHARES$sprat, f3[2] * RS_SHARES$herring, f3[3] * RS_SHARES$cod)
    best <- NULL
    for (s0 in list(c(0.3, 0.3, 0.3), c(0.5, 0.4, 0.4), runif(3, 0.05, 0.6))) {
      o <- optim(s0, fn = function(v) Prof(map3_to_9(v), "All", Tdif = Td, Sdif = Sd, price_override = p_ovr, cost_mult = cm_ovr) / 1e9,
                 method = "L-BFGS-B", lower = c(0, 0, 0), upper = c(1, 1, 1), control = list(fnscale = -1, maxit = 1000))
      if (is.null(best) || o$value > best$value) best <- o
    }
    x_opt <- map3_to_9(best$par)
  } else if (eta >= 1.0 && corridor_mode == "additive") {
    eq <- solve_regime_equilibria(Td = Td, Sd = Sd, price_override = p_ovr, cost_mult = cm_ovr, verify_nash = FALSE, fast_grid = TRUE)
    x_opt <- eq$solutions$GC$x
  } else {
    fn_pen <- function(v) {
      v <- pmin(1, pmax(0, v))
      pen <- 0
      for (k in 0:2) {
        idx <- (k * 3 + 1):(k * 3 + 3)
        ftot <- sum(v[idx])
        if (ftot > 1e-8) {
          w <- v[idx] / ftot
          al <- alpha_vec[idx]
          if (corridor_mode == "additive") {
            lo <- pmax(0, al - eta)
            hi <- pmin(1, al + eta)
          } else {
            lo <- pmax(0, (1 - eta) * al)
            hi <- pmin(1, (1 + eta) * al)
          }
          viol <- pmax(0, lo - w) + pmax(0, w - hi)
          pen <- pen + 1e12 * sum(viol^2)
        }
      }
      Prof(v, "All", Tdif = Td, Sdif = Sd, price_override = p_ovr, cost_mult = cm_ovr) - pen
    }
    rs0 <- solve_bounded_rs_gc(0, Td, Sd, p_ovr, cm_ovr, corridor_mode = "additive")$x
    starts <- list(rs0, rep(0.15, 9), c(0.35, 0, 0, 0.3, 0, 0, 0.2, 0.1, 0.12))
    best <- NULL
    for (s0 in starts) {
      o <- optim(s0, fn = function(v) fn_pen(v) / 1e9, method = "L-BFGS-B",
                 lower = rep(0, 9), upper = rep(1, 9), control = list(fnscale = -1, maxit = 1200))
      if (is.null(best) || o$value > best$value) best <- o
    }
    x_opt <- best$par
    x_opt[x_opt < 1e-10] <- 0
  }
  pay <- c(
    DK = Prof(x_opt, "Den", Tdif = Td, Sdif = Sd, price_override = p_ovr, cost_mult = cm_ovr),
    PL = Prof(x_opt, "Pol", Tdif = Td, Sdif = Sd, price_override = p_ovr, cost_mult = cm_ovr),
    SE = Prof(x_opt, "Swe", Tdif = Td, Sdif = Sd, price_override = p_ovr, cost_mult = cm_ovr)
  )
  ssb_opt <- simulate_biomass(x_opt, Td = Td, Sd = Sd)
  ser_opt <- compute_fleet_series(ssb_opt, x_opt, price_override = p_ovr, cost_mult = cm_ovr)
  pl_pel_kt <- mean((ser_opt$PL$Ls + ser_opt$PL$Lh)[-1]) / 1e6
  se_pel_kt <- mean((ser_opt$SE$Ls + ser_opt$SE$Lh)[-1]) / 1e6
  list(x = x_opt, pay = pay, total = sum(pay), pl_pel_kt = pl_pel_kt, se_pel_kt = se_pel_kt)
}

sols_v2 <- read.csv("Results/Coalition_Solutions.csv", stringsAsFactors = FALSE)
if (!incremental) {
  front_regimes <- c(
    "Classic (Nieminen 2016, 2012 EUR)",
    "Baltic-calibrated dockside (2020-2024, 2012 EUR, 1.20x cost)",
    "Matched all-use (2020-2021, 2012 EUR)"
  )
  front_grid <- expand.grid(reg_label = front_regimes, sc = names(SCENARIO_PARAMS), eta = c(0.00, 0.25, 0.50, 0.75, 1.00), stringsAsFactors = FALSE)
  cat(sprintf("Solving %d quota-swap frontier points across %d workers...\n", nrow(front_grid), n_cores))

  front_res <- parallel::mclapply(seq_len(nrow(front_grid)), function(idx) {
    set.seed(4000L + idx)
    reg_label <- front_grid$reg_label[idx]
    sc <- front_grid$sc[idx]
    eta <- front_grid$eta[idx]
    sp <- SCENARIO_PARAMS[[sc]]
    p_ovr <- if (reg_label == "Classic (Nieminen 2016, 2012 EUR)") NULL else regimes_cfg[[reg_label]]$pr
    cm_ovr <- if (reg_label == "Classic (Nieminen 2016, 2012 EUR)") c(DK = 1, PL = 1, SE = 1) else regimes_cfg[[reg_label]]$cm

    if (reg_label == "Classic (Nieminen 2016, 2012 EUR)") {
      r_v2 <- stab_v2[stab_v2$Scenario == sc, ]
      s_nc <- sols_v2[sols_v2$Scenario == sc & sols_v2$Structure == "NC", ]
      x_nc <- c(s_nc$Fs_DK, s_nc$Fs_PL, s_nc$Fs_SE, s_nc$Fh_DK, s_nc$Fh_PL, s_nc$Fh_SE, s_nc$Fc_DK, s_nc$Fc_PL, s_nc$Fc_SE)
      nc_pay <- c(DK = r_v2$NC_Den, PL = r_v2$NC_Pol, SE = r_v2$NC_Swe)
      fr_vec <- c(DK = r_v2$FR_Den, PL = r_v2$FR_Pol, SE = r_v2$FR_Swe)
      gc_uncon_total <- r_v2$GC_Den + r_v2$GC_Pol + r_v2$GC_Swe
    } else {
      cached <- modern_eq_cache[[paste(reg_label, sc, sep = "|")]]
      x_nc <- cached$eq$solutions$NC$x
      nc_pay <- cached$eq$payoffs$NC
      fr_vec <- cached$st$FR
      gc_uncon_total <- cached$st$GC_Total
    }
    ssb_nc <- simulate_biomass(x_nc, Td = sp$Tdif, Sd = sp$Sdif)
    ser_nc <- compute_fleet_series(ssb_nc, x_nc, price_override = p_ovr, cost_mult = cm_ovr)
    nc_pl_se_pel_kt <- mean((ser_nc$PL$Ls + ser_nc$PL$Lh + ser_nc$SE$Ls + ser_nc$SE$Lh)[-1]) / 1e6

    # Evaluate constrained grand-coalition worth against unconstrained unilateral outsider payoffs FR_n:
    # this directly tests whether a corridor-restricted treaty still deters unconstrained free-riding.
    res <- solve_bounded_rs_gc(eta, sp$Tdif, sp$Sdif, p_ovr, cm_ovr)
    surplus <- res$total - sum(nc_pay)
    eff_loss_pct <- 100 * (gc_uncon_total - res$total) / gc_uncon_total
    pfg_slack <- res$total - sum(fr_vec)
    nbs_alloc <- nc_pay + surplus / 3
    pfg_alloc <- if (pfg_slack > 0) fr_vec + pfg_slack / 3 else nbs_alloc
    max_outflow <- -min(pfg_alloc - res$pay) / 1e6
    ir_viol_count <- sum(res$pay < nc_pay - 1e-3)
    ret_pct <- if (nc_pl_se_pel_kt > 0) 100 * (res$pl_pel_kt + res$se_pel_kt) / nc_pl_se_pel_kt else 0

    data.frame(
      Price_Regime = reg_label,
      Scenario = sc,
      Swap_Flex_eta = eta,
      Rule_Label = ifelse(eta == 0, "Strict Relative Stability (eta=0)", ifelse(eta == 1, "Unconstrained GC (eta=1)", sprintf("Bounded Swaps (eta=%.2f)", eta))),
      GC_Total_MEUR = res$total / 1e6,
      Surplus_MEUR = surplus / 1e6,
      Eff_Loss_vs_Uncon_Pct = eff_loss_pct,
      IR_Violations = ir_viol_count,
      PFG_Slack_MEUR = pfg_slack / 1e6,
      Max_Country_Outflow_MEUR = max_outflow,
      DK_Pay_MEUR = res$pay[["DK"]] / 1e6,
      PL_Pay_MEUR = res$pay[["PL"]] / 1e6,
      SE_Pay_MEUR = res$pay[["SE"]] / 1e6,
      PL_Pelagic_Catch_kt = res$pl_pel_kt,
      SE_Pelagic_Catch_kt = res$se_pel_kt,
      PL_SE_Pelagic_Retained_Pct = ret_pct,
      stringsAsFactors = FALSE
    )
  }, mc.cores = n_cores)

  stopifnot(length(front_res) == nrow(front_grid), !any(vapply(front_res, inherits, logical(1), "try-error")))
  front_df <- bind_rows(front_res) %>% arrange(Price_Regime, Scenario, Swap_Flex_eta)
  write.csv(front_df, "Results/RelativeStability_Frontier.csv", row.names = FALSE)
}

# 3. Supplementary Proportional Quota-Swap & Cost/Price-Band Sweep (Historical Climate BS)
cat("Running proportional vs additive quota-swap and cost/price-band sensitivity sweep...\n")
sweep_tasks <- list()
for (reg_l in c("Classic (Nieminen 2016, 2012 EUR)", "Baltic-calibrated dockside (2020-2024, 2012 EUR, 1.20x cost)")) {
  for (cmode in c("additive", "proportional")) {
    for (eta_v in c(0.00, 0.25, 0.50, 0.75, 1.00)) {
      sweep_tasks[[length(sweep_tasks) + 1]] <- list(
        Panel = "Quota_Swap_Corridor", Reg = reg_l, Mode = cmode, Eta = eta_v, Cost_Mult = if (grepl("1.20x", reg_l)) 1.20 else 1.00, DK_Shift = 0.0
      )
    }
  }
}
for (reg_l in c("Baltic-calibrated dockside (2020-2024, 2012 EUR, 1.20x cost)", "Matched all-use (2020-2021, 2012 EUR)")) {
  for (cm_v in c(1.00, 1.20, 1.50, 2.00)) {
    sweep_tasks[[length(sweep_tasks) + 1]] <- list(
      Panel = "Cost_Multiplier_Sweep", Reg = reg_l, Mode = "Unconstrained", Eta = 1.0, Cost_Mult = cm_v, DK_Shift = 0.0
    )
  }
}
for (dks in c(-0.30, -0.15, 0.00, 0.15, 0.30)) {
  sweep_tasks[[length(sweep_tasks) + 1]] <- list(
    Panel = "DK_Pelagic_Price_Band", Reg = "Unmatched recent stress test (2023-2025 / DK 2020-2021, 2012 EUR)", Mode = "Unconstrained", Eta = 1.0, Cost_Mult = 1.00, DK_Shift = dks
  )
}

sweep_rows <- parallel::mclapply(seq_along(sweep_tasks), function(idx) {
  set.seed(6000L + idx)
  tk <- sweep_tasks[[idx]]
  sp <- SCENARIO_PARAMS[["BS"]]
  is_cl <- (tk$Reg == "Classic (Nieminen 2016, 2012 EUR)")
  p_ovr <- if (is_cl) NULL else regimes_cfg[[tk$Reg]]$pr
  if (tk$DK_Shift != 0.0) {
    p_ovr$sprat[["DK"]] <- p_ovr$sprat[["DK"]] * (1 + tk$DK_Shift)
    p_ovr$herring[["DK"]] <- p_ovr$herring[["DK"]] * (1 + tk$DK_Shift)
  }
  cm_ovr <- c(DK = tk$Cost_Mult, PL = tk$Cost_Mult, SE = tk$Cost_Mult)

  if (tk$Panel == "Quota_Swap_Corridor") {
    if (is_cl) {
      r_v2 <- stab_v2[stab_v2$Scenario == "BS", ]
      nc_pay <- c(DK = r_v2$NC_Den, PL = r_v2$NC_Pol, SE = r_v2$NC_Swe)
      fr_vec <- c(DK = r_v2$FR_Den, PL = r_v2$FR_Pol, SE = r_v2$FR_Swe)
      gc_uncon <- r_v2$GC_Den + r_v2$GC_Pol + r_v2$GC_Swe
    } else {
      cch <- modern_eq_cache[[paste(tk$Reg, "BS", sep = "|")]]
      nc_pay <- cch$eq$payoffs$NC
      fr_vec <- cch$st$FR
      gc_uncon <- cch$st$GC_Total
    }
    if (tk$Mode == "additive" && exists("front_df")) {
      fr_row <- front_df[front_df$Price_Regime == tk$Reg & front_df$Scenario == "BS" & abs(front_df$Swap_Flex_eta - tk$Eta) < 1e-6, ]
      stopifnot(nrow(fr_row) == 1)
      res <- list(total = fr_row$GC_Total_MEUR * 1e6, pl_pel_kt = fr_row$PL_Pelagic_Catch_kt, se_pel_kt = fr_row$SE_Pelagic_Catch_kt)
      pfg_slack <- fr_row$PFG_Slack_MEUR * 1e6
      surplus <- fr_row$Surplus_MEUR * 1e6
      eff_loss <- fr_row$Eff_Loss_vs_Uncon_Pct
      ir_viol <- fr_row$IR_Violations
      dk_req_tr <- if (pfg_slack > 0) (fr_vec[["DK"]] + pfg_slack / 3 - fr_row$DK_Pay_MEUR * 1e6) / 1e6 else NA_real_
      rel_pct <- 100 * pfg_slack / res$total
      core_ok <- (pfg_slack >= -1e-3)
    } else {
      res <- solve_bounded_rs_gc(tk$Eta, sp$Tdif, sp$Sdif, p_ovr, cm_ovr, corridor_mode = tk$Mode)
      pfg_slack <- res$total - sum(fr_vec)
      surplus <- res$total - sum(nc_pay)
      eff_loss <- 100 * (gc_uncon - res$total) / gc_uncon
      ir_viol <- sum(res$pay < nc_pay - 1e-3)
      dk_req_tr <- if (pfg_slack > 0) (fr_vec[["DK"]] + pfg_slack / 3 - res$pay[["DK"]]) / 1e6 else NA_real_
      rel_pct <- 100 * pfg_slack / res$total
      core_ok <- (pfg_slack >= -1e-3)
    }
  } else {
    warm_k <- if (tk$Reg %in% c("Baltic-calibrated dockside (2020-2024, 2012 EUR, 1.20x cost)", "Matched all-use (2020-2021, 2012 EUR)")) paste(tk$Reg, "BS", sep = "|") else "Unmatched recent stress test (2023-2025 / DK 2020-2021, 2012 EUR)|BS"
    use_exact_cache <- (
      (tk$Panel == "Cost_Multiplier_Sweep" && tk$Reg == "Baltic-calibrated dockside (2020-2024, 2012 EUR, 1.20x cost)" && abs(tk$Cost_Mult - 1.20) < 1e-6) ||
      (tk$Panel == "Cost_Multiplier_Sweep" && tk$Reg == "Matched all-use (2020-2021, 2012 EUR)" && abs(tk$Cost_Mult - 1.00) < 1e-6) ||
      (tk$Panel == "DK_Pelagic_Price_Band" && abs(tk$DK_Shift) < 1e-6)
    )
    if (use_exact_cache && !is.null(modern_eq_cache[[warm_k]])) {
      eq <- modern_eq_cache[[warm_k]]$eq
      st <- modern_eq_cache[[warm_k]]$st
    } else {
      warm_s <- modern_eq_cache[[warm_k]]$eq$solutions
      eq <- solve_regime_equilibria(
        Td = sp$Tdif, Sd = sp$Sdif, price_override = p_ovr, cost_mult = cm_ovr,
        fp_tol = 8e-5, fp_max_iter = 70, verify_nash = FALSE, fast_grid = TRUE, warm_sols = warm_s
      )
      st <- summarize_pfg_stability(eq$payoffs)
    }
    res <- list(total = st$GC_Total, pl_pel_kt = NA_real_, se_pel_kt = NA_real_)
    surplus <- st$Surplus
    pfg_slack <- st$PFG_Slack
    eff_loss <- 0.0
    ir_viol <- sum(eq$payoffs$GC < eq$payoffs$NC - 1e-3)
    dk_req_tr <- st$Exact_Nuc_Tr[["DK"]] / 1e6
    rel_pct <- st$Rel_PFG_Margin_Pct
    core_ok <- st$Delta_Core_NonEmpty
  }

  data.frame(
    Panel = tk$Panel,
    Price_Regime = tk$Reg,
    Corridor_Mode = tk$Mode,
    Swap_Flex_eta = tk$Eta,
    Cost_Multiplier = tk$Cost_Mult,
    DK_Pelagic_Price_Shift = tk$DK_Shift,
    GC_Total_MEUR = res$total / 1e6,
    Surplus_MEUR = surplus / 1e6,
    Eff_Loss_Pct = eff_loss,
    IR_Violations = ir_viol,
    PFG_Slack_MEUR = pfg_slack / 1e6,
    Rel_PFG_Margin_Pct = rel_pct,
    Exact_Nuc_DK_Tr_MEUR = dk_req_tr,
    PL_SE_Pelagic_Catch_kt = ifelse(is.na(res$pl_pel_kt), NA_real_, res$pl_pel_kt + res$se_pel_kt),
    Core_NonEmpty = core_ok,
    stringsAsFactors = FALSE
  )
}, mc.cores = n_cores)
stopifnot(length(sweep_rows) == length(sweep_tasks), !any(vapply(sweep_rows, inherits, logical(1), "try-error")))
write.csv(bind_rows(sweep_rows), "Results/QuotaSwap_and_CostPrice_Sweep.csv", row.names = FALSE)
cat("Completed Pillar 1: Constant-2012-euro Modern Prices, Cod Moratorium, & Quota-Swap/Cost-Price Sweep.\n")

#!/usr/bin/env Rscript
# 11_OECD_Subsidies_and_Fiscal_Feasibility.R
# Annually balanced transfer schedules, Proposition 2 horizon curves, and OECD subsidy analysis:
#   1. Computes exact annually balanced transfer schedules (sum_n T_{n,t} = 0 for all t):
#        (a) Front-loaded 15-year annually balanced schedule (T_{n,t} = T_n^(15) for t=0..14, 0 thereafter),
#            guaranteeing discounted free-rider stability under heterogeneous national discount rates;
#        (b) Full-horizon 81-year treaty escrow flow at common 3.5% rate;
#        (c) Continuous K = 1..81 duration curves for Proposition 2.
#      Benchmarks all flows (in constant 2012 real EUR) against HICP-deflated OECD FSE budgets
#      for Denmark, Poland, and Sweden.
#   2. Evaluates both empirical Baltic-attributed OECD cost-reducing subsidy ratios (derived from
#      country-specific OECD Cap_CostReducing / Baltic operating costs) and stylized uniform
#      15% and 30% operating-cost sensitivity benchmarks.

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

oecd <- read.csv("Data/oecd_fse_baltic_summary.csv", stringsAsFactors = FALSE)
sols_v2 <- read.csv("Results/Coalition_Solutions.csv", stringsAsFactors = FALSE)
payoffs_v2 <- read.csv("Results/Coalition_Payoffs.csv", stringsAsFactors = FALSE)

# Deflate nominal OECD FSE annual budgets to constant 2012 euros via Eurostat Euro-area HICP (2012 = 98.06,
# consistent with Code/00_Prepare_Matched_Prices.py):
#   DK (2015-2020): mean(100.00, 100.23, 101.78, 103.90, 105.40, 105.80) = 102.8517 -> / 98.06 = 1.0489
#   PL & SE (2015-2022): mean(..., 108.80, 118.80) = 105.5888 -> / 98.06 = 1.0768
oecd_defl <- c(DK = 1.0489, PL = 1.0768, SE = 1.0768)
fse_tot_nom <- setNames(oecd$Total_FSE_MEUR_yr, oecd$Country)[c("DK", "PL", "SE")]
fse_cap_nom <- setNames(oecd$Cap_CostReducing_MEUR_yr, oecd$Country)[c("DK", "PL", "SE")]
fse_tot_real2012 <- fse_tot_nom / oecd_defl
fse_cap_real2012 <- fse_cap_nom / oecd_defl

# Compute baseline NC annual operating cost (EUR M/yr, 2012 EUR) and Baltic catch-value share attribution
t_max <- 80
pv_factor <- function(r, n_yrs) sum(1 / (1 + r)^(0:(n_yrs - 1)))
r_bs_nc <- sols_v2[sols_v2$Scenario == "BS" & sols_v2$Structure == "NC", ]
X_bs_nc <- c(r_bs_nc$Fs_DK, r_bs_nc$Fs_PL, r_bs_nc$Fs_SE, r_bs_nc$Fh_DK, r_bs_nc$Fh_PL, r_bs_nc$Fh_SE, r_bs_nc$Fc_DK, r_bs_nc$Fc_PL, r_bs_nc$Fc_SE)
ssb_bs_nc <- simulate_biomass(X_bs_nc, Td = 0, Sd = 0, t_max = t_max)
ser_bs_nc <- compute_fleet_series(ssb_bs_nc, X_bs_nc, t_max = t_max)

ann_cost_meur <- sapply(c("DK", "PL", "SE"), function(cc) {
  s_cc <- ser_bs_nc[[cc]]
  rev_npv <- sum((s_cc$Ls * ECON_PRICES$sprat[[cc]] + s_cc$Lh * ECON_PRICES$herring[[cc]] + s_cc$Lc * ECON_PRICES$cod[[cc]]) / (1 + ECON_DISCOUNT[[cc]])^(0:t_max))
  cost_npv <- rev_npv - s_cc$total_npv
  (cost_npv / pv_factor(ECON_DISCOUNT[[cc]], t_max + 1)) / 1e6
})

# Empirical Eurostat fish_ca_atl27 Baltic Sea (SD 22-32: 27.3.b-d) share of total Area 27 catches (2015-2024 mean):
# Read directly from Data/eurostat_baltic_area27_shares_2015_2024.csv (DK = 8.46%, PL = 81.81%, SE = 60.27%).
baltic_sh_df <- read.csv("Data/eurostat_baltic_area27_shares_2015_2024.csv", stringsAsFactors = FALSE)
baltic_attr_weight <- setNames(baltic_sh_df$Baltic_SD22_32_Share, baltic_sh_df$Country)[c("DK", "PL", "SE")]
stopifnot(length(baltic_attr_weight) == 3, all(is.finite(baltic_attr_weight)), all(baltic_attr_weight > 0))
raw_sub_ratio <- (baltic_attr_weight * fse_cap_real2012) / pmax(1, ann_cost_meur)
emp_sub_ratio <- setNames(pmin(0.45, raw_sub_ratio), c("DK", "PL", "SE"))
cat("Eurostat SD 22-32 Baltic catch shares:",
    paste(names(baltic_attr_weight), sprintf("%.2f%%", 100 * baltic_attr_weight), collapse = ", "), "\n")
cat("Uncapped Baltic-attributed OECD cost-subsidy ratios:",
    paste(names(raw_sub_ratio), sprintf("%.1f%%", 100 * raw_sub_ratio), collapse = ", "), "\n")
cat("Applied (capped <=45%) Baltic-attributed OECD cost-subsidy ratios:",
    paste(names(emp_sub_ratio), sprintf("%.1f%%", 100 * emp_sub_ratio), collapse = ", "), "\n")

# Build Proposition 2 fiscal feasibility and subsidy distortion row (Eq. (10), Eq. (11), Eqs. (A.3)-(A.4)).
# Note: PFG_DK_Tr_MEUR stores the exact nucleolus transfer st$Exact_Nuc_Tr[["DK"]] / 1e6 (identical to
# egalitarian core sharing on all positive-core rows here, and equal to the unique pre-nucleolus reference
# transfer on empty-core rows where the imputation set is empty).
build_fiscal_row <- function(analysis_label, regime_label, sc, payoffs_list, st, max_dev_meur = 0.0) {
  cb <- compute_cash_balanced_transfers(
    gc_vec = payoffs_list$GC,
    fr_vec = st$FR,
    v_2p = st$V_2P,
    nuc_tr = st$Exact_Nuc_Tr,
    discounts = ECON_DISCOUNT,
    t_max = t_max,
    front_years = 15
  )
  # Front-loaded 15-year exact zero-sum cash-balanced annual flows (EUR M/yr)
  f_dk <- cb$front_flows[["DK"]] / 1e6
  f_pl <- cb$front_flows[["PL"]] / 1e6
  f_se <- cb$front_flows[["SE"]] / 1e6
  stopifnot(abs(f_dk + f_pl + f_se) < 1e-6)

  # 81-year common-rate escrow zero-sum cash-balanced annual flows (EUR M/yr)
  e_dk <- cb$escrow_flows[["DK"]] / 1e6
  e_pl <- cb$escrow_flows[["PL"]] / 1e6
  e_se <- cb$escrow_flows[["SE"]] / 1e6
  stopifnot(abs(e_dk + e_pl + e_se) < 1e-6)

  data.frame(
    Analysis = analysis_label,
    Regime = regime_label,
    Scenario = sc,
    GC_Total_MEUR = st$GC_Total / 1e6,
    Surplus_MEUR = st$Surplus / 1e6,
    PFG_Slack_MEUR = st$PFG_Slack / 1e6,
    Rel_PFG_Margin_Pct = st$Rel_PFG_Margin_Pct,
    Front15_Margin_MEUR = cb$front_margin / 1e6,
    Flat81_Slack_MEUR_yr = cb$flat_full_slack / 1e6,
    PFG_DK_Tr_MEUR = st$Exact_Nuc_Tr[["DK"]] / 1e6,
    Front15_DK_MEUR_yr = f_dk,
    Front15_PL_MEUR_yr = f_pl,
    Front15_SE_MEUR_yr = f_se,
    Escrow81_DK_MEUR_yr = e_dk,
    Escrow81_PL_MEUR_yr = e_pl,
    Escrow81_SE_MEUR_yr = e_se,
    AnnEquiv_DK_MEUR_yr = cb$ann_equiv[["DK"]] / 1e6,
    AnnEquiv_PL_MEUR_yr = cb$ann_equiv[["PL"]] / 1e6,
    AnnEquiv_SE_MEUR_yr = cb$ann_equiv[["SE"]] / 1e6,
    DK_Front15_Pct_FSE = 100 * abs(f_dk) / fse_tot_real2012[["DK"]],
    PL_Front15_Pct_FSE = 100 * abs(f_pl) / fse_tot_real2012[["PL"]],
    SE_Front15_Pct_FSE = 100 * abs(f_se) / fse_tot_real2012[["SE"]],
    DK_Escrow_Pct_FSE = 100 * abs(e_dk) / fse_tot_real2012[["DK"]],
    PL_Escrow_Pct_FSE = 100 * abs(e_pl) / fse_tot_real2012[["PL"]],
    SE_Escrow_Pct_FSE = 100 * abs(e_se) / fse_tot_real2012[["SE"]],
    PairSlack_DKPL_MEUR = st$PFG_PairSlacks[["DKPL"]] / 1e6,
    PairSlack_DKSE_MEUR = st$PFG_PairSlacks[["DKSE"]] / 1e6,
    PairSlack_PLSE_MEUR = st$PFG_PairSlacks[["PLSE"]] / 1e6,
    Delta_Core_NonEmpty = st$Delta_Core_NonEmpty,
    PFG_Is_DeltaNucleolus = st$PFG_Is_DeltaNucleolus,
    Front15_Core_Feasible = cb$front_feasible,
    K_Max_Flat_Years = cb$k_max_flat,
    Uncollat_Escrow_Min_Gap_MEUR = cb$uncollat_escrow_min_gap / 1e6,
    Max_Dev_MEUR = max_dev_meur,
    stringsAsFactors = FALSE
  )
}

# 1. Fiscal Feasibility: Historical 2012 EUR vs Baltic-Calibrated & Matched Contemporary (2012 EUR)
fiscal_rows <- list()
curve_rows <- list()
for (sc in names(SCENARIO_PARAMS)) {
  sub <- payoffs_v2[payoffs_v2$Scenario == sc, ]
  get_p <- function(s) {
    rw <- sub[sub$Structure == s, ]
    c(DK = rw$Denmark_NPV, PL = rw$Poland_NPV, SE = rw$Sweden_NPV)
  }
  pay_list <- list(NC = get_p("NC"), GC = get_p("GC"), C1 = get_p("C1"), C2 = get_p("C2"), C3 = get_p("C3"))
  st <- summarize_pfg_stability(pay_list)
  fiscal_rows[[length(fiscal_rows) + 1]] <- build_fiscal_row("Fiscal Feasibility", "Historical prices (2012 EUR)", sc, pay_list, st, 0.0)
  cv <- compute_cash_balanced_curve(pay_list$GC, st$FR, st$V_2P, discounts = ECON_DISCOUNT, t_max = 80)
  cv$Regime <- "Historical prices (2012 EUR)"
  cv$Scenario <- sc
  curve_rows[[length(curve_rows) + 1]] <- cv
}

pr_real <- read.csv("Data/eurostat_baltic_prices_matched_real2012.csv", stringsAsFactors = FALSE)
get_pr_list <- function(reg_nm) {
  sub_r <- pr_real[pr_real$Price_Regime == reg_nm, ]
  list(
    sprat = setNames(sub_r$Real2012_EUR_kg[sub_r$Species == "SPR"], sub_r$Country[sub_r$Species == "SPR"])[c("DK","PL","SE")],
    herring = setNames(sub_r$Real2012_EUR_kg[sub_r$Species == "HER"], sub_r$Country[sub_r$Species == "HER"])[c("DK","PL","SE")],
    cod = setNames(sub_r$Real2012_EUR_kg[sub_r$Species == "COD"], sub_r$Country[sub_r$Species == "COD"])[c("DK","PL","SE")]
  )
}
p_baltic <- get_pr_list("Baltic-calibrated dockside (2020-2024, 2012 EUR)")
p_matched <- get_pr_list("Matched all-use (2020-2021, 2012 EUR)")

cat("Solving Baltic-calibrated (2020-2024), Matched (2020-2021), & Subsidy Sensitivity benchmarks in parallel...\n")
# Operating-cost subsidies enter compute_fleet_series() via cost_mult = 1 - sigma_n (Eq. (11) & Eq. (A.6)):
# asymmetric subsidies on Poland (44.1%) and Sweden (37.3%) raise their outsider pelagic profitability without
# raising grand-coalition pelagic revenue (where their pelagic effort is zero), emptying the free-rider core.
sub_configs <- list(
  list(analysis = "Fiscal Feasibility", regime = "Baltic-calibrated dockside (2020-2024, 2012 EUR, 1.20x cost)", price_ovr = p_baltic, cm = c(DK=1.20, PL=1.20, SE=1.20)),
  list(analysis = "Fiscal Feasibility", regime = "Matched all-use (2020-2021, 2012 EUR)", price_ovr = p_matched, cm = c(DK=1, PL=1, SE=1)),
  list(analysis = "Baltic-attributed OECD subsidy", regime = "Historical prices (2012 EUR)", price_ovr = NULL, cm = 1 - emp_sub_ratio),
  list(analysis = "Stylized cost subsidy (15% uniform)", regime = "Historical prices (2012 EUR)", price_ovr = NULL, cm = c(DK=0.85, PL=0.85, SE=0.85)),
  list(analysis = "Stylized cost subsidy (30% uniform)", regime = "Historical prices (2012 EUR)", price_ovr = NULL, cm = c(DK=0.70, PL=0.70, SE=0.70))
)
sub_grid <- expand.grid(cfg_idx = seq_along(sub_configs), sc = names(SCENARIO_PARAMS), stringsAsFactors = FALSE)

canon_cache_path <- "Results/.canonical_modern_payoffs.rds"
canon_modern <- if (file.exists(canon_cache_path)) readRDS(canon_cache_path) else list()

sub_res <- parallel::mclapply(seq_len(nrow(sub_grid)), function(idx) {
  tryCatch({
    set.seed(6000L + idx)
    cfg <- sub_configs[[sub_grid$cfg_idx[idx]]]
    sc <- sub_grid$sc[idx]
    sp <- SCENARIO_PARAMS[[sc]]
    ckey <- paste(cfg$regime, sc, sep = "|")
    if (cfg$analysis == "Fiscal Feasibility" && !is.null(canon_modern[[ckey]])) {
      pay_use <- canon_modern[[ckey]]$payoffs
      mdev_use <- canon_modern[[ckey]]$max_dev_meur
    } else {
      eq <- solve_regime_equilibria(
        Td = sp$Tdif, Sd = sp$Sdif, price_override = cfg$price_ovr, cost_mult = cfg$cm,
        fp_damping = 0.4, fp_max_iter = 350, verify_nash = TRUE
      )
      stopifnot(eq$all_converged, eq$max_dev_meur < 0.05)
      pay_use <- eq$payoffs
      mdev_use <- eq$max_dev_meur
    }
    st <- summarize_pfg_stability(pay_use)
    rw <- build_fiscal_row(cfg$analysis, cfg$regime, sc, pay_use, st, mdev_use)
    cv <- if (cfg$analysis == "Fiscal Feasibility") {
      c_df <- compute_cash_balanced_curve(pay_use$GC, st$FR, st$V_2P, discounts = ECON_DISCOUNT, t_max = 80)
      c_df$Regime <- cfg$regime
      c_df$Scenario <- sc
      c_df
    } else NULL
    list(row = rw, curve = cv)
  }, error = function(e) {
    stop(sprintf("Worker idx=%d (cfg=%d, sc=%s) failed: %s", idx, sub_grid$cfg_idx[idx], sub_grid$sc[idx], conditionMessage(e)))
  })
}, mc.cores = n_cores)

errs <- vapply(sub_res, inherits, logical(1), "try-error")
if (any(errs)) {
  for (i in which(errs)) cat("ERROR:", attr(sub_res[[i]], "condition")$message, "\n")
  stop("One or more workers failed in 11_OECD_Subsidies_and_Fiscal_Feasibility.R")
}

oecd_all <- bind_rows(c(fiscal_rows, lapply(sub_res, `[[`, "row")))
write.csv(oecd_all, "Results/OECD_Fiscal_and_Subsidy_Distortion.csv", row.names = FALSE)
curves_all <- bind_rows(c(curve_rows, Filter(Negate(is.null), lapply(sub_res, `[[`, "curve"))))
write.csv(curves_all, "Results/Cash_Balanced_Horizon_Curves.csv", row.names = FALSE)
cat("Completed Pillar 4: Cash-Balanced Annual Transfers, Proposition 2 K-Horizon Curves & OECD Subsidy Analysis.\n")

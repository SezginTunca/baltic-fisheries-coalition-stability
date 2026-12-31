#!/usr/bin/env Rscript
# 02_Bargaining_and_Stability.R
# Implements Stage 4 cooperative allocation and coalition-stability diagnostics (Eqs. (7)-(9),
# Proposition 1, and Appendix A Eq. (A.1)) on the baseline payoffs from Results/Coalition_Payoffs.csv:
#   1. Standalone individual rationality (gamma-core) and bilateral coalition worths v({j,k})
#   2. Symmetric Nash bargaining (NBS) and gamma-/delta-Shapley allocations (Eq. (7))
#   3. Bondareva-Shapley delta-core checks (Eq. (8)) and egalitarian core transfers (Eq. (9))
#   4. Proposition 1(i) exact nucleolus coincidence test (min pairwise margin >= S_PFG / 3, Eq. (A.1))

get_script_path <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) return(normalizePath(sub("^--file=", "", file_arg[1])))
  if (!is.null(sys.frame(1)$ofile)) return(normalizePath(sys.frame(1)$ofile))
  NULL
}

script_path <- get_script_path()
if (!is.null(script_path)) {
  project_dir <- normalizePath(file.path(dirname(script_path), ".."))
  setwd(project_dir)
}

suppressPackageStartupMessages(library(dplyr))

payoffs <- read.csv("Results/Coalition_Payoffs.csv", check.names = FALSE)
results_detailed <- data.frame()

check_gamma_core <- function(x_den, x_pol, x_swe, v1, v2, v3, v12, v13, v23, tol = 1e-3) {
  (x_den >= v1 - tol) && (x_pol >= v2 - tol) && (x_swe >= v3 - tol) &&
    (x_den + x_pol >= v12 - tol) && (x_den + x_swe >= v13 - tol) && (x_pol + x_swe >= v23 - tol)
}

check_delta_core <- function(x_den, x_pol, x_swe, fr1, fr2, fr3, v12, v13, v23, tol = 1e-3) {
  (x_den >= fr1 - tol) && (x_pol >= fr2 - tol) && (x_swe >= fr3 - tol) &&
    (x_den + x_pol >= v12 - tol) && (x_den + x_swe >= v13 - tol) && (x_pol + x_swe >= v23 - tol)
}

for (s in unique(payoffs$Scenario)) {
  p_s <- payoffs %>% filter(Scenario == s)
  nc <- p_s %>% filter(Structure == "NC")
  gc <- p_s %>% filter(Structure == "GC")
  c1 <- p_s %>% filter(Structure == "C1") # DK+PL / SE
  c2 <- p_s %>% filter(Structure == "C2") # DK+SE / PL
  c3 <- p_s %>% filter(Structure == "C3") # PL+SE / DK

  coop_surplus <- gc$Total_NPV - nc$Total_NPV
  ir_base_den <- gc$Denmark_NPV >= nc$Denmark_NPV
  ir_base_pol <- gc$Poland_NPV >= nc$Poland_NPV
  ir_base_swe <- gc$Sweden_NPV >= nc$Sweden_NPV

  # Symmetric Nash bargaining (NC threat point)
  if (coop_surplus > 0) {
    nbs_den <- nc$Denmark_NPV + coop_surplus / 3
    nbs_pol <- nc$Poland_NPV + coop_surplus / 3
    nbs_swe <- nc$Sweden_NPV + coop_surplus / 3
  } else {
    nbs_den <- nc$Denmark_NPV
    nbs_pol <- nc$Poland_NPV
    nbs_swe <- nc$Sweden_NPV
  }

  # Characteristic values (gamma-CF using NC singletons and 2-player coalitions from C1-C3)
  v_1 <- nc$Denmark_NPV; v_2 <- nc$Poland_NPV; v_3 <- nc$Sweden_NPV
  v_12 <- c1$Denmark_NPV + c1$Poland_NPV
  v_13 <- c2$Denmark_NPV + c2$Sweden_NPV
  v_23 <- c3$Poland_NPV + c3$Sweden_NPV
  v_123 <- gc$Total_NPV

  # Three-player Shapley weights |S|!(3 - |S| - 1)!/6 yield (2/6, 1/6, 1/6, 2/6) across empty,
  # singleton, and bilateral coalitions (Eq. (7)).
  shap_den <- (1 / 6) * (2 * v_1 + (v_12 - v_2) + (v_13 - v_3) + 2 * (v_123 - v_23))
  shap_pol <- (1 / 6) * (2 * v_2 + (v_12 - v_1) + (v_23 - v_3) + 2 * (v_123 - v_13))
  shap_swe <- (1 / 6) * (2 * v_3 + (v_13 - v_1) + (v_23 - v_2) + 2 * (v_123 - v_12))
  stopifnot(abs((shap_den + shap_pol + shap_swe) - v_123) < 1e-3)

  # Partition-function outsider free-rider payoffs (delta-core / internal stability)
  fr_den <- c3$Denmark_NPV
  fr_pol <- c2$Poland_NPV
  fr_swe <- c1$Sweden_NPV
  pfg_slack <- v_123 - (fr_den + fr_pol + fr_swe)

  # delta-Shapley value (using v^delta({n}) = FR_n and v({i,j}))
  dshap_den <- (1 / 6) * (2 * fr_den + (v_12 - fr_pol) + (v_13 - fr_swe) + 2 * (v_123 - v_23))
  dshap_pol <- (1 / 6) * (2 * fr_pol + (v_12 - fr_den) + (v_23 - fr_swe) + 2 * (v_123 - v_13))
  dshap_swe <- (1 / 6) * (2 * fr_swe + (v_13 - fr_den) + (v_23 - fr_pol) + 2 * (v_123 - v_12))
  stopifnot(abs((dshap_den + dshap_pol + dshap_swe) - v_123) < 1e-3)

  if (pfg_slack > 0) {
    pfg_den <- fr_den + pfg_slack / 3
    pfg_pol <- fr_pol + pfg_slack / 3
    pfg_swe <- fr_swe + pfg_slack / 3
  } else {
    pfg_den <- nbs_den; pfg_pol <- nbs_pol; pfg_swe <- nbs_swe
  }
  stopifnot(abs((pfg_den + pfg_pol + pfg_swe) - v_123) < 1e-3)

  # Exact Bondareva-Shapley delta-core inequalities (Eq. (8)): positive singleton surplus S_PFG,
  # all three pair-plus-outsider bounds v(N) >= v({j,k}) + FR_m, and balancedness 2v(N) >= sum v({j,k}).
  bs_pair_dkpl <- v_123 - (v_12 + fr_swe)
  bs_pair_dkse <- v_123 - (v_13 + fr_pol)
  bs_pair_plse <- v_123 - (v_23 + fr_den)
  bs_bal_2vn <- 2 * v_123 - (v_12 + v_13 + v_23)
  delta_core_nonempty <- (pfg_slack >= 0) && (bs_pair_dkpl >= 0) && (bs_pair_dkse >= 0) && (bs_pair_plse >= 0) && (bs_bal_2vn >= 0)

  # Proposition 1(i) & Eq. (A.1): x^PFG coincides with the exact three-player nucleolus whenever every
  # bilateral coalition slack meets or exceeds the singleton slack cutoff S_PFG / 3.
  pfg_ps_dkpl <- (pfg_den + pfg_pol) - v_12
  pfg_ps_dkse <- (pfg_den + pfg_swe) - v_13
  pfg_ps_plse <- (pfg_pol + pfg_swe) - v_23
  pfg_is_nucleolus <- (pfg_slack > 0) && (min(pfg_ps_dkpl, pfg_ps_dkse, pfg_ps_plse) >= (pfg_slack / 3 - 1e-3))

  res_row <- data.frame(
    Scenario = s,
    Coop_Surplus = coop_surplus,
    NC_Den = nc$Denmark_NPV, NC_Pol = nc$Poland_NPV, NC_Swe = nc$Sweden_NPV,
    GC_Den = gc$Denmark_NPV, GC_Pol = gc$Poland_NPV, GC_Swe = gc$Sweden_NPV,
    V_DKPL = v_12, V_DKSE = v_13, V_PLSE = v_23,
    IR_Base_Den = ir_base_den, IR_Base_Pol = ir_base_pol, IR_Base_Swe = ir_base_swe,
    NBS_Alloc_Den = nbs_den, NBS_Alloc_Pol = nbs_pol, NBS_Alloc_Swe = nbs_swe,
    Shapley_Alloc_Den = shap_den, Shapley_Alloc_Pol = shap_pol, Shapley_Alloc_Swe = shap_swe,
    DeltaShapley_Alloc_Den = dshap_den, DeltaShapley_Alloc_Pol = dshap_pol, DeltaShapley_Alloc_Swe = dshap_swe,
    NBS_Transfer_Den = nbs_den - gc$Denmark_NPV,
    NBS_Transfer_Pol = nbs_pol - gc$Poland_NPV,
    NBS_Transfer_Swe = nbs_swe - gc$Sweden_NPV,
    Shapley_Transfer_Den = shap_den - gc$Denmark_NPV,
    Shapley_Transfer_Pol = shap_pol - gc$Poland_NPV,
    Shapley_Transfer_Swe = shap_swe - gc$Sweden_NPV,
    DeltaShapley_Transfer_Den = dshap_den - gc$Denmark_NPV,
    DeltaShapley_Transfer_Pol = dshap_pol - gc$Poland_NPV,
    DeltaShapley_Transfer_Swe = dshap_swe - gc$Sweden_NPV,
    FR_Den = fr_den, FR_Pol = fr_pol, FR_Swe = fr_swe,
    PFG_Core_Slack = pfg_slack,
    PFG_Alloc_Den = pfg_den, PFG_Alloc_Pol = pfg_pol, PFG_Alloc_Swe = pfg_swe,
    PFG_Transfer_Den = pfg_den - gc$Denmark_NPV,
    PFG_Transfer_Pol = pfg_pol - gc$Poland_NPV,
    PFG_Transfer_Swe = pfg_swe - gc$Sweden_NPV,
    NBS_FR_Stable = (nbs_den >= fr_den) && (nbs_pol >= fr_pol) && (nbs_swe >= fr_swe),
    Shapley_FR_Stable = (shap_den >= fr_den) && (shap_pol >= fr_pol) && (shap_swe >= fr_swe),
    DeltaShapley_FR_Stable = (dshap_den >= fr_den) && (dshap_pol >= fr_pol) && (dshap_swe >= fr_swe),
    PFG_FR_Stable = (pfg_den >= fr_den) && (pfg_pol >= fr_pol) && (pfg_swe >= fr_swe),
    BS_Pair_DKPL = bs_pair_dkpl, BS_Pair_DKSE = bs_pair_dkse, BS_Pair_PLSE = bs_pair_plse,
    BS_Balanced_2vN = bs_bal_2vn,
    Delta_Core_NonEmpty = delta_core_nonempty,
    NBS_GammaCore = check_gamma_core(nbs_den, nbs_pol, nbs_swe, v_1, v_2, v_3, v_12, v_13, v_23),
    Shapley_GammaCore = check_gamma_core(shap_den, shap_pol, shap_swe, v_1, v_2, v_3, v_12, v_13, v_23),
    DeltaShapley_GammaCore = check_gamma_core(dshap_den, dshap_pol, dshap_swe, v_1, v_2, v_3, v_12, v_13, v_23),
    PFG_GammaCore = check_gamma_core(pfg_den, pfg_pol, pfg_swe, v_1, v_2, v_3, v_12, v_13, v_23),
    NBS_DeltaCore = check_delta_core(nbs_den, nbs_pol, nbs_swe, fr_den, fr_pol, fr_swe, v_12, v_13, v_23),
    Shapley_DeltaCore = check_delta_core(shap_den, shap_pol, shap_swe, fr_den, fr_pol, fr_swe, v_12, v_13, v_23),
    DeltaShapley_DeltaCore = check_delta_core(dshap_den, dshap_pol, dshap_swe, fr_den, fr_pol, fr_swe, v_12, v_13, v_23),
    PFG_DeltaCore = check_delta_core(pfg_den, pfg_pol, pfg_swe, fr_den, fr_pol, fr_swe, v_12, v_13, v_23),
    PFG_PairSlack_DKPL = pfg_ps_dkpl,
    PFG_PairSlack_DKSE = pfg_ps_dkse,
    PFG_PairSlack_PLSE = pfg_ps_plse,
    PFG_Is_DeltaNucleolus = pfg_is_nucleolus,
    stringsAsFactors = FALSE
  )
  results_detailed <- bind_rows(results_detailed, res_row)
}

write.csv(results_detailed, "Results/Stability_Diagnostics.csv", row.names = FALSE)
cat("Stability analysis completed. Results saved to Results/Stability_Diagnostics.csv\n")

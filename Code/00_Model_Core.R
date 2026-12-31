# 00_Model_Core.R
# Single source of truth for the Baltic Sea multispecies bioeconomic model (Eqs. (1)-(6), (B.1)-(B.5)).
# Every baseline, sensitivity, policy, climate, and validation script sources this file so stock dynamics,
# fleet revenues, harvesting expenditures, and discounting follow identical units and indexing:
#   - Physical stocks: dimensionless normalized MAR(1) indices x_{i,t} scaled to kg via kappa_i (Eq. (B.5))
#   - Monetary flows: constant 2012 euros (EUR) discounted over t = 0..t_max (81 periods in stationary games)
#   - Fishing effort: annual fishing mortalities F_{i,n} in [0, 1] (year^-1), ordered (Fs_DK..SE, Fh_DK..SE, Fc_DK..SE)

# Coupled BALMAR MAR(1) community coefficients from Lindegren et al. (2009) and Tunca et al. (2019).
# Rows follow (sprat, herring, cod): diagonal terms capture persistence, off-diagonals capture
# predation and competition (e.g., cod predation a_{sc} = -0.0673 and a_{hc} = -0.1038; herring prey
# support for cod a_{ch} = +0.2087). Matrix B maps pooled mortalities and hydrography (T, P, S) to stocks.
BALMAR_PAR <- c(
  0.89833095, 0.01141601, -0.06728028,
  -0.09111915, 0.87418908, -0.10378880,
  -0.04880541, 0.20869663, 0.63461320,
  -0.8441546, -0.3435755, -0.961477,
  0.08465319, 0.1520546, 0.1043749
)

BALMAR_A <- matrix(BALMAR_PAR[1:9], nrow = 3, ncol = 3, byrow = TRUE)   # Eq. (B.1): 3x3 interaction matrix
BALMAR_B <- matrix(0, nrow = 3, ncol = 6)                                # Eq. (B.2): 3x6 harvest & climate forcing
BALMAR_B[c(1, 5, 9, 10, 14, 18)] <- BALMAR_PAR[10:15]                    # R column-major: (1,1),(2,2),(3,3),(1,4),(2,5),(3,6)
BALMAR_Q <- sqrt(matrix(c(0.1071124, 0, 0, 0, 0.01448456, 0, 0, 0, 0.04295247), 3, 3, byrow = TRUE)) # Eq. (B.3)
BALMAR_KAPPA <- c(465395.9834, 406165.401, 208287.0018) * 1000           # Eq. (B.5): tonnes -> kg per normalized unit
BALMAR_UMEAN <- c(0.2781214, 0.2751607, 0.910525, 5.974482, 3.964481, 9.632619) # 1975-2010 historical forcing mean
BALMAR_NZERO <- c(1.788666, 2.259261, 1.489808)                          # Baseline normalized SSB0 (832.4, 917.6, 310.3 kt)

# Baseline economic calibration in constant 2012 euros (Manuscript Table 1; Nieminen et al., 2016).
# Denmark pairs higher herring prices with the lowest real discount rate (3.5% vs 5.3% PL and 4.1% SE),
# which drives pelagic specialization under unconstrained joint optimization.
ECON_PRICES <- list(
  sprat = c(DK = 0.25, PL = 0.19, SE = 0.25),   # EUR/kg
  herring = c(DK = 0.25, PL = 0.19, SE = 0.19), # EUR/kg
  cod = c(DK = 1.81, PL = 0.95, SE = 1.47)      # EUR/kg
)
ECON_DISCOUNT <- c(DK = 0.035, PL = 0.053, SE = 0.041) # Annual real discount rates delta_n
ECON_COD_COST <- c(DK = 4.86, PL = 3.45, SE = 5.64)    # Demersal cost c_{c,n} (EUR/kg)
ECON_CE <- 3524                                        # Herring daily pelagic operating cost c_e (EUR/day)
ECON_CT <- 703                                         # Sprat daily pelagic operating cost c_t (EUR/day)
ECON_QE <- 0.00004338                                  # Herring catchability q_e (year^-1 / day); b = c_e/q_e
ECON_QT <- 0.0000047115                                # Sprat catchability q_t (year^-1 / day); a = c_t/q_t

SCENARIO_PARAMS <- list(
  BS = list(Tdif = 0, Sdif = 0, label = "Base (BS)"),
  S1 = list(Tdif = -2, Sdif = 1, label = "Low T / High S (S1)"),
  S2 = list(Tdif = 2, Sdif = -1, label = "High T / Low S (S2)")
)

# Simulate spawning-stock biomass trajectories (kg, 3 x (t_max + 1)) via Eqs. (1)-(3) and (B.4).
# Under constant stationary climates (Td, Sd fixed), salinity S_t is time-invariant so all pscal_mode
# options yield identical Pseudocalanus forcing; transient CMIP6 runs explicitly pass pscal_mode = "lag2"
# to enforce causal two-year lagged salinity P_t = -0.4700 + 0.4604 * S_{t-2} without circular wrapping.
# Historical equilibrium runs apply u_0 = BALMAR_UMEAN on the initial transition t = 0 -> 1 (SI Section S1),
# whereas post-collapse, cod-moratorium, and decadal continuation runs pass u0_mode = "endogenous".
simulate_biomass <- function(X, Td = 0, Sd = 0, t_max = 80, eps_mat = NULL,
                             T_anom_vec = NULL, S_anom_vec = NULL, x0_override = NULL,
                             F_other = c(0, 0, 0), pscal_mode = "legacy_wrap",
                             bio_floor_mode = "hard_zero", refuge_eps = 0.02,
                             env_beta_mult = 1.0, S0_anom = NULL,
                             u0_mode = "historical", cod_prod_mult = 1.0,
                             hcr_mode = "constant",
                             Btrigger_kg = c(541000, 697247.7, 186249.6) * 1000,
                             A_override = NULL, B_override = NULL) {
  stopifnot(pscal_mode %in% c("legacy_wrap", "lag2", "contemp", "lead2_clamp"))
  stopifnot(bio_floor_mode %in% c("hard_zero", "soft_recovery"))
  stopifnot(u0_mode %in% c("historical", "endogenous"))
  stopifnot(hcr_mode %in% c("constant", "hockey_stick"))
  stopifnot(is.numeric(cod_prod_mult), length(cod_prod_mult) == 1, cod_prod_mult > 0)
  stopifnot(is.numeric(Btrigger_kg), length(Btrigger_kg) == 3, all(Btrigger_kg > 0))
  X <- pmin(1, pmax(0, as.numeric(X)))
  F_other <- as.numeric(F_other)
  stopifnot(length(F_other) == 3, all(F_other >= 0))

  if (is.null(T_anom_vec)) {
    Temp <- rep(5.974482, t_max) + rep(Td, times = t_max)
  } else {
    stopifnot(length(T_anom_vec) == t_max)
    Temp <- rep(5.974482, t_max) + as.numeric(T_anom_vec)
  }
  if (is.null(S_anom_vec)) {
    Sal <- rep(9.632619, t_max) + rep(Sd, times = t_max)
    s0_val <- 9.632619 + Sd
  } else {
    stopifnot(length(S_anom_vec) == t_max)
    Sal <- rep(9.632619, t_max) + as.numeric(S_anom_vec)
    s0_val <- 9.632619 + if (is.null(S0_anom)) as.numeric(S_anom_vec[1]) else as.numeric(S0_anom)
  }
  Pscal <- -0.4700 + 0.4604 * Sal
  Pscal0 <- -0.4700 + 0.4604 * s0_val

  if (is.null(eps_mat)) {
    eP <- matrix(0, ncol = t_max + 1, nrow = 3)
  } else {
    stopifnot(is.matrix(eps_mat), identical(dim(eps_mat), c(3L, as.integer(t_max + 1))))
    eP <- eps_mat
  }
  Fsum <- c(sum(X[1:3]), sum(X[4:6]), sum(X[7:9])) + F_other
  if (pscal_mode == "legacy_wrap") {
    p_shifted <- if (t_max >= 3) c(Pscal[-c(1:2)], Pscal[c(1:2)]) else Pscal
  } else if (pscal_mode == "lead2_clamp") {
    p_shifted <- if (t_max >= 3) c(Pscal[-c(1:2)], rep(Pscal[t_max], 2)) else Pscal
  } else if (pscal_mode == "contemp") {
    p_shifted <- Pscal
  } else {
    # lag2: 2-year larval-to-SSB salinity lag P_t = alpha + beta * S_{t-2} without circular wrap
    p_shifted <- if (t_max >= 3) c(Pscal0, Pscal0, Pscal[1:(t_max - 2)]) else rep(Pscal0, t_max)
  }
  u0_col <- if (u0_mode == "historical") {
    as.matrix(BALMAR_UMEAN)
  } else {
    matrix(c(Fsum, Temp[1], Pscal0, Sal[1]), nrow = 6, ncol = 1)
  }
  utot <- cbind(
    u0_col,
    rbind(
      matrix(Fsum, 3, t_max),
      Temp,
      p_shifted,
      Sal
    )
  )

  A_eff <- if (is.null(A_override)) BALMAR_A else A_override
  B_eff <- if (is.null(B_override)) BALMAR_B else B_override
  B_eff[, 4:6] <- B_eff[, 4:6] * env_beta_mult
  # Persistent Eastern Baltic cod collapse scales herring-prey coupling (a_{ch}) and salinity forcing (b_{c,S})
  # while keeping cod persistence (a_{cc}) intact, trapping spawning biomass below Blim under cod_prod_mult = 0.22.
  if (cod_prod_mult != 1.0) {
    A_eff[3, 2] <- A_eff[3, 2] * cod_prod_mult
    B_eff[3, 6] <- B_eff[3, 6] * cod_prod_mult
  }

  ret <- matrix(0, ncol = ncol(utot), nrow = 3)
  ret[, 1] <- if (is.null(x0_override)) BALMAR_NZERO else as.numeric(x0_override)
  stopifnot(length(ret[, 1]) == 3, all(is.finite(ret[, 1])), all(ret[, 1] >= 0))
  F_coal <- c(sum(X[1:3]), sum(X[4:6]), sum(X[7:9]))

  # State recursion Eq. (1): t = 0..t_max-1 (R column index j = 1..t_max updates column j + 1).
  # In closed-loop hockey-stick mode, strategic fishing scales linearly with SSB / Btrigger below trigger biomass.
  # Soft-recovery refuge replaces hard max(0, z) with smooth positive floor s_eps(z) = 0.5*(z + sqrt(z^2 + 4*eps^2)).
  for (j in seq_len(t_max)) {
    if (hcr_mode == "hockey_stick" && (j >= 2 || u0_mode == "endogenous")) {
      ssb_j <- BALMAR_KAPPA * ret[, j]
      theta_j <- pmin(1, pmax(0, ssb_j / Btrigger_kg))
      utot[1:3, j] <- theta_j * F_coal + F_other
    }
    raw <- as.numeric(A_eff %*% ret[, j] + B_eff %*% utot[, j] + BALMAR_Q %*% eP[, j])
    if (bio_floor_mode == "hard_zero") {
      ret[, j + 1] <- pmax(0, raw)
    } else {
      ret[, j + 1] <- 0.5 * (raw + sqrt(raw^2 + 4 * refuge_eps^2))
    }
  }

  ssb <- ret * BALMAR_KAPPA
  rownames(ssb) <- c("Sprat", "Herring", "Cod")
  ssb
}

# Compute annual national landings (kg), fleet profits (EUR), and discounted NPVs (EUR) via Eqs. (4)-(6).
# All 81 periods t = 0..t_max enter discounting with factor (1 + delta_n)^-t across both pelagic and demersal
# fleets. Cost multipliers cmult = (1 - sigma_n) implement operating-cost inflation or subsidies (Eq. (11)).
compute_fleet_series <- function(ssb, X, t_max = 80, cost_mode = "effort_share",
                                 discount_override = NULL, price_override = NULL, cost_mult = NULL,
                                 F_other = c(0, 0, 0),
                                 hcr_mode = "constant",
                                 Btrigger_kg = c(541000, 697247.7, 186249.6) * 1000,
                                 pel_cost_scale = 1.0, cod_cost_override = NULL,
                                 F_pel_ref = 0.30,
                                 catch_mode = "baranov_noM",
                                 M_vec = c(0.35, 0.25, 0.20),
                                 B_override = NULL) {
  stopifnot(cost_mode %in% c("effort_share", "additive", "strict_quad"))
  stopifnot(hcr_mode %in% c("constant", "hockey_stick"))
  stopifnot(catch_mode %in% c("baranov_noM", "baranov_M", "mar_linear"))
  stopifnot(is.numeric(F_pel_ref), length(F_pel_ref) == 1, F_pel_ref > 0)
  stopifnot(is.numeric(M_vec), length(M_vec) == 3, all(M_vec >= 0))
  X <- pmin(1, pmax(0, as.numeric(X)))
  F_other <- as.numeric(F_other)
  stopifnot(length(F_other) == 3, all(F_other >= 0))
  years <- 0:t_max
  prices <- if (is.null(price_override)) ECON_PRICES else price_override
  cmult <- if (is.null(cost_mult)) c(DK = 1, PL = 1, SE = 1) else cost_mult
  cod_c <- if (is.null(cod_cost_override)) ECON_COD_COST else cod_cost_override
  B_use <- if (is.null(B_override)) BALMAR_B else B_override
  b_diag_abs <- abs(diag(B_use[, 1:3, drop = FALSE]))

  Fs <- X[1:3]
  Fh <- X[4:6]
  Fc <- X[7:9]

  # Total stock catch (kg) conserving physical biomass: baseline Baranov without natural mortality (Eq. (4)),
  # competing-risks Baranov with ICES natural mortality M = (0.35, 0.25, 0.20), or MAR removal-consistent cap.
  calc_tot_catch <- function(ssb_vec, F_tot_val, sp_idx) {
    if (length(F_tot_val) == 1) {
      if (F_tot_val <= 0) return(rep(0, length(ssb_vec)))
      if (catch_mode == "baranov_noM") {
        return(ssb_vec * (1 - exp(-F_tot_val)))
      } else if (catch_mode == "baranov_M") {
        Z_val <- F_tot_val + M_vec[sp_idx]
        return(ssb_vec * (F_tot_val / Z_val) * (1 - exp(-Z_val)))
      } else {
        return(pmin(ssb_vec, BALMAR_KAPPA[sp_idx] * b_diag_abs[sp_idx] * F_tot_val))
      }
    } else {
      out <- rep(0, length(ssb_vec))
      pos <- F_tot_val > 0
      if (!any(pos)) return(out)
      if (catch_mode == "baranov_noM") {
        out[pos] <- ssb_vec[pos] * (1 - exp(-F_tot_val[pos]))
      } else if (catch_mode == "baranov_M") {
        Z_vec <- F_tot_val[pos] + M_vec[sp_idx]
        out[pos] <- ssb_vec[pos] * (F_tot_val[pos] / Z_vec) * (1 - exp(-Z_vec))
      } else {
        out[pos] <- pmin(ssb_vec[pos], BALMAR_KAPPA[sp_idx] * b_diag_abs[sp_idx] * F_tot_val[pos])
      }
      return(out)
    }
  }

  # Mixed-pelagic annual expenditure (EUR/yr): baseline effort-share cost C(Fs, Fh) = (a*Fs^2 + b*Fh^2)/(Fs + Fh)
  # (Eq. (5), rank-one PSD Hessian Eq. (A.5)) prices active fishing even when one stock hits zero, removing
  # costless depletion optima. Alternatives test independent additive costs and strictly convex congestion costs.
  calc_pel_cost <- function(Fs_val, Fh_val, cm_val) {
    a_pel <- ECON_CT / ECON_QT
    b_pel <- ECON_CE / ECON_QE
    if (cost_mode == "effort_share") {
      f_sum <- Fs_val + Fh_val
      r_s <- ifelse(f_sum > 0, Fs_val / f_sum, 0)
      raw_c <- cm_val * (r_s * (a_pel * Fs_val) + (1 - r_s) * (b_pel * Fh_val))
    } else if (cost_mode == "additive") {
      raw_c <- cm_val * (a_pel * Fs_val + b_pel * Fh_val)
    } else {
      raw_c <- cm_val * (a_pel * (Fs_val^2) + b_pel * (Fh_val^2)) / F_pel_ref
    }
    raw_c * pel_cost_scale
  }

  if (hcr_mode == "constant") {
    Fs_tot <- sum(Fs) + F_other[1]
    Fh_tot <- sum(Fh) + F_other[2]
    Fc_tot <- sum(Fc) + F_other[3]

    C_s_tot <- calc_tot_catch(as.numeric(ssb[1, ]), Fs_tot, 1L)
    C_h_tot <- calc_tot_catch(as.numeric(ssb[2, ]), Fh_tot, 2L)
    C_c_tot <- calc_tot_catch(as.numeric(ssb[3, ]), Fc_tot, 3L)
  } else {
    theta_s <- pmin(1, pmax(0, as.numeric(ssb[1, ]) / Btrigger_kg[1]))
    theta_h <- pmin(1, pmax(0, as.numeric(ssb[2, ]) / Btrigger_kg[2]))
    theta_c <- pmin(1, pmax(0, as.numeric(ssb[3, ]) / Btrigger_kg[3]))
    Fs_tot_t <- sum(Fs) * theta_s + F_other[1]
    Fh_tot_t <- sum(Fh) * theta_h + F_other[2]
    Fc_tot_t <- sum(Fc) * theta_c + F_other[3]

    C_s_tot <- calc_tot_catch(as.numeric(ssb[1, ]), Fs_tot_t, 1L)
    C_h_tot <- calc_tot_catch(as.numeric(ssb[2, ]), Fh_tot_t, 2L)
    C_c_tot <- calc_tot_catch(as.numeric(ssb[3, ]), Fc_tot_t, 3L)
  }

  country_codes <- c("DK", "PL", "SE")
  out_list <- vector("list", 3)
  names(out_list) <- country_codes

  for (idx in seq_along(country_codes)) {
    cc <- country_codes[idx]

    if (hcr_mode == "constant") {
      Ls <- if (Fs_tot > 0) (Fs[idx] / Fs_tot) * C_s_tot else rep(0, t_max + 1)
      Lh <- if (Fh_tot > 0) (Fh[idx] / Fh_tot) * C_h_tot else rep(0, t_max + 1)
      Lc <- if (Fc_tot > 0) (Fc[idx] / Fc_tot) * C_c_tot else rep(0, t_max + 1)

      pel_rev <- Ls * prices$sprat[[cc]] + Lh * prices$herring[[cc]]
      pel_cost <- rep(calc_pel_cost(Fs[idx], Fh[idx], cmult[[cc]]), t_max + 1)
    } else {
      Fs_t <- Fs[idx] * theta_s
      Fh_t <- Fh[idx] * theta_h
      Fc_t <- Fc[idx] * theta_c

      Ls <- ifelse(Fs_tot_t > 0, (Fs_t / Fs_tot_t) * C_s_tot, 0)
      Lh <- ifelse(Fh_tot_t > 0, (Fh_t / Fh_tot_t) * C_h_tot, 0)
      Lc <- ifelse(Fc_tot_t > 0, (Fc_t / Fc_tot_t) * C_c_tot, 0)

      pel_rev <- Ls * prices$sprat[[cc]] + Lh * prices$herring[[cc]]
      pel_cost <- calc_pel_cost(Fs_t, Fh_t, cmult[[cc]])
    }
    pel_profit <- pel_rev - pel_cost

    # Demersal cod profit (Eq. (6)): quadratic landings-to-biomass cost scales as kg^2 / kg = kg * (EUR/kg) = EUR,
    # vanishing cleanly when cod spawning biomass is zero.
    cod_rev <- Lc * prices$cod[[cc]]
    cod_c_cc <- if (length(cod_c) == 1) as.numeric(cod_c) else cod_c[[cc]]
    cod_cost <- ifelse(ssb[3, ] > 0, cmult[[cc]] * cod_c_cc * ((Lc^2) / as.numeric(ssb[3, ])), 0)
    cod_profit <- cod_rev - cod_cost

    r_cc <- if (is.null(discount_override)) ECON_DISCOUNT[[cc]] else if (length(discount_override) == 1) as.numeric(discount_override) else as.numeric(discount_override[[cc]])
    disc <- (1 + r_cc)^years
    pel_disc <- pel_profit / disc
    cod_disc <- cod_profit / disc

    out_list[[cc]] <- list(
      years = years,
      Ls = Ls,
      Lh = Lh,
      Lc = Lc,
      pel_profit = pel_profit,
      cod_profit = cod_profit,
      pel_disc = pel_disc,
      cod_disc = cod_disc,
      pel_npv = sum(pel_disc),
      cod_npv = sum(cod_disc),
      total_npv = sum(pel_disc) + sum(cod_disc)
    )
  }

  out_list
}

# Unified coalition objective summing national NPVs over coalition block i, minus a quadratic penalty
# whenever enforced spawning-biomass floors Blim_kg are breached from year Blim_start_yr (t = 10..t_max) onward.
Prof <- function(X, i, x = NULL, Tdif = 2, Sdif = -1, t_max = 80, cost_mode = "effort_share",
                 discount_override = NULL, eps_mat = NULL, T_anom_vec = NULL, S_anom_vec = NULL,
                 x0_override = NULL, price_override = NULL, cost_mult = NULL,
                 Blim_kg = NULL, Blim_start_yr = 10, penalty_weight = 1e12,
                 F_other = c(0, 0, 0), pscal_mode = "legacy_wrap",
                 bio_floor_mode = "hard_zero", refuge_eps = 0.02,
                 env_beta_mult = 1.0, S0_anom = NULL,
                 u0_mode = "historical", cod_prod_mult = 1.0,
                 hcr_mode = "constant",
                 Btrigger_kg = c(541000, 697247.7, 186249.6) * 1000,
                 A_override = NULL, B_override = NULL,
                 pel_cost_scale = 1.0, cod_cost_override = NULL,
                 F_pel_ref = 0.30, catch_mode = "baranov_noM", M_vec = c(0.35, 0.25, 0.20)) {
  if (!is.null(x)) X[i] <- x
  ssb <- simulate_biomass(
    X, Td = Tdif, Sd = Sdif, t_max = t_max, eps_mat = eps_mat,
    T_anom_vec = T_anom_vec, S_anom_vec = S_anom_vec, x0_override = x0_override,
    F_other = F_other, pscal_mode = pscal_mode,
    bio_floor_mode = bio_floor_mode, refuge_eps = refuge_eps,
    env_beta_mult = env_beta_mult, S0_anom = S0_anom,
    u0_mode = u0_mode, cod_prod_mult = cod_prod_mult,
    hcr_mode = hcr_mode, Btrigger_kg = Btrigger_kg,
    A_override = A_override, B_override = B_override
  )
  ser <- compute_fleet_series(
    ssb, X, t_max = t_max, cost_mode = cost_mode,
    discount_override = discount_override, price_override = price_override,
    cost_mult = cost_mult, F_other = F_other,
    hcr_mode = hcr_mode, Btrigger_kg = Btrigger_kg,
    pel_cost_scale = pel_cost_scale, cod_cost_override = cod_cost_override,
    F_pel_ref = F_pel_ref, catch_mode = catch_mode, M_vec = M_vec, B_override = B_override
  )

  pen <- 0
  if (!is.null(Blim_kg)) {
    idx_cols <- (Blim_start_yr + 1):(t_max + 1)
    for (k in seq_len(3)) {
      if (!is.na(Blim_kg[k]) && Blim_kg[k] > 0) {
        sf <- pmax(0, Blim_kg[k] - as.numeric(ssb[k, idx_cols])) / Blim_kg[k]
        pen <- pen + penalty_weight * sum(sf^2)
      }
    }
  }

  if (i == "Den") return(ser$DK$total_npv - pen)
  if (i == "Pol") return(ser$PL$total_npv - pen)
  if (i == "Swe") return(ser$SE$total_npv - pen)
  if (i == "DenPol") return(ser$DK$total_npv + ser$PL$total_npv - pen)
  if (i == "DenSwe") return(ser$DK$total_npv + ser$SE$total_npv - pen)
  if (i == "PolSwe") return(ser$PL$total_npv + ser$SE$total_npv - pen)
  if (i == "All") return(ser$DK$total_npv + ser$PL$total_npv + ser$SE$total_npv - pen)

  if (i == 1) return(ser$DK$pel_npv - pen)
  if (i == 2) return(ser$PL$pel_npv - pen)
  if (i == 3) return(ser$SE$pel_npv - pen)
  if (i == 4) return(ser$DK$cod_npv - pen)
  if (i == 5) return(ser$PL$cod_npv - pen)
  if (i == 6) return(ser$SE$cod_npv - pen)

  stop("Unknown target selector in Prof(): ", i)
}

write_pipe_table <- function(df, path, align = NULL) {
  header <- paste0("|", paste(names(df), collapse = "|"), "|")
  if (is.null(align)) {
    sep <- paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|")
  } else {
    align_cell <- function(a) if (a == "left") ":---" else if (a == "right") "---:" else "---"
    sep <- paste0("|", paste(vapply(align, align_cell, character(1)), collapse = "|"), "|")
  }
  rows <- apply(df, 1, function(r) paste0("|", paste(as.character(r), collapse = "|"), "|"))
  writeLines(c(header, sep, rows), path)
}

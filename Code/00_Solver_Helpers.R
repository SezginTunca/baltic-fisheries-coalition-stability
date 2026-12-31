# 00_Solver_Helpers.R
# Shared game-theoretic solver and cooperative stability engine implementing Stages 2-4 of the
# partition-function game (Eqs. (7)-(10), Propositions 1-2, and Appendix A Eqs. (A.1)-(A.4)):
#   - solve_regime_equilibria(): damped multistart best-response Nash solver across all 5 partitions
#     (NC, GC, C1={DK,PL}|SE, C2={DK,SE}|PL, C3={PL,SE}|DK) with post-solve global deviation checks
#   - compute_exact_3p_nucleolus(): closed-form two-stage lexicographic nucleolus / pre-nucleolus (Eq. (A.2))
#   - compute_cash_balanced_transfers() & compute_cash_balanced_curve(): Proposition 2 flat K-year schedules
#   - summarize_pfg_stability(): NBS, gamma/delta-Shapley, Bondareva-Shapley delta-core, and Prop. 1 audit

# Solve all five coalition partitions for a given bioeconomic and policy specification. Objectives are scaled
# by 1e-9 (billions of EUR) inside L-BFGS-B for clean gradient conditioning; post-solve verification checks
# that no coalition block can improve its NPV by >= 0.05 M EUR from extra interior and corner seeds.
solve_regime_equilibria <- function(
  Td = 0, Sd = 0, t_max = 80,
  cost_mode = "effort_share",
  discount_override = NULL,
  eps_mat = NULL,
  T_anom_vec = NULL, S_anom_vec = NULL,
  x0_override = NULL,
  price_override = NULL,
  cost_mult = NULL,
  Blim_kg = NULL, Blim_start_yr = 10, penalty_weight = 1e12,
  F_other = c(0, 0, 0), pscal_mode = "legacy_wrap",
  bio_floor_mode = "hard_zero", refuge_eps = 0.02,
  env_beta_mult = 1.0, S0_anom = NULL,
  u0_mode = "historical", cod_prod_mult = 1.0,
  hcr_mode = "constant",
  Btrigger_kg = c(541000, 697247.7, 186249.6) * 1000,
  A_override = NULL, B_override = NULL,
  pel_cost_scale = 1.0, cod_cost_override = NULL,
  F_pel_ref = 0.30, catch_mode = "baranov_noM", M_vec = c(0.35, 0.25, 0.20),
  F_upper_vec = rep(1.0, 9),
  fp_tol = 5e-6, fp_max_iter = 300, fp_damping = 0.5,
  verify_nash = TRUE,
  fast_grid = FALSE,
  warm_sols = NULL
) {
  F_upper_vec <- as.numeric(F_upper_vec)
  stopifnot(length(F_upper_vec) == 9)
  opt_factr <- if (fast_grid) 1e9 else if (hcr_mode == "hockey_stick" || catch_mode == "mar_linear") 1e8 else 1e7
  extract_warm <- function(key, fallback) {
    if (is.null(warm_sols) || is.null(warm_sols[[key]])) return(fallback)
    w <- warm_sols[[key]]
    if (is.list(w) && !is.null(w$x)) w <- w$x
    clamp_F(as.numeric(w))
  }
  clamp_F <- function(x, idx = 1:9) {
    x <- pmin(F_upper_vec[idx], pmax(0, x))
    x[x < 1e-10] <- 0
    x
  }

  eval_prof <- function(X, target, use_penalty = TRUE) {
    Prof(
      X, target, Tdif = Td, Sdif = Sd, t_max = t_max,
      cost_mode = cost_mode, discount_override = discount_override,
      eps_mat = eps_mat,
      T_anom_vec = T_anom_vec, S_anom_vec = S_anom_vec,
      x0_override = x0_override, price_override = price_override,
      cost_mult = cost_mult,
      Blim_kg = if (use_penalty) Blim_kg else NULL,
      Blim_start_yr = Blim_start_yr,
      penalty_weight = penalty_weight,
      F_other = F_other, pscal_mode = pscal_mode,
      bio_floor_mode = bio_floor_mode, refuge_eps = refuge_eps,
      env_beta_mult = env_beta_mult, S0_anom = S0_anom,
      u0_mode = u0_mode, cod_prod_mult = cod_prod_mult,
      hcr_mode = hcr_mode, Btrigger_kg = Btrigger_kg,
      A_override = A_override, B_override = B_override,
      pel_cost_scale = pel_cost_scale, cod_cost_override = cod_cost_override,
      F_pel_ref = F_pel_ref, catch_mode = catch_mode, M_vec = M_vec
    )
  }

  optim_bounded <- function(par, fn, upper_vec = F_upper_vec[seq_along(par)], factr_val = opt_factr) {
    optim(
      par = pmin(upper_vec, pmax(0, par)),
      fn = function(v) fn(v) / 1e9,
      method = "L-BFGS-B",
      lower = rep(0, length(par)),
      upper = upper_vec,
      control = list(fnscale = -1, maxit = 1000, factr = factr_val)
    )
  }

  optim_br <- function(X, idx, target, multistart = TRUE, extra_starts = FALSE) {
    fn_block <- function(v) {
      Xu <- X; Xu[idx] <- v
      eval_prof(Xu, target, use_penalty = TRUE)
    }
    ub <- F_upper_vec[idx]
    starts <- list(clamp_F(X[idx], idx))
    if (multistart) {
      if (length(idx) == 6) {
        v1 <- clamp_F(X[idx], idx); v1[c(4, 5)] <- 0; starts[[length(starts) + 1]] <- v1
        v2 <- clamp_F(X[idx], idx); v2[c(1, 2)] <- 0; starts[[length(starts) + 1]] <- v2
        v3 <- clamp_F(X[idx], idx); v3[c(1, 5)] <- 0; starts[[length(starts) + 1]] <- v3
        v4 <- clamp_F(X[idx], idx); v4[c(2, 4)] <- 0; starts[[length(starts) + 1]] <- v4
      } else if (length(idx) == 3) {
        starts[[length(starts) + 1]] <- pmin(ub, rep(0.15, 3))
        starts[[length(starts) + 1]] <- c(0, 0, clamp_F(X[idx[3]], idx[3]))
      }
    }
    if (extra_starts) {
      if (length(idx) == 3) {
        starts[[length(starts) + 1]] <- pmin(ub, c(0.8, 0.2, 0.2))
        for (k in 1:3) starts[[length(starts) + 1]] <- runif(3, 0, pmin(ub, 0.6))
      } else if (length(idx) == 6) {
        starts[[length(starts) + 1]] <- pmin(ub, c(0.6, 0.2, 0.2, 0, 0, 0.15))
        starts[[length(starts) + 1]] <- pmin(ub, c(0, 0, 0.15, 0.6, 0.2, 0.2))
        for (k in 1:3) starts[[length(starts) + 1]] <- runif(6, 0, pmin(ub, 0.6))
      }
    }
    best <- NULL
    for (s0 in starts) {
      opt <- optim_bounded(s0, fn_block, upper_vec = ub)
      if (is.null(best) || opt$value > best$value) best <- opt
    }
    list(par = clamp_F(best$par, idx), value = best$value * 1e9)
  }

  solve_fp <- function(x0, step_fun) {
    x <- clamp_F(x0)
    for (iter in seq_len(fp_max_iter)) {
      ms <- if (fast_grid) (iter == 1) else (iter <= 2 || iter %% 15 == 0)
      st <- step_fun(x, ms)
      if (max(abs(st)) < fp_tol) {
        if (ms || fast_grid) {
          return(list(x = clamp_F(x), converged = TRUE, iter = iter, res = max(abs(st))))
        }
        st_chk <- step_fun(x, TRUE)
        if (max(abs(st_chk)) < fp_tol) {
          return(list(x = clamp_F(x), converged = TRUE, iter = iter, res = max(abs(st_chk))))
        }
        st <- st_chk
      }
      x <- clamp_F(x + fp_damping * st)
    }
    st_final <- step_fun(x, !fast_grid)
    list(x = clamp_F(x), converged = (max(abs(st_final)) < fp_tol), iter = fp_max_iter, res = max(abs(st_final)))
  }

  X_init <- extract_warm("NC", clamp_F(rep(0.15, 9)))
  nc <- solve_fp(X_init, function(x, ms) {
    y <- numeric(9)
    y[c(1, 4, 7)] <- optim_br(x, c(1, 4, 7), "Den", multistart = ms)$par - x[c(1, 4, 7)]
    y[c(2, 5, 8)] <- optim_br(x, c(2, 5, 8), "Pol", multistart = ms)$par - x[c(2, 5, 8)]
    y[c(3, 6, 9)] <- optim_br(x, c(3, 6, 9), "Swe", multistart = ms)$par - x[c(3, 6, 9)]
    y
  })

  # GC multistart
  warm_gc <- extract_warm("GC", nc$x)
  if (fast_grid) {
    gc_starts <- list(
      warm_gc,
      nc$x,
      clamp_F(c(0.3, 0, 0, 0.25, 0, 0, 0.2, 0.1, 0.12)),
      clamp_F(rep(0.15, 9))
    )
  } else {
    gc_starts <- list(
      warm_gc,
      nc$x,
      clamp_F(rep(0.15, 9)),
      clamp_F(c(0.3, 0, 0, 0.25, 0, 0, 0.2, 0.1, 0.12)),
      clamp_F(c(0, 0, 0.15, 0, 0, 0.15, 0.1, 0.1, 0.1)),
      clamp_F(c(0, 0.35, 0, 0.25, 0, 0, 0.35, 0, 0.25)),
      clamp_F(c(0, 0, 0.35, 0, 0, 0.35, 0.35, 0, 0.25))
    )
    for (k in 1:4) gc_starts[[length(gc_starts) + 1]] <- runif(9, pmin(0.02, 0.2 * F_upper_vec), pmin(F_upper_vec, 0.45))
  }
  best_gc <- NULL
  for (s0 in gc_starts) {
    opt <- optim_bounded(s0, function(v) eval_prof(v, "All", use_penalty = TRUE), upper_vec = F_upper_vec)
    if (is.null(best_gc) || opt$value > best_gc$value) best_gc <- opt
  }
  if (!fast_grid && best_gc$convergence != 0) {
    nm <- optim(par = clamp_F(best_gc$par),
                fn = function(v) if (any(v < 0) || any(v > F_upper_vec)) -1e6 else eval_prof(v, "All", use_penalty = TRUE) / 1e9,
                method = "Nelder-Mead", control = list(fnscale = -1, maxit = 3000, reltol = 1e-10))
    if (nm$convergence == 0 && nm$value >= best_gc$value - 1e-9) {
      best_gc$par <- clamp_F(nm$par)
      best_gc$value <- nm$value
      best_gc$convergence <- 0L
    }
  }
  gc <- list(x = clamp_F(best_gc$par), converged = (best_gc$convergence == 0))

  c1 <- solve_fp(extract_warm("C1", nc$x), function(x, ms) {
    y <- numeric(9)
    y[c(1, 4, 7, 2, 5, 8)] <- optim_br(x, c(1, 4, 7, 2, 5, 8), "DenPol", multistart = ms)$par - x[c(1, 4, 7, 2, 5, 8)]
    y[c(3, 6, 9)] <- optim_br(x, c(3, 6, 9), "Swe", multistart = ms)$par - x[c(3, 6, 9)]
    y
  })
  c2 <- solve_fp(extract_warm("C2", nc$x), function(x, ms) {
    y <- numeric(9)
    y[c(1, 4, 7, 3, 6, 9)] <- optim_br(x, c(1, 4, 7, 3, 6, 9), "DenSwe", multistart = ms)$par - x[c(1, 4, 7, 3, 6, 9)]
    y[c(2, 5, 8)] <- optim_br(x, c(2, 5, 8), "Pol", multistart = ms)$par - x[c(2, 5, 8)]
    y
  })
  c3 <- solve_fp(extract_warm("C3", nc$x), function(x, ms) {
    y <- numeric(9)
    y[c(2, 5, 8, 3, 6, 9)] <- optim_br(x, c(2, 5, 8, 3, 6, 9), "PolSwe", multistart = ms)$par - x[c(2, 5, 8, 3, 6, 9)]
    y[c(1, 4, 7)] <- optim_br(x, c(1, 4, 7), "Den", multistart = ms)$par - x[c(1, 4, 7)]
    y
  })

  sols <- list(NC = nc, GC = gc, C1 = c1, C2 = c2, C3 = c3)

  max_dev <- 0
  if (verify_nash) {
    check_blocks <- list(
      NC = list(list(idx = c(1, 4, 7), target = "Den"), list(idx = c(2, 5, 8), target = "Pol"), list(idx = c(3, 6, 9), target = "Swe")),
      GC = list(list(idx = 1:9, target = "All")),
      C1 = list(list(idx = c(1, 4, 7, 2, 5, 8), target = "DenPol"), list(idx = c(3, 6, 9), target = "Swe")),
      C2 = list(list(idx = c(1, 4, 7, 3, 6, 9), target = "DenSwe"), list(idx = c(2, 5, 8), target = "Pol")),
      C3 = list(list(idx = c(2, 5, 8, 3, 6, 9), target = "PolSwe"), list(idx = c(1, 4, 7), target = "Den"))
    )
    for (st in names(sols)) {
      x <- sols[[st]]$x
      for (b in check_blocks[[st]]) {
        base_v <- eval_prof(x, b$target, use_penalty = TRUE)
        if (length(b$idx) == 9) {
          best_v <- base_v
          for (s0 in list(x, runif(9, 0, pmin(F_upper_vec, 0.5)), runif(9, 0, pmin(F_upper_vec, 0.5)))) {
            o <- optim_bounded(s0, function(v) eval_prof(v, "All", use_penalty = TRUE), upper_vec = F_upper_vec)
            if (o$value * 1e9 > best_v) best_v <- o$value * 1e9
          }
          dev <- (best_v - base_v) / 1e6
        } else {
          r <- optim_br(x, b$idx, b$target, multistart = TRUE, extra_starts = TRUE)
          dev <- (r$value - base_v) / 1e6
        }
        if (dev > max_dev) max_dev <- dev
      }
    }
  }

  pay_of <- function(x) {
    c(
      DK = eval_prof(x, "Den", use_penalty = FALSE),
      PL = eval_prof(x, "Pol", use_penalty = FALSE),
      SE = eval_prof(x, "Swe", use_penalty = FALSE)
    )
  }

  list(
    solutions = sols,
    payoffs = list(
      NC = pay_of(nc$x), GC = pay_of(gc$x),
      C1 = pay_of(c1$x), C2 = pay_of(c2$x), C3 = pay_of(c3$x)
    ),
    all_converged = all(vapply(sols, function(s) isTRUE(s$converged), logical(1))),
    max_dev_meur = max(0, max_dev)
  )
}

compute_exact_3p_nucleolus <- function(fr, v_2p, v_N, enforce_imputation = TRUE) {
  # Exact closed-form three-player nucleolus (Proposition 1 & Appendix A.1, Eq. (A.2); Schmeidler, 1969;
  # Leng and Parlar, 2010). Here v_vec = (FR_DK, FR_PL, FR_SE) and w_vec[i] = v(N \ {i}) is the worth of
  # the complementary pair facing outsider i. When S_PFG < 0 the imputation set is empty, so imp_active
  # turns off and the routine returns the unique pre-nucleolus over efficient pre-imputations.
  v_vec <- as.numeric(fr[c("DK", "PL", "SE")])
  w_vec <- as.numeric(c(v_2p[["PLSE"]], v_2p[["DKSE"]], v_2p[["DKPL"]])) # w_i = v(N \ {i})
  imp_active <- enforce_imputation && (v_N >= sum(v_vec) - 1e-6)

  # Primary minimax excess eps1 (Eq. (A.2)): smallest excess leaving non-empty interval [L_n(eps), U_n(eps)]
  # for all three players simultaneously.
  eps_candidates <- c(
    (v_vec + w_vec - v_N) / 2,
    (sum(v_vec) - v_N) / 3,
    (sum(w_vec) - 2 * v_N) / 3
  )
  if (imp_active) {
    eps_candidates <- c(eps_candidates, v_vec + w_vec - v_N)
  }
  eps1 <- max(eps_candidates)

  L <- if (imp_active) pmax(v_vec, v_vec - eps1) else (v_vec - eps1)
  U <- v_N - w_vec + eps1

  # Case (i): singleton bounds sum to v(N) (egalitarian coincidence when pairwise margins >= S_PFG/3)
  # or pairwise upper bounds sum to v(N) (knife-edge symmetric pairwise binding).
  if (abs(sum(L) - v_N) <= 1e-6 * max(1, abs(v_N))) {
    x_nuc <- L * (v_N / sum(L))
  } else if (abs(sum(U) - v_N) <= 1e-6 * max(1, abs(v_N))) {
    x_nuc <- U * (v_N / sum(U))
  } else {
    # Case (ii): one complementary pair N \ {k} binds uniquely at eps1, collapsing L_k = U_k and pinning
    # outsider x_k = 0.5*(v_N - v(N\{k}) + FR_k); residual R = v_N - x_k is then split via secondary excess eps2.
    gaps <- U - L
    pinned <- which(gaps <= 1e-7 * max(1, abs(v_N)))
    if (length(pinned) >= 2) {
      x_nuc <- numeric(3)
      x_nuc[pinned] <- 0.5 * (L[pinned] + U[pinned])
      rem_idx <- setdiff(1:3, pinned)
      if (length(rem_idx) == 1) x_nuc[rem_idx] <- v_N - sum(x_nuc[pinned])
    } else if (length(pinned) == 1) {
      k <- pinned[1]
      ij <- setdiff(1:3, k)
      i <- ij[1]; j <- ij[2]
      xk <- 0.5 * (L[k] + U[k])
      R <- v_N - xk
      # Minimize eps2 over x_i in [max(a1 - eps2, a2 - eps2), min(b1 + eps2, b2 + eps2)]
      # plus imputation lower bounds if active
      a1 <- v_vec[i]; a2 <- w_vec[j] - v_N + R
      b1 <- v_N - w_vec[i]; b2 <- R - v_vec[j]
      eps2_cand <- c((a1 - b1) / 2, (a1 - b2) / 2, (a2 - b1) / 2, (a2 - b2) / 2)
      if (imp_active) {
        eps2_cand <- c(eps2_cand, v_vec[i] - b1, v_vec[i] - b2, a1 - (R - v_vec[j]), a2 - (R - v_vec[j]))
      }
      eps2 <- max(eps2_cand)
      Li <- max(a1 - eps2, a2 - eps2)
      if (imp_active) Li <- max(Li, v_vec[i])
      Ui <- min(b1 + eps2, b2 + eps2)
      if (imp_active) Ui <- min(Ui, R - v_vec[j])
      xi <- 0.5 * (Li + Ui)
      xj <- R - xi
      x_nuc <- numeric(3)
      x_nuc[k] <- xk; x_nuc[i] <- xi; x_nuc[j] <- xj
    } else {
      # Fallback egalitarian core projection (all three free at eps1 only if sum(L) <= v_N <= sum(U) with slack)
      x_nuc <- v_vec + (v_N - sum(v_vec)) / 3
    }
  }
  names(x_nuc) <- c("DK", "PL", "SE")
  x_nuc
}

# Evaluate annually balanced transfer schedules under heterogeneous national discount rates (Eq. (10) &
# Proposition 2). Because Denmark discounts more patiently (3.5%) than Poland (5.3%) and Sweden (4.1%),
# stretching flat zero-sum flows over K years raises Denmark's annuity factor faster than recipients' factors
# (Eq. (A.4)), eroding recipient present value until the equalized margin m(K) crosses zero at K_max.
# Note: flat_full_slack and front_flows treat Denmark as the sole net payer (valid across all positive-core
# Baltic regimes); compute_cash_balanced_curve() below generalizes Phi(K) to arbitrary payer sign patterns.
compute_cash_balanced_transfers <- function(gc_vec, fr_vec, v_2p, nuc_tr,
                                            discounts = ECON_DISCOUNT, t_max = 80, front_years = 10) {
  pv_factor <- function(r, n_yrs) sum(1 / (1 + r)^(0:(n_yrs - 1)))
  A_full <- sapply(c("DK", "PL", "SE"), function(cc) pv_factor(discounts[[cc]], t_max + 1))
  A_front <- sapply(c("DK", "PL", "SE"), function(cc) pv_factor(discounts[[cc]], front_years))

  # 1. Country-specific annuity equivalents (non-zero-sum)
  ann_equiv <- nuc_tr / A_full

  # 2. Flat full-horizon annually balanced check (sum_n T_n = 0 for all t=0..t_max)
  max_out_dk_full <- (gc_vec[["DK"]] - fr_vec[["DK"]]) / A_full[["DK"]]
  min_in_pl_full <- max(0, fr_vec[["PL"]] - gc_vec[["PL"]]) / A_full[["PL"]]
  min_in_se_full <- max(0, fr_vec[["SE"]] - gc_vec[["SE"]]) / A_full[["SE"]]
  flat_full_slack <- max_out_dk_full - (min_in_pl_full + min_in_se_full)

  # 3. Front-loaded K-year annually balanced schedule (T_{n,t} = T_n^(K) for t=0..K-1, 0 for t>=K)
  # Solves equalized PV free-rider margin m across countries subject to sum_n T_n^(K) = 0
  gap_dk_front <- (gc_vec[["DK"]] - fr_vec[["DK"]]) / A_front[["DK"]]
  gap_pl_front <- (fr_vec[["PL"]] - gc_vec[["PL"]]) / A_front[["PL"]]
  gap_se_front <- (fr_vec[["SE"]] - gc_vec[["SE"]]) / A_front[["SE"]]
  inv_A_sum <- sum(1 / A_front)
  front_margin <- (gap_dk_front - gap_pl_front - gap_se_front) / inv_A_sum
  front_flows <- c(
    DK = -((gc_vec[["DK"]] - fr_vec[["DK"]]) - front_margin) / A_front[["DK"]],
    PL = ((fr_vec[["PL"]] - gc_vec[["PL"]]) + front_margin) / A_front[["PL"]],
    SE = ((fr_vec[["SE"]] - gc_vec[["SE"]]) + front_margin) / A_front[["SE"]]
  )
  front_post_pv <- gc_vec + A_front * front_flows
  front_pair_ok <- (front_post_pv[["DK"]] + front_post_pv[["PL"]] >= v_2p[["DKPL"]] - 1e-3) &&
                   (front_post_pv[["DK"]] + front_post_pv[["SE"]] >= v_2p[["DKSE"]] - 1e-3) &&
                   (front_post_pv[["PL"]] + front_post_pv[["SE"]] >= v_2p[["PLSE"]] - 1e-3)

  # 4. Common-rate full-horizon treaty escrow annually balanced flow (at delta_DK = 0.035)
  escrow_flows <- nuc_tr / A_full[["DK"]]
  uncollat_escrow_min_gap <- min((gc_vec + A_full * escrow_flows) - fr_vec)

  # 5. Maximum duration K in {1..t_max+1} for flat K-year exact zero-sum annual balance
  check_flat_k <- function(K) {
    Ak <- sapply(c("DK", "PL", "SE"), function(cc) pv_factor(discounts[[cc]], K))
    gdk <- (gc_vec[["DK"]] - fr_vec[["DK"]]) / Ak[["DK"]]
    gpl <- (fr_vec[["PL"]] - gc_vec[["PL"]]) / Ak[["PL"]]
    gse <- (fr_vec[["SE"]] - gc_vec[["SE"]]) / Ak[["SE"]]
    mk <- (gdk - gpl - gse) / sum(1 / Ak)
    if (mk < -1e-3) return(FALSE)
    fk <- c(
      DK = -((gc_vec[["DK"]] - fr_vec[["DK"]]) - mk) / Ak[["DK"]],
      PL = ((fr_vec[["PL"]] - gc_vec[["PL"]]) + mk) / Ak[["PL"]],
      SE = ((fr_vec[["SE"]] - gc_vec[["SE"]]) + mk) / Ak[["SE"]]
    )
    pk <- gc_vec + Ak * fk
    (pk[["DK"]] + pk[["PL"]] >= v_2p[["DKPL"]] - 1e-3) &&
      (pk[["DK"]] + pk[["SE"]] >= v_2p[["DKSE"]] - 1e-3) &&
      (pk[["PL"]] + pk[["SE"]] >= v_2p[["PLSE"]] - 1e-3)
  }
  feas_k <- which(vapply(seq_len(t_max + 1), check_flat_k, logical(1)))
  k_max_flat <- if (length(feas_k) > 0) max(feas_k) else 0L

  list(
    ann_equiv = ann_equiv,
    flat_full_slack = flat_full_slack,
    flat_full_feasible = (flat_full_slack >= -1e-3),
    front_years = front_years,
    front_flows = front_flows,
    front_margin = front_margin,
    front_post_pv = front_post_pv,
    front_feasible = (front_margin >= -1e-3) && front_pair_ok,
    escrow_flows = escrow_flows,
    uncollat_escrow_min_gap = uncollat_escrow_min_gap,
    k_max_flat = k_max_flat
  )
}

# Trace continuous K = 1..(t_max + 1) horizon curves for Proposition 2 (Eq. (10) & Eq. (A.3)):
# equalized slack m(K), normalized annual demand ratio Phi(K), zero-sum flows T_n^(K), and core feasibility.
compute_cash_balanced_curve <- function(gc_vec, fr_vec, v_2p, discounts = ECON_DISCOUNT, t_max = 80) {
  pv_factor <- function(r, n_yrs) sum(1 / (1 + r)^(0:(n_yrs - 1)))
  v12 <- if ("DKPL" %in% names(v_2p)) v_2p[["DKPL"]] else v_2p[["DK_PL"]]
  v13 <- if ("DKSE" %in% names(v_2p)) v_2p[["DKSE"]] else v_2p[["DK_SE"]]
  v23 <- if ("PLSE" %in% names(v_2p)) v_2p[["PLSE"]] else v_2p[["PL_SE"]]

  d_n <- as.numeric(gc_vec[c("DK", "PL", "SE")] - fr_vec[c("DK", "PL", "SE")])
  rows <- vector("list", t_max + 1)

  for (K in seq_len(t_max + 1)) {
    Ak <- vapply(c("DK", "PL", "SE"), function(cc) pv_factor(discounts[[cc]], K), numeric(1))
    m_K <- sum(d_n / Ak) / sum(1 / Ak)
    # Signed annual flow: > 0 net receipt, < 0 net outflow
    signed_flow <- -(d_n - m_K) / Ak
    pv_post <- as.numeric(gc_vec[c("DK", "PL", "SE")]) + Ak * signed_flow

    denom <- sum(pmax(0, d_n) / Ak)
    numer <- sum(pmax(0, -d_n) / Ak)
    phi_K <- if (denom > 0) numer / denom else Inf

    pair_slacks <- c(
      pv_post[1] + pv_post[2] - v12,
      pv_post[1] + pv_post[3] - v13,
      pv_post[2] + pv_post[3] - v23
    )
    min_pair_slack <- min(pair_slacks)

    rows[[K]] <- data.frame(
      K_Years = K,
      Equal_Margin_MEUR = m_K / 1e6,
      Demand_Ratio_Phi = phi_K,
      Min_Pair_Slack_MEUR = min_pair_slack / 1e6,
      DK_Annual_Flow_MEUR = signed_flow[1] / 1e6,
      PL_Annual_Flow_MEUR = signed_flow[2] / 1e6,
      SE_Annual_Flow_MEUR = signed_flow[3] / 1e6,
      Singleton_Feasible = (m_K >= -1e-3),
      Core_Feasible = (m_K >= -1e-3 && min_pair_slack >= -1e-3),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

# Compute cooperative sharing rules and delta-core diagnostics from the 5 partition payoff vectors
# (Eqs. (7)-(9), Proposition 1, and Eq. (A.1)). Outsider free-rider payoffs are read directly from
# the complementary bilateral partitions: FR_DK = C3[DK], FR_PL = C2[PL], FR_SE = C1[SE].
# A 1e-3 EUR (0.001 EUR) numerical tolerance guards floating-point boundary inequalities.
summarize_pfg_stability <- function(payoffs_list) {
  nc <- payoffs_list$NC; gc <- payoffs_list$GC
  c1 <- payoffs_list$C1; c2 <- payoffs_list$C2; c3 <- payoffs_list$C3

  v_1 <- nc[["DK"]]; v_2 <- nc[["PL"]]; v_3 <- nc[["SE"]]
  v_12 <- c1[["DK"]] + c1[["PL"]]
  v_13 <- c2[["DK"]] + c2[["SE"]]
  v_23 <- c3[["PL"]] + c3[["SE"]]
  v_N <- sum(gc)
  W <- v_N - sum(nc)

  fr_dk <- c3[["DK"]]; fr_pl <- c2[["PL"]]; fr_se <- c1[["SE"]]
  fr_vec <- c(DK = fr_dk, PL = fr_pl, SE = fr_se)
  v_2p <- c(DKPL = v_12, DKSE = v_13, PLSE = v_23)
  pfg_slack <- v_N - sum(fr_vec)

  nbs <- nc + W / 3
  shap <- c(
    DK = (1 / 6) * (2 * v_1 + (v_12 - v_2) + (v_13 - v_3) + 2 * (v_N - v_23)),
    PL = (1 / 6) * (2 * v_2 + (v_12 - v_1) + (v_23 - v_3) + 2 * (v_N - v_13)),
    SE = (1 / 6) * (2 * v_3 + (v_13 - v_1) + (v_23 - v_2) + 2 * (v_N - v_12))
  )
  dshap <- c(
    DK = (1 / 6) * (2 * fr_dk + (v_12 - fr_pl) + (v_13 - fr_se) + 2 * (v_N - v_23)),
    PL = (1 / 6) * (2 * fr_pl + (v_12 - fr_dk) + (v_23 - fr_se) + 2 * (v_N - v_13)),
    SE = (1 / 6) * (2 * fr_se + (v_13 - fr_dk) + (v_23 - fr_pl) + 2 * (v_N - v_12))
  )

  pfg <- fr_vec + pfg_slack / 3
  bs_pair_ok <- (v_N >= v_12 + fr_se - 1e-3) && (v_N >= v_13 + fr_pl - 1e-3) && (v_N >= v_23 + fr_dk - 1e-3)
  bs_bal_ok <- (2 * v_N >= v_12 + v_13 + v_23 - 1e-3)
  delta_core_ok <- (pfg_slack >= -1e-3) && bs_pair_ok && bs_bal_ok

  pfg_ps <- c(
    DKPL = (pfg[["DK"]] + pfg[["PL"]]) - v_12,
    DKSE = (pfg[["DK"]] + pfg[["SE"]]) - v_13,
    PLSE = (pfg[["PL"]] + pfg[["SE"]]) - v_23
  )
  is_nuc <- (pfg_slack > 0) && (min(pfg_ps) >= pfg_slack / 3 - 1e-3)
  exact_nuc <- compute_exact_3p_nucleolus(fr_vec, v_2p, v_N, enforce_imputation = TRUE)
  exact_nuc_ps <- c(
    DKPL = (exact_nuc[["DK"]] + exact_nuc[["PL"]]) - v_12,
    DKSE = (exact_nuc[["DK"]] + exact_nuc[["SE"]]) - v_13,
    PLSE = (exact_nuc[["PL"]] + exact_nuc[["SE"]]) - v_23
  )

  list(
    NC_Total = sum(nc), GC_Total = v_N, Surplus = W,
    GC_minus_NC = gc - nc,
    FR = fr_vec,
    PFG_Slack = pfg_slack,
    Rel_PFG_Margin_Pct = if (v_N > 0) 100 * pfg_slack / v_N else NA_real_,
    NBS_Alloc = nbs, Shap_Alloc = shap, dShap_Alloc = dshap, PFG_Alloc = pfg,
    Exact_Nuc_Alloc = exact_nuc,
    NBS_Tr = nbs - gc, Shap_Tr = shap - gc, dShap_Tr = dshap - gc, PFG_Tr = pfg - gc,
    Exact_Nuc_Tr = exact_nuc - gc,
    Delta_Core_NonEmpty = delta_core_ok,
    NBS_DeltaCore = all(nbs >= fr_vec - 1e-3) && (nbs[["DK"]] + nbs[["PL"]] >= v_12 - 1e-3) && (nbs[["DK"]] + nbs[["SE"]] >= v_13 - 1e-3) && (nbs[["PL"]] + nbs[["SE"]] >= v_23 - 1e-3),
    Shap_DeltaCore = all(shap >= fr_vec - 1e-3) && (shap[["DK"]] + shap[["PL"]] >= v_12 - 1e-3) && (shap[["DK"]] + shap[["SE"]] >= v_13 - 1e-3) && (shap[["PL"]] + shap[["SE"]] >= v_23 - 1e-3),
    dShap_DeltaCore = all(dshap >= fr_vec - 1e-3) && (dshap[["DK"]] + dshap[["PL"]] >= v_12 - 1e-3) && (dshap[["DK"]] + dshap[["SE"]] >= v_13 - 1e-3) && (dshap[["PL"]] + dshap[["SE"]] >= v_23 - 1e-3),
    PFG_PairSlacks = pfg_ps,
    Exact_Nuc_PairSlacks = exact_nuc_ps,
    PFG_Is_DeltaNucleolus = is_nuc,
    V_2P = v_2p
  )
}

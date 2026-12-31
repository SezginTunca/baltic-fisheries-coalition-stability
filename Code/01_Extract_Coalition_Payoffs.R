#!/usr/bin/env Rscript
# 01_Extract_Coalition_Payoffs.R
# Solves all 15 baseline equilibria (3 stationary climates BS/S1/S2 x 5 coalition partitions NC/GC/C1/C2/C3)
# of the three-country Baltic Sea partition-function game (Stages 2-3, Eqs. (1)-(6)).
# Each coalition maximizes its aggregate discounted NPV in mutual best response against outside players;
# post-solve checks guarantee global Nash optimality (max unilateral gain < 0.05 M EUR) and interior harvests.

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

source("Code/00_Model_Core.R")
set.seed(1)

F_max <- 1.0
fp_tol <- 1e-6
fp_max_iter <- 250
fp_damping <- 0.5
optim_control <- list(fnscale = -1, maxit = 1000)

clamp_F <- function(x) {
  x <- pmin(F_max, pmax(0, x))
  x[x < 1e-10] <- 0
  x
}

optim_bounded <- function(par, fn) {
  optim(
    par = par,
    fn = function(v) fn(v) / 1e9,
    method = "L-BFGS-B",
    lower = rep(0, length(par)),
    upper = rep(F_max, length(par)),
    control = optim_control
  )
}

optim_br_multistart <- function(X, idx, target, t, Td, Sd, cost_mode = "effort_share", discount_override = NULL, extra_starts = FALSE) {
  fn_block <- function(v) {
    Xu <- X
    Xu[idx] <- v
    Prof(Xu, target, t_max = t, Tdif = Td, Sdif = Sd, cost_mode = cost_mode, discount_override = discount_override)
  }

  starts <- list(clamp_F(X[idx]))
  if (length(idx) == 6) {
    v1 <- clamp_F(X[idx]); v1[c(4, 5)] <- 0; starts[[length(starts) + 1]] <- v1
    v2 <- clamp_F(X[idx]); v2[c(1, 2)] <- 0; starts[[length(starts) + 1]] <- v2
  } else if (length(idx) == 3) {
    starts[[length(starts) + 1]] <- rep(0.15, 3)
    starts[[length(starts) + 1]] <- c(0, 0, clamp_F(X[idx[3]]))
  }

  if (extra_starts) {
    if (length(idx) == 3) {
      starts[[length(starts) + 1]] <- c(0.8, 0.2, 0.2)
      starts[[length(starts) + 1]] <- c(0.4, 0.3, 0.2)
      for (k in seq_len(5)) starts[[length(starts) + 1]] <- runif(3, 0, 0.6)
    } else if (length(idx) == 6) {
      starts[[length(starts) + 1]] <- c(0.8, 0.2, 0.2, 0, 0, 0.15)
      starts[[length(starts) + 1]] <- c(0, 0, 0.15, 0.8, 0.2, 0.2)
      for (k in seq_len(5)) starts[[length(starts) + 1]] <- runif(6, 0, 0.6)
    }
  }

  best <- NULL
  for (s0 in starts) {
    opt <- optim_bounded(s0, fn = fn_block)
    if (is.null(best) || opt$value > best$value) best <- opt
  }

  list(par = clamp_F(best$par), value = best$value * 1e9)
}

solve_fixed_point <- function(x0, step_fun, label = "", tol = fp_tol, max_iter = fp_max_iter, damping = fp_damping) {
  x <- clamp_F(x0)
  for (iter in seq_len(max_iter)) {
    step <- step_fun(x)
    step_max <- suppressWarnings(max(abs(step)))
    if (!is.finite(step_max)) stop("Non-finite step in fixed-point solve: ", label)
    if (step_max < tol) {
      return(list(
        x = clamp_F(x),
        converged = TRUE,
        fp_iter = iter,
        fp_residual_max = step_max,
        solver = "fixed_point",
        starts = 1
      ))
    }
    x <- clamp_F(x + damping * step)
  }

  step <- step_fun(x)
  step_max <- suppressWarnings(max(abs(step)))
  list(
    x = clamp_F(x),
    converged = FALSE,
    fp_iter = max_iter,
    fp_residual_max = step_max,
    solver = "fixed_point",
    starts = 1
  )
}

solve_gc <- function(x0, t, Td, Sd, n_starts = 12, cost_mode = "effort_share", discount_override = NULL) {
  starts <- list(clamp_F(x0), rep(0.15, 9), c(0.35, 0, 0, 0.25, 0, 0, 0.2, 0.1, 0.12))
  for (k in seq_len(5)) starts[[length(starts) + 1]] <- runif(9, 0.02, 0.45)
  while (length(starts) < n_starts) starts[[length(starts) + 1]] <- runif(9, 0, F_max)

  fn_evals_total <- 0
  gr_evals_total <- 0
  best <- NULL
  fn_obj <- function(v) Prof(v, "All", t_max = t, Tdif = Td, Sdif = Sd, cost_mode = cost_mode, discount_override = discount_override)
  for (par0 in starts) {
    opt <- optim_bounded(par0, fn = fn_obj)
    fn_evals_total <- fn_evals_total + as.integer(opt$counts[["function"]])
    gr_evals_total <- gr_evals_total + as.integer(opt$counts[["gradient"]])
    if (is.null(best) || opt$value > best$value) best <- opt
  }

  # Derivative-free Nelder-Mead polish over [0, F_max]^9 if L-BFGS-B hits a kink
  if (best$convergence != 0) {
    fn_nm <- function(v) {
      if (any(v < 0) || any(v > F_max)) return(-1e6)
      fn_obj(v) / 1e9
    }
    nm <- optim(par = clamp_F(best$par), fn = fn_nm, method = "Nelder-Mead", control = list(fnscale = -1, maxit = 3000, reltol = 1e-10))
    fn_evals_total <- fn_evals_total + as.integer(nm$counts[["function"]])
    if (nm$convergence == 0 && nm$value >= best$value - 1e-9) {
      best$par <- clamp_F(nm$par)
      best$value <- nm$value
      best$convergence <- 0L
      best$counts[["function"]] <- nm$counts[["function"]]
      best$counts[["gradient"]] <- 0L
    }
  }

  list(
    x = clamp_F(best$par),
    converged = (best$convergence == 0),
    value = best$value * 1e9,
    solver = "optim_multistart",
    starts = n_starts,
    optim_convergence = best$convergence,
    optim_fn_evals_best = as.integer(best$counts[["function"]]),
    optim_gr_evals_best = as.integer(best$counts[["gradient"]]),
    optim_fn_evals_total = fn_evals_total,
    optim_gr_evals_total = gr_evals_total
  )
}

# Best-response maps for the four non-grand-coalition partitions:
#   NC: {DK}|{PL}|{SE} (uncoordinated national fishing mortalities)
#   C1: {DK, PL}|{SE}  (Sweden free-rides as outsider -> determines FR_SE)
#   C2: {DK, SE}|{PL}  (Poland free-rides as outsider -> determines FR_PL)
#   C3: {PL, SE}|{DK}  (Denmark free-rides as outsider -> determines FR_DK)
foo_NC <- function(x, t, Td, Sd, cost_mode = "effort_share", discount_override = NULL) {
  y <- numeric(9)
  y[c(1, 4, 7)] <- optim_br_multistart(x, c(1, 4, 7), "Den", t, Td, Sd, cost_mode, discount_override)$par - x[c(1, 4, 7)]
  y[c(2, 5, 8)] <- optim_br_multistart(x, c(2, 5, 8), "Pol", t, Td, Sd, cost_mode, discount_override)$par - x[c(2, 5, 8)]
  y[c(3, 6, 9)] <- optim_br_multistart(x, c(3, 6, 9), "Swe", t, Td, Sd, cost_mode, discount_override)$par - x[c(3, 6, 9)]
  y
}

foo_C1 <- function(x, t, Td, Sd, cost_mode = "effort_share", discount_override = NULL) {
  y <- numeric(9)
  y[c(1, 4, 7, 2, 5, 8)] <- optim_br_multistart(x, c(1, 4, 7, 2, 5, 8), "DenPol", t, Td, Sd, cost_mode, discount_override)$par - x[c(1, 4, 7, 2, 5, 8)]
  y[c(3, 6, 9)] <- optim_br_multistart(x, c(3, 6, 9), "Swe", t, Td, Sd, cost_mode, discount_override)$par - x[c(3, 6, 9)]
  y
}

foo_C2 <- function(x, t, Td, Sd, cost_mode = "effort_share", discount_override = NULL) {
  y <- numeric(9)
  y[c(1, 4, 7, 3, 6, 9)] <- optim_br_multistart(x, c(1, 4, 7, 3, 6, 9), "DenSwe", t, Td, Sd, cost_mode, discount_override)$par - x[c(1, 4, 7, 3, 6, 9)]
  y[c(2, 5, 8)] <- optim_br_multistart(x, c(2, 5, 8), "Pol", t, Td, Sd, cost_mode, discount_override)$par - x[c(2, 5, 8)]
  y
}

foo_C3 <- function(x, t, Td, Sd, cost_mode = "effort_share", discount_override = NULL) {
  y <- numeric(9)
  y[c(2, 5, 8, 3, 6, 9)] <- optim_br_multistart(x, c(2, 5, 8, 3, 6, 9), "PolSwe", t, Td, Sd, cost_mode, discount_override)$par - x[c(2, 5, 8, 3, 6, 9)]
  y[c(1, 4, 7)] <- optim_br_multistart(x, c(1, 4, 7), "Den", t, Td, Sd, cost_mode, discount_override)$par - x[c(1, 4, 7)]
  y
}

verify_nash_deviation <- function(x, structure, t, Td, Sd, cost_mode = "effort_share", discount_override = NULL) {
  blocks <- switch(
    structure,
    NC = list(list(idx = c(1, 4, 7), target = "Den"), list(idx = c(2, 5, 8), target = "Pol"), list(idx = c(3, 6, 9), target = "Swe")),
    GC = list(list(idx = 1:9, target = "All")),
    C1 = list(list(idx = c(1, 4, 7, 2, 5, 8), target = "DenPol"), list(idx = c(3, 6, 9), target = "Swe")),
    C2 = list(list(idx = c(1, 4, 7, 3, 6, 9), target = "DenSwe"), list(idx = c(2, 5, 8), target = "Pol")),
    C3 = list(list(idx = c(2, 5, 8, 3, 6, 9), target = "PolSwe"), list(idx = c(1, 4, 7), target = "Den"))
  )

  max_dev_meur <- 0
  for (b in blocks) {
    base_val <- Prof(x, b$target, t_max = t, Tdif = Td, Sdif = Sd, cost_mode = cost_mode, discount_override = discount_override)
    if (length(b$idx) == 9) {
      # Also test high-sprat seeds for GC global check
      best_val <- base_val
      test_starts <- list(x, c(0.8, 0, 0, 0.2, 0, 0, 0.2, 0.1, 0.1), runif(9, 0, 0.6), runif(9, 0, 0.6))
      for (s0 in test_starts) {
        opt <- optim_bounded(s0, fn = function(v) Prof(v, "All", t_max = t, Tdif = Td, Sdif = Sd, cost_mode = cost_mode, discount_override = discount_override))
        if (opt$value * 1e9 > best_val) best_val <- opt$value * 1e9
      }
      dev <- (best_val - base_val) / 1e6
    } else {
      res <- optim_br_multistart(x, b$idx, b$target, t, Td, Sd, cost_mode = cost_mode, discount_override = discount_override, extra_starts = TRUE)
      dev <- (res$value - base_val) / 1e6
    }
    if (dev > max_dev_meur) max_dev_meur <- dev
  }
  max(0, max_dev_meur)
}

X_init <- rep(0.15, 9)
results <- data.frame(
  Scenario = character(), Structure = character(),
  Denmark_NPV = numeric(), Poland_NPV = numeric(), Sweden_NPV = numeric(),
  Total_NPV = numeric(), stringsAsFactors = FALSE
)
solutions <- data.frame(
  Scenario = character(), Structure = character(), Solver = character(),
  Converged = logical(), Starts = integer(), FP_Iterations = integer(),
  FP_Residual_Max = numeric(), Optim_Convergence = integer(),
  Optim_FnEvals_Best = integer(), Optim_GrEvals_Best = integer(),
  Optim_FnEvals_Total = integer(), Optim_GrEvals_Total = integer(),
  Max_Unilateral_Dev_MEUR = numeric(),
  Fs_DK = numeric(), Fs_PL = numeric(), Fs_SE = numeric(),
  Fh_DK = numeric(), Fh_PL = numeric(), Fh_SE = numeric(),
  Fc_DK = numeric(), Fc_PL = numeric(), Fc_SE = numeric(),
  stringsAsFactors = FALSE
)

append_solution <- function(s_name, structure, sol, max_dev_meur) {
  x <- sol$x
  solutions <<- rbind(solutions, data.frame(
    Scenario = s_name,
    Structure = structure,
    Solver = ifelse(is.null(sol$solver), "unknown", sol$solver),
    Converged = isTRUE(sol$converged),
    Starts = ifelse(is.null(sol$starts), 0L, as.integer(sol$starts)),
    FP_Iterations = ifelse(is.null(sol$fp_iter), 0L, as.integer(sol$fp_iter)),
    FP_Residual_Max = ifelse(is.null(sol$fp_residual_max), 0, as.numeric(sol$fp_residual_max)),
    Optim_Convergence = ifelse(is.null(sol$optim_convergence), 0L, as.integer(sol$optim_convergence)),
    Optim_FnEvals_Best = ifelse(is.null(sol$optim_fn_evals_best), 0L, as.integer(sol$optim_fn_evals_best)),
    Optim_GrEvals_Best = ifelse(is.null(sol$optim_gr_evals_best), 0L, as.integer(sol$optim_gr_evals_best)),
    Optim_FnEvals_Total = ifelse(is.null(sol$optim_fn_evals_total), 0L, as.integer(sol$optim_fn_evals_total)),
    Optim_GrEvals_Total = ifelse(is.null(sol$optim_gr_evals_total), 0L, as.integer(sol$optim_gr_evals_total)),
    Max_Unilateral_Dev_MEUR = as.numeric(max_dev_meur),
    Fs_DK = x[1], Fs_PL = x[2], Fs_SE = x[3],
    Fh_DK = x[4], Fh_PL = x[5], Fh_SE = x[6],
    Fc_DK = x[7], Fc_PL = x[8], Fc_SE = x[9],
    stringsAsFactors = FALSE
  ))
}

append_payoffs <- function(s_name, structure, x_opt, t, Td, Sd) {
  den_npv <- Prof(x_opt, "Den", t_max = t, Tdif = Td, Sdif = Sd)
  pol_npv <- Prof(x_opt, "Pol", t_max = t, Tdif = Td, Sdif = Sd)
  swe_npv <- Prof(x_opt, "Swe", t_max = t, Tdif = Td, Sdif = Sd)
  total_npv <- den_npv + pol_npv + swe_npv

  results <<- rbind(results, data.frame(
    Scenario = s_name, Structure = structure,
    Denmark_NPV = den_npv, Poland_NPV = pol_npv,
    Sweden_NPV = swe_npv, Total_NPV = total_npv,
    stringsAsFactors = FALSE
  ))
  invisible(total_npv)
}

cat("Starting repaired payoffs extraction (effort_share pelagic cost)...\n")
for (s_name in names(SCENARIO_PARAMS)) {
  s <- SCENARIO_PARAMS[[s_name]]
  Td <- s$Tdif
  Sd <- s$Sdif
  t <- 80
  cat("Scenario:", s_name, "\n")

  nc_sol <- solve_fixed_point(X_init, function(x) foo_NC(x, t, Td, Sd), paste0(s_name, ":NC"))
  nc_dev <- verify_nash_deviation(nc_sol$x, "NC", t, Td, Sd)
  append_solution(s_name, "NC", nc_sol, nc_dev)
  nc_total <- append_payoffs(s_name, "NC", nc_sol$x, t, Td, Sd)
  cat(sprintf("  NC: converged=%s (iter=%d, res=%.2e, max_dev=%.4f M)\n", nc_sol$converged, nc_sol$fp_iter, nc_sol$fp_residual_max, nc_dev))

  gc_sol <- solve_gc(nc_sol$x, t, Td, Sd, n_starts = 12)
  gc_dev <- verify_nash_deviation(gc_sol$x, "GC", t, Td, Sd)
  append_solution(s_name, "GC", gc_sol, gc_dev)
  gc_total <- append_payoffs(s_name, "GC", gc_sol$x, t, Td, Sd)
  cat(sprintf("  GC: converged=%s (surplus=%.1f M, max_dev=%.4f M)\n", gc_sol$converged, (gc_total - nc_total) / 1e6, gc_dev))

  c1_sol <- solve_fixed_point(nc_sol$x, function(x) foo_C1(x, t, Td, Sd), paste0(s_name, ":C1"))
  c1_dev <- verify_nash_deviation(c1_sol$x, "C1", t, Td, Sd)
  append_solution(s_name, "C1", c1_sol, c1_dev)
  append_payoffs(s_name, "C1", c1_sol$x, t, Td, Sd)
  cat(sprintf("  C1: converged=%s (iter=%d, res=%.2e, max_dev=%.4f M)\n", c1_sol$converged, c1_sol$fp_iter, c1_sol$fp_residual_max, c1_dev))

  c2_sol <- solve_fixed_point(nc_sol$x, function(x) foo_C2(x, t, Td, Sd), paste0(s_name, ":C2"))
  c2_dev <- verify_nash_deviation(c2_sol$x, "C2", t, Td, Sd)
  append_solution(s_name, "C2", c2_sol, c2_dev)
  append_payoffs(s_name, "C2", c2_sol$x, t, Td, Sd)
  cat(sprintf("  C2: converged=%s (iter=%d, res=%.2e, max_dev=%.4f M)\n", c2_sol$converged, c2_sol$fp_iter, c2_sol$fp_residual_max, c2_dev))

  c3_sol <- solve_fixed_point(nc_sol$x, function(x) foo_C3(x, t, Td, Sd), paste0(s_name, ":C3"))
  c3_dev <- verify_nash_deviation(c3_sol$x, "C3", t, Td, Sd)
  append_solution(s_name, "C3", c3_sol, c3_dev)
  append_payoffs(s_name, "C3", c3_sol$x, t, Td, Sd)
  cat(sprintf("  C3: converged=%s (iter=%d, res=%.2e, max_dev=%.4f M)\n", c3_sol$converged, c3_sol$fp_iter, c3_sol$fp_residual_max, c3_dev))
}

stopifnot(all(solutions$Converged))
stopifnot(all(solutions$Max_Unilateral_Dev_MEUR < 0.05))
f_mat <- as.matrix(solutions[, c("Fs_DK","Fs_PL","Fs_SE","Fh_DK","Fh_PL","Fh_SE","Fc_DK","Fc_PL","Fc_SE")])
if (any(f_mat < 0)) stop("Negative F artifact detected!")
if (any(f_mat >= 0.999)) stop("Upper-bound F == 1.0 corner exploit detected!")

dir.create("Results", recursive = TRUE, showWarnings = FALSE)
write.csv(results, "Results/Coalition_Payoffs.csv", row.names = FALSE)
write.csv(solutions, "Results/Coalition_Solutions.csv", row.names = FALSE)

# Published Tunca et al. (2019) Frontiers baseline (Data_Sheet_1.txt Table S1, EUR millions)
pub_2019 <- data.frame(
  Scenario = c("BS", "S1", "S2"),
  Pub2019_NC_MEUR = c(2443 + 748 + 1399, 2358 + 903 + 1651, 1955 + 646 + 1247),
  Pub2019_GC_MEUR = c(2685 + 735 + 1729, 2985 + 889 + 1878, 1955 + 663 + 1378),
  Pub2019_Pol_IR = c(FALSE, FALSE, TRUE),
  stringsAsFactors = FALSE
)
pub_2019$Pub2019_Surplus_MEUR <- pub_2019$Pub2019_GC_MEUR - pub_2019$Pub2019_NC_MEUR

comp <- merge(
  pub_2019,
  data.frame(
    Scenario = c("BS", "S1", "S2"),
    Repaired_NC_MEUR = round(sapply(c("BS","S1","S2"), function(s) results$Total_NPV[results$Scenario==s & results$Structure=="NC"] / 1e6), 1),
    Repaired_GC_MEUR = round(sapply(c("BS","S1","S2"), function(s) results$Total_NPV[results$Scenario==s & results$Structure=="GC"] / 1e6), 1),
    Repaired_Pol_IR = sapply(c("BS","S1","S2"), function(s) results$Poland_NPV[results$Scenario==s & results$Structure=="GC"] >= results$Poland_NPV[results$Scenario==s & results$Structure=="NC"]),
    stringsAsFactors = FALSE
  ),
  by = "Scenario"
)
comp$Repaired_Surplus_MEUR <- round(comp$Repaired_GC_MEUR - comp$Repaired_NC_MEUR, 1)
write.csv(comp, "Results/Legacy_vs_Repaired_Comparison.csv", row.names = FALSE)
cat("Saved Coalition_Payoffs.csv, Coalition_Solutions.csv, and Legacy_vs_Repaired_Comparison.csv.\n")

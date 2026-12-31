#!/usr/bin/env Rscript
# 03_Visualize_Results.R
# Generates abbreviation-free publication figures Fig1, Fig2, FigS1, FigS2
# (including patchwork Fig1 with 3-country barycentric free-rider core simplex) and Tables 1-3 exports.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(patchwork)
})

get_script_path <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) return(normalizePath(sub("^--file=", "", file_arg[1])))
  if (!is.null(sys.frame(1)$ofile)) return(normalizePath(sys.frame(1)$ofile))
  NULL
}

script_path <- get_script_path()
script_dir <- if (!is.null(script_path)) dirname(script_path) else getwd()
project_dir <- normalizePath(file.path(script_dir, ".."))
setwd(project_dir)

source("Code/00_Model_Core.R")
source("Code/00_Solver_Helpers.R")
source("Code/00_Plot_Theme.R")

results_dir <- file.path(project_dir, "Results")
fig_dir <- file.path(results_dir, "Figures")
tbl_dir <- file.path(results_dir, "Tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

coalition_payoffs <- read.csv(file.path(results_dir, "Coalition_Payoffs.csv"), check.names = FALSE)
stability_diag <- read.csv(file.path(results_dir, "Stability_Diagnostics.csv"), check.names = FALSE)
coalition_solutions <- read.csv(file.path(results_dir, "Coalition_Solutions.csv"), check.names = FALSE)

scenario_labels <- SCENARIO_LABELS
structure_labels <- STRUCTURE_LABELS
country_labels <- c(
  Denmark_NPV = "Denmark",
  Poland_NPV = "Poland",
  Sweden_NPV = "Sweden"
)

format_eur_millions <- function(x) sprintf("%.1f", round(x / 1e6, 1) + 0)
format_eur_billions <- function(x) x / 1e9

structure_palette <- PAL_STRUCTURE
country_palette <- PAL_COUNTRY
status_palette <- PAL_STATUS

coalition_payoffs <- coalition_payoffs %>%
  mutate(
    Scenario = factor(Scenario, levels = names(scenario_labels), labels = scenario_labels[names(scenario_labels)]),
    Structure = factor(Structure, levels = names(structure_labels), labels = structure_labels[names(structure_labels)])
  )
stability_diag <- stability_diag %>%
  mutate(Scenario = factor(Scenario, levels = names(scenario_labels), labels = scenario_labels[names(scenario_labels)]))
coalition_solutions <- coalition_solutions %>%
  mutate(
    Scenario = factor(Scenario, levels = names(scenario_labels), labels = scenario_labels[names(scenario_labels)]),
    Structure = factor(Structure, levels = names(structure_labels), labels = structure_labels[names(structure_labels)])
  )

theme_pub <- theme_balmar

## Fig S1: Total net present value by coalition structure and climate regime
fig1_data <- coalition_payoffs %>% transmute(Scenario, Structure, Total_NPV_Bn = format_eur_billions(Total_NPV))
fig1 <- ggplot(fig1_data, aes(x = Structure, y = Total_NPV_Bn, fill = Structure)) +
  geom_col(width = 0.72, alpha = BAR_ALPHA) +
  facet_wrap(~Scenario, nrow = 1) +
  scale_fill_manual(values = structure_palette, drop = FALSE) +
  scale_y_continuous(labels = label_number(accuracy = 0.1)) +
  labs(
    title = "Total fishery net present value across coalition structures",
    x = NULL,
    y = "Total net present value (billion 2012 euros)"
  ) +
  theme_pub() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
ggsave(file.path(fig_dir, "FigS1_Total_NPV_by_Structure.png"), fig1, width = 10.8, height = 3.8, dpi = 300)
ggsave(file.path(fig_dir, "FigS1_Total_NPV_by_Structure.pdf"), fig1, width = 10.8, height = 3.8)

## Fig S2: Consolidated 2-Panel National Payoffs & Cooperative Gains (patchwork)
fig2_data <- coalition_payoffs %>%
  filter(Structure %in% c(structure_labels[["NC"]], structure_labels[["GC"]])) %>%
  select(Scenario, Structure, Denmark_NPV, Poland_NPV, Sweden_NPV) %>%
  mutate(Structure = droplevels(Structure))
fig2_long <- do.call(rbind, lapply(c("Denmark_NPV", "Poland_NPV", "Sweden_NPV"), function(col) {
  data.frame(Scenario = fig2_data$Scenario, Structure = fig2_data$Structure, Country = col, NPV = fig2_data[[col]], stringsAsFactors = FALSE)
})) %>%
  mutate(
    Country = factor(Country, levels = c("Denmark_NPV", "Poland_NPV", "Sweden_NPV"), labels = country_labels[c("Denmark_NPV", "Poland_NPV", "Sweden_NPV")]),
    NPV_Bn = format_eur_billions(NPV)
  )
fig2_a <- ggplot(fig2_long, aes(x = Structure, y = NPV_Bn, fill = Structure)) +
  geom_col(width = 0.62, alpha = BAR_ALPHA) +
  facet_grid(Country ~ Scenario, scales = "free_y") +
  scale_fill_manual(values = structure_palette, drop = FALSE) +
  scale_y_continuous(labels = label_number(accuracy = 0.1)) +
  labs(
    title = "National net present values under non-cooperation and full cooperation",
    x = "",
    y = "Net present value (billion 2012 euros)"
  ) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5)) +
  theme_stack_top()

fig2b_data <- stability_diag %>%
  transmute(
    Scenario,
    Total_MEUR = Coop_Surplus / 1e6,
    DK_MEUR = (GC_Den - NC_Den) / 1e6,
    PL_MEUR = (GC_Pol - NC_Pol) / 1e6,
    SE_MEUR = (GC_Swe - NC_Swe) / 1e6
  )
fig2b_stack <- stack(fig2b_data[, c("DK_MEUR", "PL_MEUR", "SE_MEUR", "Total_MEUR")])
fig2b_long <- data.frame(
  Scenario = rep(fig2b_data$Scenario, times = 4),
  Key = fig2b_stack$ind,
  Value_MEUR = fig2b_stack$values,
  stringsAsFactors = FALSE
) %>%
  mutate(
    Item = factor(Key, levels = c("DK_MEUR", "PL_MEUR", "SE_MEUR", "Total_MEUR"), labels = c("Denmark", "Poland", "Sweden", "Total cooperative gain")),
    IR_Label = ifelse(Value_MEUR >= 0, "Gain under full cooperation", "Loss without transfer")
  )
fig2_b <- ggplot(fig2b_long, aes(x = Item, y = Value_MEUR, fill = IR_Label)) +
  geom_col(width = 0.68, alpha = BAR_ALPHA) +
  facet_wrap(~Scenario, nrow = 1) +
  scale_fill_manual(values = status_palette, breaks = c("Gain under full cooperation", "Loss without transfer")) +
  scale_y_continuous(labels = label_number(accuracy = 1, big.mark = ",")) +
  geom_hline(yintercept = 0, linewidth = 0.45, color = "grey25") +
  labs(
    title = "Cooperative welfare gain and national payoff changes without side payments",
    x = "",
    y = "Payoff change (million 2012 euros)"
  ) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 16, hjust = 1)) +
  theme_stack_bottom()

fig2 <- (fig2_a / fig2_b) +
  plot_layout(heights = c(1.32, 1.0)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")", theme = patchwork_tag_theme())
ggsave(file.path(fig_dir, "FigS2_National_Payoffs_and_Gains.png"), fig2, width = 11.2, height = 7.6, dpi = 300)
ggsave(file.path(fig_dir, "FigS2_National_Payoffs_and_Gains.pdf"), fig2, width = 11.2, height = 7.6)

## Fig 1: 3-Country Barycentric Free-Rider Core Simplex & Balanced Net Side Payments (patchwork)
# Load canonical Cool (S1) Symmetric Statutory Limit Mortality Cap payoffs persisted by Script 09
# so Figure 1a Panel 4 aligns with Table 3 to 0.0000 M EUR drift; fall back to full multistart
# L-BFGS-B + Nelder-Mead polish matching Script 09 if the cache has not been generated yet.
canon_s1_path <- file.path(results_dir, ".canonical_sym_s1_payoffs.rds")
if (file.exists(canon_s1_path)) {
  cat("Loading canonical Cool symmetric statutory cap payoffs from Results/.canonical_sym_s1_payoffs.rds...\n")
  sym_pay <- readRDS(canon_s1_path)
} else {
  cat("Reconstructing Cool symmetric statutory cap game (full multistart matching Script 09) for Fig 1 simplex panel...\n")
  set.seed(2026)
  ref_pts <- read.csv(file.path(project_dir, "Data", "ices_reference_points.csv"), stringsAsFactors = FALSE)
  rs_tbl <- read.csv(file.path(project_dir, "Data", "eurostat_baltic_catch_shares_2015_2024.csv"), stringsAsFactors = FALSE)
  get_rs <- function(sp_code) {
    s <- rs_tbl[rs_tbl$Species == sp_code, ]
    setNames(s$RS_Share, s$Country)[c("DK", "PL", "SE")]
  }
  rs_vec <- c(get_rs("SPR"), get_rs("HER"), get_rs("COD"))
  blim_k <- setNames(ref_pts$Blim_Tonnes * 1000, ref_pts$Species)[c("Sprat", "Herring", "Cod")]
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
    o1 <- optim(s0, function(v) Prof(v, "All", Tdif = -2, Sdif = 1, Blim_kg = blim_k, Blim_start_yr = 10, penalty_weight = 1e10) / 1e9,
                method = "L-BFGS-B", lower = rep(0, 9), upper = rep(1, 9), control = list(fnscale = -1, maxit = 500))
    o2 <- optim(pmin(1, pmax(0, o1$par)), function(v) {
      if (any(v < 0) || any(v > 1)) return(-1e6)
      Prof(v, "All", Tdif = -2, Sdif = 1, Blim_kg = blim_k, Blim_start_yr = 10, penalty_weight = 1e12) / 1e9
    }, method = "Nelder-Mead", control = list(fnscale = -1, maxit = 5000, reltol = 1e-10))
    pc <- pmin(1, pmax(0, o2$par))
    vc <- Prof(pc, "All", Tdif = -2, Sdif = 1, Blim_kg = blim_k, Blim_start_yr = 10, penalty_weight = 1e12)
    if (is.null(best_gc) || vc > best_gc$val) best_gc <- list(par = pc, val = vc)
  }
  gc_opt <- best_gc$par
  f_lim_s1 <- c(sum(gc_opt[1:3]), sum(gc_opt[4:6]), sum(gc_opt[7:9]))
  bar_f_s1 <- pmax(1e-6, c(f_lim_s1[1] * rs_vec[1:3], f_lim_s1[2] * rs_vec[4:6], f_lim_s1[3] * rs_vec[7:9]))
  eq_nc_sym <- solve_regime_equilibria(Td = -2, Sd = 1, F_upper_vec = bar_f_s1, verify_nash = TRUE)
  solve_pair_sym <- function(pair_idx, out_idx, pair_tgt, out_tgt) {
    pcaps <- pmax(1e-6, c(sum(bar_f_s1[pair_idx[1:2]]), sum(bar_f_s1[pair_idx[3:4]]), sum(bar_f_s1[pair_idx[5:6]])))
    peval <- function(v, X) {
      Xu <- X; Xu[pair_idx] <- v
      pen <- 1e11 * (pmax(0, Xu[pair_idx[1]] + Xu[pair_idx[2]] - pcaps[1])^2 +
                     pmax(0, Xu[pair_idx[3]] + Xu[pair_idx[4]] - pcaps[2])^2 +
                     pmax(0, Xu[pair_idx[5]] + Xu[pair_idx[6]] - pcaps[3])^2)
      Prof(Xu, pair_tgt, Tdif = -2, Sdif = 1) - pen
    }
    x <- bar_f_s1
    for (it in 1:150) {
      best_p <- NULL
      for (s0 in list(pmin(1, pmax(0, x[pair_idx])), pmin(1, pmax(0, bar_f_s1[pair_idx])), pmin(1, pmax(0, gc_opt[pair_idx])))) {
        o <- optim(s0, fn = function(v) peval(v, x) / 1e9, method = "L-BFGS-B",
                   lower = rep(0, 6), upper = c(rep(pcaps[1], 2), rep(pcaps[2], 2), rep(pcaps[3], 2)), control = list(fnscale = -1, maxit = 800))
        if (is.null(best_p) || o$value > best_p$value) best_p <- o
      }
      bo <- optim(pmin(bar_f_s1[out_idx], x[out_idx]), fn = function(v) { Xu <- x; Xu[out_idx] <- v; Prof(Xu, out_tgt, Tdif = -2, Sdif = 1) / 1e9 },
                  method = "L-BFGS-B", lower = rep(0, 3), upper = bar_f_s1[out_idx], control = list(fnscale = -1, maxit = 600))$par
      xn <- x; xn[pair_idx] <- best_p$par; xn[out_idx] <- bo
      if (max(abs(xn - x)) < 5e-6) { x <- xn; break }
      x <- x + 0.5 * (xn - x)
    }
    c(DK = Prof(x, "Den", Tdif = -2, Sdif = 1), PL = Prof(x, "Pol", Tdif = -2, Sdif = 1), SE = Prof(x, "Swe", Tdif = -2, Sdif = 1))
  }
  sym_pay <- list(
    NC = eq_nc_sym$payoffs$NC,
    GC = c(DK = Prof(gc_opt, "Den", Tdif = -2, Sdif = 1), PL = Prof(gc_opt, "Pol", Tdif = -2, Sdif = 1), SE = Prof(gc_opt, "Swe", Tdif = -2, Sdif = 1)),
    C1 = solve_pair_sym(c(1, 2, 4, 5, 7, 8), c(3, 6, 9), "DenPol", "Swe"),
    C2 = solve_pair_sym(c(1, 3, 4, 6, 7, 9), c(2, 5, 8), "DenSwe", "Pol"),
    C3 = solve_pair_sym(c(2, 3, 5, 6, 8, 9), c(1, 4, 7), "PolSwe", "Den")
  )
}
st_sym <- summarize_pfg_stability(sym_pay)

build_simplex_bundle <- function(panel_name, v_N, fr_vec, v_2p, nbs_a, shap_a, pfg_a, nuc_a) {
  poly <- compute_core_simplex_polygon(v_N, fr_vec, v_2p)
  poly$Panel <- panel_name

  pts_raw <- list(
    "Symmetric Nash bargaining" = nbs_a / v_N,
    "Shapley value (complete breakdown)" = shap_a / v_N,
    "Egalitarian core allocation" = pfg_a / v_N,
    "Exact nucleolus" = nuc_a / v_N
  )
  pts_df <- do.call(rbind, lapply(names(pts_raw), function(nm) {
    u <- pts_raw[[nm]]
    xy <- bary_to_xy(u[["DK"]], u[["PL"]], u[["SE"]])
    data.frame(Panel = panel_name, Rule = nm, x = xy$x, y = xy$y,
               u_DK = u[["DK"]], u_PL = u[["PL"]], u_SE = u[["SE"]], stringsAsFactors = FALSE)
  }))

  # Triangle of singleton free-rider bounds (if feasible)
  s_fr <- sum(fr_vec) / v_N
  fr_u <- fr_vec / v_N
  sing_poly <- if (s_fr <= 1) {
    # 3 vertices where two countries get FR and third takes slack
    slack_u <- 1 - s_fr
    u_mat <- rbind(
      c(fr_u[["DK"]] + slack_u, fr_u[["PL"]], fr_u[["SE"]]),
      c(fr_u[["DK"]], fr_u[["PL"]] + slack_u, fr_u[["SE"]]),
      c(fr_u[["DK"]], fr_u[["PL"]], fr_u[["SE"]] + slack_u)
    )
    xy <- bary_to_xy(u_mat[, 1], u_mat[, 2], u_mat[, 3])
    data.frame(Panel = panel_name, x = xy$x, y = xy$y, stringsAsFactors = FALSE)
  } else data.frame(Panel = character(0), x = numeric(0), y = numeric(0))

  # Pairwise boundary line for {DK, PL}: u_SE = 1 - V_DKPL / v_N -> constant y = (sqrt(3)/2)*(1 - v_12/v_N)
  y_dkpl <- (sqrt(3) / 2) * (1 - v_2p[["DKPL"]] / v_N)
  y_df <- data.frame(Panel = panel_name, y_dkpl = y_dkpl, stringsAsFactors = FALSE)

  list(poly = poly, sing = sing_poly, pts = pts_df, pair_line = y_df)
}

sx_list <- list()
for (i in seq_len(nrow(stability_diag))) {
  r <- stability_diag[i, ]
  sc_lbl <- as.character(r$Scenario)
  v_N <- r$GC_Den + r$GC_Pol + r$GC_Swe
  fr_v <- c(DK = r$FR_Den, PL = r$FR_Pol, SE = r$FR_Swe)
  v_2p <- c(DKPL = r$V_DKPL, DKSE = r$V_DKSE, PLSE = r$V_PLSE)
  nbs_a <- c(DK = r$NBS_Alloc_Den, PL = r$NBS_Alloc_Pol, SE = r$NBS_Alloc_Swe)
  shap_a <- c(DK = r$Shapley_Alloc_Den, PL = r$Shapley_Alloc_Pol, SE = r$Shapley_Alloc_Swe)
  pfg_a <- c(DK = r$PFG_Alloc_Den, PL = r$PFG_Alloc_Pol, SE = r$PFG_Alloc_Swe)
  sx_list[[length(sx_list) + 1]] <- build_simplex_bundle(sc_lbl, v_N, fr_v, v_2p, nbs_a, shap_a, pfg_a, pfg_a)
}
sx_list[[length(sx_list) + 1]] <- build_simplex_bundle(
  "Cool, symmetric statutory limit cap",
  st_sym$GC_Total, st_sym$FR, st_sym$V_2P,
  st_sym$NBS_Alloc, st_sym$Shap_Alloc, st_sym$PFG_Alloc, st_sym$Exact_Nuc_Alloc
)

sx_levels_raw <- c(unname(scenario_labels), "Cool, symmetric statutory limit cap")
sx_levels_wrap <- c(
  "Historical\nclimate",
  "Cool and\nhigh-salinity",
  "Warm and\nlow-salinity",
  "Cool, symmetric\nstatutory limit cap"
)
sx_map <- setNames(sx_levels_wrap, sx_levels_raw)
sx_poly <- do.call(rbind, lapply(sx_list, `[[`, "poly")) %>% mutate(Panel = factor(sx_map[Panel], levels = sx_levels_wrap))
sx_sing <- do.call(rbind, lapply(sx_list, `[[`, "sing")) %>% mutate(Panel = factor(sx_map[Panel], levels = sx_levels_wrap))
sx_pts <- do.call(rbind, lapply(sx_list, `[[`, "pts")) %>%
  mutate(
    Panel = factor(sx_map[Panel], levels = sx_levels_wrap),
    Rule = factor(Rule, levels = c(
      "Symmetric Nash bargaining",
      "Shapley value (complete breakdown)",
      "Egalitarian core allocation",
      "Exact nucleolus"
    ))
  )
sx_line <- do.call(rbind, lapply(sx_list, `[[`, "pair_line")) %>% mutate(Panel = factor(sx_map[Panel], levels = sx_levels_wrap))

sx_pal <- c(
  "Symmetric Nash bargaining" = PAL_ACADEMIC[["amber"]],
  "Shapley value (complete breakdown)" = PAL_ACADEMIC[["purple"]],
  "Egalitarian core allocation" = PAL_ACADEMIC[["teal"]],
  "Exact nucleolus" = PAL_ACADEMIC[["navy"]]
)
sx_shp <- c(
  "Symmetric Nash bargaining" = 15,
  "Shapley value (complete breakdown)" = 18,
  "Egalitarian core allocation" = 16,
  "Exact nucleolus" = 8
)

fig3_a <- ggplot() +
  geom_polygon(data = sx_sing, aes(x = x, y = y), fill = "grey92", color = "grey55", linetype = "dotted", linewidth = 0.55) +
  geom_polygon(data = sx_poly, aes(x = x, y = y), fill = PAL_ACADEMIC[["blue"]], alpha = 0.28, color = PAL_ACADEMIC[["navy"]], linewidth = 0.7) +
  geom_hline(data = sx_line, aes(yintercept = y_dkpl), color = PAL_ACADEMIC[["vermilion"]], linetype = "dashed", linewidth = 0.65) +
  geom_point(data = sx_pts, aes(x = x, y = y, color = Rule, shape = Rule), size = 3.1, stroke = 1.0) +
  facet_wrap(~Panel, nrow = 1, scales = "free") +
  scale_color_manual(values = sx_pal) +
  scale_shape_manual(values = sx_shp) +
  scale_y_continuous(labels = function(y) sprintf("%.0f%%", 100 * y / (sqrt(3) / 2))) +
  scale_x_continuous(labels = function(x) sprintf("%.2f", x)) +
  labs(
    title = "Three-country barycentric free-rider core simplex and Proposition 1 nucleolus geometry",
    subtitle = "Shaded blue region: free-rider core; dotted triangle: singleton outsider bounds; dashed vermilion line: bilateral Denmark and Poland coalition boundary",
    x = "Barycentric horizontal coordinate (lower values = larger Denmark payoff share; higher = larger Poland share)",
    y = "Sweden payoff share"
  ) +
  theme_pub() +
  theme_stack_top() +
  theme(
    panel.spacing.x = grid::unit(0.32, "lines"),
    legend.text = element_text(size = 9.4),
    legend.key.width = grid::unit(1.3, "lines")
  ) +
  guides(color = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))

## Fig 1b: Balanced side payments across alternative sharing rules
nbs_cols <- stability_diag %>% select(all_of(c("Scenario", "NBS_Transfer_Den", "NBS_Transfer_Pol", "NBS_Transfer_Swe")))
shapley_cols <- stability_diag %>% select(all_of(c("Scenario", "Shapley_Transfer_Den", "Shapley_Transfer_Pol", "Shapley_Transfer_Swe")))
dshap_cols <- stability_diag %>% select(all_of(c("Scenario", "DeltaShapley_Transfer_Den", "DeltaShapley_Transfer_Pol", "DeltaShapley_Transfer_Swe")))
pfg_cols <- stability_diag %>% select(all_of(c("Scenario", "PFG_Transfer_Den", "PFG_Transfer_Pol", "PFG_Transfer_Swe")))

stack_to_long <- function(df, rule_label) {
  stack_df <- stack(df[, -1])
  data.frame(
    Scenario = rep(df$Scenario, times = ncol(df) - 1),
    Key = stack_df$ind,
    Transfer = stack_df$values,
    Rule = rule_label,
    stringsAsFactors = FALSE
  )
}

rule_levels <- c(
  "Symmetric Nash\nbargaining",
  "Shapley value\n(complete\nbreakdown)",
  "Shapley value\n(bilateral\ncontinuation)",
  "Egalitarian\ncore allocation"
)

fig3b_data <- rbind(
  stack_to_long(nbs_cols, rule_levels[1]),
  stack_to_long(shapley_cols, rule_levels[2]),
  stack_to_long(dshap_cols, rule_levels[3]),
  stack_to_long(pfg_cols, rule_levels[4])
) %>%
  mutate(
    Country = case_when(
      grepl("_Den$", Key) ~ "Denmark",
      grepl("_Pol$", Key) ~ "Poland",
      grepl("_Swe$", Key) ~ "Sweden",
      TRUE ~ Key
    ),
    Country = factor(Country, levels = c("Denmark", "Poland", "Sweden")),
    Rule = factor(Rule, levels = rule_levels),
    Transfer_M = Transfer / 1e6
  )

fig3_b <- ggplot(fig3b_data, aes(x = Country, y = Transfer_M, fill = Country)) +
  geom_col(width = 0.70, alpha = BAR_ALPHA) +
  facet_grid(Rule ~ Scenario) +
  geom_hline(yintercept = 0, linewidth = 0.45, color = "grey25") +
  scale_fill_manual(values = country_palette, drop = FALSE) +
  scale_y_continuous(labels = label_number(accuracy = 1, big.mark = ",")) +
  labs(
    title = "Balanced side payments across alternative sharing rules",
    x = "Country (positive = net recipient, negative = net payer)",
    y = "Net side payment (million 2012 euros)"
  ) +
  theme_pub() +
  theme_stack_bottom() +
  theme(strip.text.y = element_text(size = 7.8, lineheight = 0.88), panel.spacing.y = grid::unit(0.26, "lines"))

fig3 <- (patchwork::free(fig3_a, side = "l") / fig3_b) +
  plot_layout(heights = c(0.88, 1.32)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")", theme = patchwork_tag_theme())
ggsave(file.path(fig_dir, "Fig1_Simplex_and_Side_Payments.png"), fig3, width = 12.6, height = 9.2, dpi = 300)
ggsave(file.path(fig_dir, "Fig1_Simplex_and_Side_Payments.pdf"), fig3, width = 12.6, height = 9.2)

## Fig 2: Simulated spawning stock biomass under non-cooperation and full cooperation
build_x_vector <- function(row_df) {
  c(row_df$Fs_DK, row_df$Fs_PL, row_df$Fs_SE, row_df$Fh_DK, row_df$Fh_PL, row_df$Fh_SE, row_df$Fc_DK, row_df$Fc_PL, row_df$Fc_SE)
}
fig4_solutions <- coalition_solutions %>%
  filter(Structure %in% c(structure_labels[["NC"]], structure_labels[["GC"]])) %>%
  mutate(Structure = droplevels(Structure))
species_labels <- c("Sprat", "Herring", "Cod")
years <- 0:80

fig4_long <- do.call(rbind, lapply(seq_len(nrow(fig4_solutions)), function(i) {
  r <- fig4_solutions[i, ]
  scenario_code <- names(scenario_labels)[as.integer(r$Scenario)]
  params <- SCENARIO_PARAMS[[scenario_code]]
  bio <- simulate_biomass(build_x_vector(r), Td = params$Tdif, Sd = params$Sdif, t_max = 80)
  do.call(rbind, lapply(seq_along(species_labels), function(k) {
    data.frame(Year = years, Biomass = bio[k, ], Species = species_labels[k], Scenario = r$Scenario, Structure = r$Structure, stringsAsFactors = FALSE)
  }))
})) %>%
  mutate(Species = factor(Species, levels = species_labels), Biomass_Mt = Biomass / 1e9)

write.csv(fig4_long %>% select(Scenario, Structure, Species, Year, Biomass_Mt), file.path(results_dir, "Biomass_Trajectories_NC_vs_GC.csv"), row.names = FALSE)

fig4 <- ggplot(fig4_long, aes(x = Year, y = Biomass_Mt, color = Structure, linetype = Structure)) +
  geom_line(linewidth = 1.05) +
  facet_grid(Species ~ Scenario, scales = "free_y") +
  scale_color_manual(values = structure_palette[c("Non-cooperation", "Full cooperation")]) +
  scale_linetype_manual(values = LTY_STRUCTURE[c("Non-cooperation", "Full cooperation")]) +
  scale_x_continuous(breaks = seq(0, 80, by = 20)) +
  labs(
    title = "Simulated spawning stock biomass under non-cooperation and full cooperation",
    x = "Simulation year",
    y = "Spawning stock biomass (million metric tons)"
  ) +
  theme_pub()
ggsave(file.path(fig_dir, "Fig2_Biomass_Trajectories_NC_vs_GC.png"), fig4, width = 10.5, height = 6.5, dpi = 300)
ggsave(file.path(fig_dir, "Fig2_Biomass_Trajectories_NC_vs_GC.pdf"), fig4, width = 10.5, height = 6.5)

## Export Results/Tables Markdown files (Manuscript Table 2 + SI Tables S1 and S5) without abbreviations

table2_ms <- coalition_payoffs %>%
  transmute(
    `Climate regime` = as.character(Scenario),
    `Coalition structure` = as.character(Structure),
    Denmark = format_eur_millions(Denmark_NPV),
    Poland = format_eur_millions(Poland_NPV),
    Sweden = format_eur_millions(Sweden_NPV),
    `Total value` = format_eur_millions(Total_NPV)
  )
write_pipe_table(table2_ms, file.path(tbl_dir, "Table1_Coalition_Payoffs_EUR_millions.md"))

table3_ms <- stability_diag %>%
  transmute(
    `Climate regime` = as.character(Scenario),
    `Cooperative gain` = format_eur_millions(Coop_Surplus),
    `Denmark gain` = format_eur_millions(GC_Den - NC_Den),
    `Poland gain` = format_eur_millions(GC_Pol - NC_Pol),
    `Sweden gain` = format_eur_millions(GC_Swe - NC_Swe),
    `Free-rider core margin` = format_eur_millions(PFG_Core_Slack)
  )
write_pipe_table(table3_ms, file.path(tbl_dir, "Table2_Stability_Diagnostics_EUR_millions.md"))

table4_rows <- list()
for (i in seq_len(nrow(stability_diag))) {
  r <- stability_diag[i, ]
  sc_lbl <- as.character(r$Scenario)
  table4_rows[[length(table4_rows) + 1]] <- data.frame(
    `Climate regime` = sc_lbl,
    `Sharing rule` = "Symmetric Nash bargaining",
    `Denmark transfer` = format_eur_millions(r$NBS_Transfer_Den),
    `Poland transfer` = format_eur_millions(r$NBS_Transfer_Pol),
    `Sweden transfer` = format_eur_millions(r$NBS_Transfer_Swe),
    `Free-rider stable` = ifelse(isTRUE(r$NBS_DeltaCore), "Yes", "No"),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  table4_rows[[length(table4_rows) + 1]] <- data.frame(
    `Climate regime` = sc_lbl,
    `Sharing rule` = "Shapley value (complete breakdown)",
    `Denmark transfer` = format_eur_millions(r$Shapley_Transfer_Den),
    `Poland transfer` = format_eur_millions(r$Shapley_Transfer_Pol),
    `Sweden transfer` = format_eur_millions(r$Shapley_Transfer_Swe),
    `Free-rider stable` = ifelse(isTRUE(r$Shapley_DeltaCore), "Yes", "No"),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  table4_rows[[length(table4_rows) + 1]] <- data.frame(
    `Climate regime` = sc_lbl,
    `Sharing rule` = "Shapley value (bilateral continuation)",
    `Denmark transfer` = format_eur_millions(r$DeltaShapley_Transfer_Den),
    `Poland transfer` = format_eur_millions(r$DeltaShapley_Transfer_Pol),
    `Sweden transfer` = format_eur_millions(r$DeltaShapley_Transfer_Swe),
    `Free-rider stable` = ifelse(isTRUE(r$DeltaShapley_DeltaCore), "Yes", "No"),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  table4_rows[[length(table4_rows) + 1]] <- data.frame(
    `Climate regime` = sc_lbl,
    `Sharing rule` = "Egalitarian core allocation",
    `Denmark transfer` = format_eur_millions(r$PFG_Transfer_Den),
    `Poland transfer` = format_eur_millions(r$PFG_Transfer_Pol),
    `Sweden transfer` = format_eur_millions(r$PFG_Transfer_Swe),
    `Free-rider stable` = ifelse(isTRUE(r$PFG_DeltaCore), "Yes", "No"),
    check.names = FALSE, stringsAsFactors = FALSE
  )
}
table4_ms <- do.call(rbind, table4_rows)
write_pipe_table(table4_ms, file.path(tbl_dir, "Table3_Transfers_EUR_millions.md"))

message("Wrote abbreviation-free Fig1-Fig2, FigS1-FigS2, and baseline summary tables to Results/")

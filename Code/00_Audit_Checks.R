#!/usr/bin/env Rscript
# 00_Audit_Checks.R
# Deterministic cross-checks verifying:
#   1. 15/15 equilibrium optimality, max_dev < 0.05 M EUR, and absence of F == 1.0 or F < 0 corner issues
#   2. Transfer zero-sum balance, Bondareva-Shapley delta-core non-emptiness, and PFG Nucleolus identity
#   3. Exact cell-by-cell match between Results/*.csv / Results/Tables/*.md and Manuscript_Balmar_v3.md (Tables 2-4)
#   4. Exact cell-by-cell match with the single Supporting_Information_Balmar_v3.md (Tables S1-S16) and all figure paths (Fig1-Fig6, FigS1-FigS11)
#   5. Complete and sequential citation of all main Tables 1-4, main Figures 1-6, SI Sections S1-S2, SI Tables S1-S16, and SI Figures S1-S11 in Manuscript_Balmar_v3.md, with zero leftover Appendix sections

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

trim_cells <- function(x) trimws(x, which = "both")

parse_md_table <- function(lines, start_idx) {
  header <- strsplit(lines[start_idx], "\\|")[[1]]
  header <- trim_cells(header[header != ""])
  i <- start_idx + 2
  rows <- list()
  while (i <= length(lines) && grepl("^\\|", lines[i])) {
    parts <- strsplit(lines[i], "\\|")[[1]]
    parts <- trim_cells(parts[parts != ""])
    if (length(parts) == length(header)) rows[[length(rows) + 1]] <- parts
    i <- i + 1
  }
  if (length(rows) == 0) stop("No rows found for table at line ", start_idx)
  df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE, check.names = FALSE)
  names(df) <- header
  df
}

extract_table_after_caption <- function(md_path, caption_regex) {
  lines <- readLines(md_path, warn = FALSE)
  cap_idx <- grep(caption_regex, lines)
  if (length(cap_idx) != 1) stop("Expected 1 match for '", caption_regex, "' in ", md_path, "; got ", length(cap_idx))
  after <- (cap_idx[1] + 1):length(lines)
  header_rel <- which(grepl("^\\|", lines[after]))[1]
  if (is.na(header_rel)) stop("No table after caption '", caption_regex, "'")
  parse_md_table(lines, after[header_rel])
}

parse_pipe_table_file <- function(path) {
  lines <- readLines(path, warn = FALSE)
  parse_md_table(lines, 1L)
}

assert_equal_table <- function(obs, exp, keys, value_cols, table_label) {
  obs_key <- do.call(paste, c(obs[keys], sep = "||"))
  exp_key <- do.call(paste, c(exp[keys], sep = "||"))
  if (length(setdiff(obs_key, exp_key)) > 0 || length(setdiff(exp_key, obs_key)) > 0) {
    stop(table_label, ": key mismatch. obs_only=", paste(setdiff(obs_key, exp_key), collapse = ", "),
         " exp_only=", paste(setdiff(exp_key, obs_key), collapse = ", "))
  }
  exp_index <- match(obs_key, exp_key)
  for (col in value_cols) {
    if (!(col %in% names(obs))) stop(table_label, ": missing column '", col, "' in observed table")
    if (!(col %in% names(exp))) stop(table_label, ": missing column '", col, "' in expected table")
    obs_vals <- trim_cells(obs[[col]])
    exp_vals <- trim_cells(exp[[col]][exp_index])
    bad <- which(obs_vals != exp_vals)
    if (length(bad) > 0) {
      ex <- bad[1]
      stop(table_label, ": mismatch in '", col, "' for ", obs_key[ex], " (obs=", obs_vals[ex], ", exp=", exp_vals[ex], ")")
    }
  }
  invisible(TRUE)
}

solutions <- read.csv("Results/Coalition_Solutions.csv", check.names = FALSE)
stability <- read.csv("Results/Stability_Diagnostics.csv", check.names = FALSE)
legacy_cmp <- read.csv("Results/Legacy_vs_Repaired_Comparison.csv", stringsAsFactors = FALSE)

stopifnot(nrow(solutions) == 15, all(solutions$Converged))
if ("Max_Unilateral_Dev_MEUR" %in% names(solutions)) {
  stopifnot(all(solutions$Max_Unilateral_Dev_MEUR < 0.05))
}
f_mat <- as.matrix(solutions[, c("Fs_DK","Fs_PL","Fs_SE","Fh_DK","Fh_PL","Fh_SE","Fc_DK","Fc_PL","Fc_SE")])
stopifnot(all(f_mat >= 0), all(f_mat < 0.999))

for (sc in unique(stability$Scenario)) {
  r <- stability[stability$Scenario == sc, ]
  stopifnot(abs(r$NBS_Transfer_Den + r$NBS_Transfer_Pol + r$NBS_Transfer_Swe) < 1e-3)
  stopifnot(abs(r$Shapley_Transfer_Den + r$Shapley_Transfer_Pol + r$Shapley_Transfer_Swe) < 1e-3)
  stopifnot(abs(r$DeltaShapley_Transfer_Den + r$DeltaShapley_Transfer_Pol + r$DeltaShapley_Transfer_Swe) < 1e-3)
  stopifnot(abs(r$PFG_Transfer_Den + r$PFG_Transfer_Pol + r$PFG_Transfer_Swe) < 1e-3)
  stopifnot(r$PFG_Core_Slack > 0, isTRUE(r$PFG_FR_Stable), isTRUE(r$Delta_Core_NonEmpty), isTRUE(r$PFG_DeltaCore))
  stopifnot(isTRUE(r$PFG_Is_DeltaNucleolus))
}

# Pillar 1-4 & Sensitivity Empirical / CMIP6 CSV audits
sens_p <- read.csv("Results/Sensitivity_Robustness.csv", stringsAsFactors = FALSE)
mod_p <- read.csv("Results/Modern_Prices_Stability.csv", stringsAsFactors = FALSE)
rs_f <- read.csv("Results/RelativeStability_Frontier.csv", stringsAsFactors = FALSE)
ices_p <- read.csv("Results/ICES_Precautionary_and_PostCollapse.csv", stringsAsFactors = FALSE)
ssp_p <- read.csv("Results/ISIMIP3b_SSP_Stability.csv", stringsAsFactors = FALSE)
cod_clim_p <- read.csv("Results/ISIMIP3b_CodCollapse_Stability.csv", stringsAsFactors = FALSE)
idp_p <- read.csv("Results/ISIMIP3b_IDP_Checkpoints.csv", stringsAsFactors = FALSE)
oecd_p <- read.csv("Results/OECD_Fiscal_and_Subsidy_Distortion.csv", stringsAsFactors = FALSE)

stopifnot(nrow(sens_p) == 45, all(sens_p$Max_Dev_MEUR < 0.05, na.rm = TRUE))
stopifnot(nrow(mod_p) == 24, all(mod_p$Max_Dev_MEUR < 0.05))
stopifnot(nrow(rs_f) == 45, all(rs_f$Eff_Loss_vs_Uncon_Pct >= -1e-6))
stopifnot(nrow(ices_p) == 17, all(ices_p$Max_Dev_MEUR < 0.05))
stopifnot(nrow(ssp_p) == 12, all(ssp_p$Max_Dev_MEUR < 0.05))
stopifnot(nrow(cod_clim_p) == 3, all(cod_clim_p$Max_Dev_MEUR < 0.05))
stopifnot(nrow(idp_p) == 21)
stopifnot(nrow(oecd_p) == 18, all(oecd_p$Max_Dev_MEUR < 0.05))
stopifnot(all(abs(oecd_p$Front15_DK_MEUR_yr + oecd_p$Front15_PL_MEUR_yr + oecd_p$Front15_SE_MEUR_yr) < 1e-5))
stopifnot(all(abs(oecd_p$Escrow81_DK_MEUR_yr + oecd_p$Escrow81_PL_MEUR_yr + oecd_p$Escrow81_SE_MEUR_yr) < 1e-5))
stopifnot(nrow(read.csv("Results/Stochastic_MC_Draws.csv")) == 1200)
stopifnot(nrow(read.csv("Results/Stochastic_Reopt_Check.csv")) == 30)
stopifnot(nrow(read.csv("Results/Parameter_Elasticity_Tornado.csv")) == 54)
stopifnot(nrow(read.csv("Results/Stability_Phase_Grid.csv")) == 150)
stopifnot(nrow(read.csv("Results/ISIMIP3b_IDP_GCM_Band.csv")) == 105)
stopifnot(nrow(read.csv("Results/Cash_Balanced_Horizon_Curves.csv")) == 729)
stopifnot(nrow(read.csv("Results/QuotaSwap_and_CostPrice_Sweep.csv")) == 33)
reg_env <- read.csv("Results/Regional_Baltic_Climate_Envelope.csv")
stopifnot(nrow(reg_env) == 6, all(reg_env$Max_Dev_MEUR < 0.05))
emp_val <- read.csv("Results/Empirical_Validation_and_Joint_Policy.csv", stringsAsFactors = FALSE)
stopifnot(nrow(emp_val) == 61, all(emp_val$Max_Dev_MEUR < 0.05))

# Verify all 18 expected Markdown summary tables exist and are non-empty
expected_tbl_files <- c(
  "Table1_Coalition_Payoffs_EUR_millions.md",
  "Table2_Stability_Diagnostics_EUR_millions.md",
  "Table3_Transfers_EUR_millions.md",
  "Table3_ICES_Precautionary_PostCollapse_Main.md",
  "Table4_OECD_Fiscal_Subsidies_Main.md",
  "Table5_Sensitivity_Robustness.md",
  "Table6_ModernPrices_and_RelativeStability.md",
  "Table8_ISIMIP3b_SSP_IDP.md",
  "Table9_OECD_Fiscal_Subsidies.md",
  "TableS1_Fleet_NPVs_NC_vs_GC_EUR_millions.md",
  "TableS2_Fishing_Mortalities_NC_vs_GC.md",
  "TableS3_Allocations_and_Transfers_EUR_millions.md",
  "TableS4_Core_Verification_EUR_millions.md",
  "TableS6_All_Scenarios_Nucleolus_Audit.md",
  "TableS7_Eurostat_Matched_Prices_Real2012.md",
  "TableS8_QuotaSwap_and_CostPrice_Audit.md",
  "TableS9_EU_Law_Compliance_and_StateAid.md",
  "TableS10_Empirical_Validation_and_Joint_Policy.md"
)
missing_tbls <- expected_tbl_files[!file.exists(file.path(project_dir, "Results", "Tables", expected_tbl_files))]
if (length(missing_tbls) > 0) stop("Missing Results/Tables markdown files: ", paste(missing_tbls, collapse = ", "))
empty_tbls <- expected_tbl_files[file.info(file.path(project_dir, "Results", "Tables", expected_tbl_files))$size == 0]
if (length(empty_tbls) > 0) stop("Empty Results/Tables markdown files: ", paste(empty_tbls, collapse = ", "))
cat("OK: Numerical equilibria, stability invariants, and all 18 Results/Tables/*.md verified\n")

manuscript_path <- file.path(project_dir, "Manuscript_Source", "Manuscript_Balmar_v3.md")
if (file.exists(manuscript_path)) {
  tab2_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "Table1_Coalition_Payoffs_EUR_millions.md"))
  tab3_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "Table3_ICES_Precautionary_PostCollapse_Main.md"))
  tab4_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "Table4_OECD_Fiscal_Subsidies_Main.md"))

  lines <- readLines(manuscript_path, warn = FALSE)
  if (any(grepl("Appendix", lines, ignore.case = TRUE))) {
    stop("Manuscript_Balmar_v3.md still contains 'Appendix' text at lines: ",
         paste(which(grepl("Appendix", lines, ignore.case = TRUE)), collapse = ", "))
  }

  tab2_obs <- extract_table_after_caption(manuscript_path, "\\*\\*Table 2\\.")
  tab3_obs <- extract_table_after_caption(manuscript_path, "\\*\\*Table 3\\.")
  tab4_obs <- extract_table_after_caption(manuscript_path, "\\*\\*Table 4\\.")

  assert_equal_table(tab2_obs, tab2_exp, c("Climate regime", "Coalition structure"), setdiff(names(tab2_exp), c("Climate regime", "Coalition structure")), "Manuscript Table 2")
  assert_equal_table(tab3_obs, tab3_exp, c("Policy or stock setting", "Climate regime"), setdiff(names(tab3_exp), c("Policy or stock setting", "Climate regime")), "Manuscript Table 3")
  assert_equal_table(tab4_obs, tab4_exp, c("Price or subsidy setting", "Climate regime"), setdiff(names(tab4_exp), c("Price or subsidy setting", "Climate regime")), "Manuscript Table 4")

  fig_paths <- character()
  for (ln in lines) {
    if (grepl("^!\\[", ln)) {
      m <- regexec("^!\\[[^\\]]*\\]\\(([^\\)]+)\\)", ln, perl = TRUE)
      g <- regmatches(ln, m)[[1]]
      if (length(g) == 2) fig_paths <- c(fig_paths, g[2])
    }
  }
  missing_figs <- fig_paths[!file.exists(file.path(project_dir, "Manuscript_Source", fig_paths))]
  if (length(missing_figs) > 0) stop("Missing figures in Manuscript_Balmar_v3.md: ", paste(missing_figs, collapse = ", "))
  stopifnot(length(fig_paths) == 6)

  # Verify strict ascending in-text citations of Main Tables 1-4, Main Figures 1-6, SI Sections S1-S2, SI Tables S1-S16, and SI Figures S1-S11
  prose_lines <- lines[!grepl("^\\*\\*Table |^!\\[|^\\|", lines)]
  prose_text <- paste(prose_lines, collapse = "\n")
  first_pos <- function(pat) {
    m <- regexpr(pat, prose_text, perl = TRUE)
    if (m[1] < 0) stop("Missing in-text citation in Manuscript_Balmar_v3.md for pattern: ", pat)
    as.integer(m[1])
  }

  main_tab_pos <- sapply(1:4, function(k) first_pos(paste0("\\bTable ", k, "\\b")))
  main_fig_pos <- sapply(1:6, function(k) first_pos(paste0("\\bFigure ", k, "\\b")))
  si_sec_pos <- sapply(1:2, function(k) first_pos(paste0("Supporting Information Section S", k, "\\b")))
  si_tab_pos <- sapply(1:16, function(k) first_pos(paste0("Supporting Information Tables?[^.\\n]*\\bS", k, "\\b")))
  si_fig_pos <- sapply(1:11, function(k) first_pos(paste0("Supporting Information Figures?[^.\\n]*\\bS", k, "\\b")))

  if (any(diff(main_tab_pos) < 0)) stop("Main Tables 1-4 are not first-cited in ascending order!")
  if (any(diff(main_fig_pos) < 0)) stop("Main Figures 1-6 are not first-cited in ascending order!")
  if (any(diff(si_sec_pos) < 0)) stop("SI Sections S1-S2 are not first-cited in ascending order!")
  if (any(diff(si_tab_pos) < 0)) stop("SI Tables S1-S16 are not first-cited in ascending order! Positions: ", paste(si_tab_pos, collapse = ", "))
  if (any(diff(si_fig_pos) < 0)) stop("SI Figures S1-S11 are not first-cited in ascending order! Positions: ", paste(si_fig_pos, collapse = ", "))

  cat("OK: Manuscript_Balmar_v3.md Tables 2-4, Figures 1-6, and all Main + SI in-text citations verified in strict ascending order\n")
}

si_path <- file.path(project_dir, "Manuscript_Source", "Supporting_Information_Balmar_v3.md")
if (file.exists(si_path)) {
  tabS1_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "Table2_Stability_Diagnostics_EUR_millions.md"))
  tabS2_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "TableS1_Fleet_NPVs_NC_vs_GC_EUR_millions.md"))
  tabS3_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "TableS2_Fishing_Mortalities_NC_vs_GC.md"))

  scenario_map <- c(BS = "Historical climate", S1 = "Cool and high-salinity", S2 = "Warm and low-salinity")
  tabS4_exp <- data.frame(
    `Climate regime` = unname(scenario_map[legacy_cmp$Scenario]),
    `Published non-cooperation` = sprintf("%.1f", legacy_cmp$Pub2019_NC_MEUR),
    `Published full cooperation` = sprintf("%.1f", legacy_cmp$Pub2019_GC_MEUR),
    `Published cooperative gain` = sprintf("%.1f", legacy_cmp$Pub2019_Surplus_MEUR),
    `Published Poland gain without transfer` = ifelse(legacy_cmp$Pub2019_Pol_IR, "Yes", "No"),
    `Repaired non-cooperation` = sprintf("%.1f", legacy_cmp$Repaired_NC_MEUR),
    `Repaired full cooperation` = sprintf("%.1f", legacy_cmp$Repaired_GC_MEUR),
    `Repaired cooperative gain` = sprintf("%.1f", legacy_cmp$Repaired_Surplus_MEUR),
    `Repaired Poland gain without transfer` = ifelse(legacy_cmp$Repaired_Pol_IR, "Yes", "No"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  tabS5_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "Table3_Transfers_EUR_millions.md"))
  tabS6_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "TableS3_Allocations_and_Transfers_EUR_millions.md"))
  tabS7_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "TableS4_Core_Verification_EUR_millions.md"))
  tabS8_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "Table5_Sensitivity_Robustness.md"))
  tabS9_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "TableS6_All_Scenarios_Nucleolus_Audit.md"))
  tabS10_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "TableS7_Eurostat_Matched_Prices_Real2012.md"))
  tabS11_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "Table6_ModernPrices_and_RelativeStability.md"))
  tabS12_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "TableS8_QuotaSwap_and_CostPrice_Audit.md"))
  tabS13_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "Table8_ISIMIP3b_SSP_IDP.md"))
  tabS14_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "Table9_OECD_Fiscal_Subsidies.md"))
  tabS15_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "TableS9_EU_Law_Compliance_and_StateAid.md"))
  tabS16_exp <- parse_pipe_table_file(file.path(project_dir, "Results", "Tables", "TableS10_Empirical_Validation_and_Joint_Policy.md"))

  tabS1_obs <- extract_table_after_caption(si_path, "\\*\\*Table S1\\.")
  tabS2_obs <- extract_table_after_caption(si_path, "\\*\\*Table S2\\.")
  tabS3_obs <- extract_table_after_caption(si_path, "\\*\\*Table S3\\.")
  tabS4_obs <- extract_table_after_caption(si_path, "\\*\\*Table S4\\.")
  tabS5_obs <- extract_table_after_caption(si_path, "\\*\\*Table S5\\.")
  tabS6_obs <- extract_table_after_caption(si_path, "\\*\\*Table S6\\.")
  tabS7_obs <- extract_table_after_caption(si_path, "\\*\\*Table S7\\.")
  tabS8_obs <- extract_table_after_caption(si_path, "\\*\\*Table S8\\.")
  tabS9_obs <- extract_table_after_caption(si_path, "\\*\\*Table S9\\.")
  tabS10_obs <- extract_table_after_caption(si_path, "\\*\\*Table S10\\.")
  tabS11_obs <- extract_table_after_caption(si_path, "\\*\\*Table S11\\.")
  tabS12_obs <- extract_table_after_caption(si_path, "\\*\\*Table S12\\.")
  tabS13_obs <- extract_table_after_caption(si_path, "\\*\\*Table S13\\.")
  tabS14_obs <- extract_table_after_caption(si_path, "\\*\\*Table S14\\.")
  tabS15_obs <- extract_table_after_caption(si_path, "\\*\\*Table S15\\.")
  tabS16_obs <- extract_table_after_caption(si_path, "\\*\\*Table S16\\.")

  assert_equal_table(tabS1_obs, tabS1_exp, c("Climate regime"), setdiff(names(tabS1_exp), c("Climate regime")), "SI Table S1")
  assert_equal_table(tabS2_obs, tabS2_exp, c("Country", "Fleet segment"), setdiff(names(tabS2_exp), c("Country", "Fleet segment")), "SI Table S2")
  assert_equal_table(tabS3_obs, tabS3_exp, c("Country", "Species"), setdiff(names(tabS3_exp), c("Country", "Species")), "SI Table S3")
  assert_equal_table(tabS4_obs, tabS4_exp, c("Climate regime"), setdiff(names(tabS4_exp), c("Climate regime")), "SI Table S4")
  assert_equal_table(tabS5_obs, tabS5_exp, c("Climate regime", "Sharing rule"), setdiff(names(tabS5_exp), c("Climate regime", "Sharing rule")), "SI Table S5")
  assert_equal_table(tabS6_obs, tabS6_exp, c("Climate regime", "Country"), setdiff(names(tabS6_exp), c("Climate regime", "Country")), "SI Table S6")
  assert_equal_table(tabS7_obs, tabS7_exp, c("Climate regime"), setdiff(names(tabS7_exp), c("Climate regime")), "SI Table S7")
  assert_equal_table(tabS8_obs, tabS8_exp, c("Model specification", "Climate regime"), setdiff(names(tabS8_exp), c("Model specification", "Climate regime")), "SI Table S8")
  assert_equal_table(tabS9_obs, tabS9_exp, c("Model scenario", "Climate regime"), setdiff(names(tabS9_exp), c("Model scenario", "Climate regime")), "SI Table S9")
  assert_equal_table(tabS10_obs, tabS10_exp, c("Price series", "Species", "Country"), setdiff(names(tabS10_exp), c("Price series", "Species", "Country")), "SI Table S10")
  assert_equal_table(tabS11_obs, tabS11_exp, c("Market price period", "Climate regime"), setdiff(names(tabS11_exp), c("Market price period", "Climate regime")), "SI Table S11")
  assert_equal_table(tabS12_obs, tabS12_exp, c("Sensitivity block", "Price regime", "Allocation rule", "Exchange bound", "Cost multiplier", "Danish pelagic shift (percent)"), setdiff(names(tabS12_exp), c("Sensitivity block", "Price regime", "Allocation rule", "Exchange bound", "Cost multiplier", "Danish pelagic shift (percent)")), "SI Table S12")
  assert_equal_table(tabS13_obs, tabS13_exp, c("Warming pathway (2025-2100)"), setdiff(names(tabS13_exp), c("Warming pathway (2025-2100)")), "SI Table S13")
  assert_equal_table(tabS14_obs, tabS14_exp, c("Price or subsidy setting", "Climate regime"), setdiff(names(tabS14_exp), c("Price or subsidy setting", "Climate regime")), "SI Table S14")
  assert_equal_table(tabS15_obs, tabS15_exp, c("Country"), setdiff(names(tabS15_exp), c("Country")), "SI Table S15")
  assert_equal_table(tabS16_obs, tabS16_exp, c("Validation block", "Specification", "Climate regime"), setdiff(names(tabS16_exp), c("Validation block", "Specification", "Climate regime")), "SI Table S16")

  si_lines <- readLines(si_path, warn = FALSE)
  si_figs <- character()
  for (ln in si_lines) {
    if (grepl("^!\\[", ln)) {
      m <- regexec("^!\\[[^\\]]*\\]\\(([^\\)]+)\\)", ln, perl = TRUE)
      g <- regmatches(ln, m)[[1]]
      if (length(g) == 2) si_figs <- c(si_figs, g[2])
    }
  }
  missing_si_figs <- si_figs[!file.exists(file.path(project_dir, "Manuscript_Source", si_figs))]
  if (length(missing_si_figs) > 0) stop("Missing figures in Supporting_Information_Balmar_v3.md: ", paste(missing_si_figs, collapse = ", "))
  stopifnot(length(si_figs) == 11)
  cat("OK: Supporting_Information_Balmar_v3.md Tables S1-S16 and Figures S1-S11 verified against Results/\n")
}

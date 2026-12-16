#!/usr/bin/env Rscript
# 00_Run_All.R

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

run_rscript <- function(rel_path) {
  script <- file.path(project_dir, rel_path)
  if (!file.exists(script)) stop("Missing script: ", script)
  cat("\n==> Running: ", rel_path, "\n", sep = "")
  status <- system2("Rscript", args = script)
  if (!identical(status, 0L)) stop("Script failed (exit code ", status, "): ", rel_path)
}

run_pyscript <- function(rel_path) {
  script <- file.path(project_dir, rel_path)
  if (!file.exists(script)) stop("Missing script: ", script)
  cat("\n==> Running Python: ", rel_path, "\n", sep = "")
  status <- system2("python3", args = script)
  if (!identical(status, 0L)) stop("Python script failed (exit code ", status, "): ", rel_path)
}

scripts <- c(
  # Stage 0: Conditional local database / price preparation (runs when source inputs or DB env vars are present)
  if (nzchar(Sys.getenv("EU_QUANT_LAW_DB_ROOT")) || !file.exists("Data/eu_law_mare_compliance_stateaid.csv"))
    "Code/00_Extract_EU_Law_and_Baltic_Market.R" else NULL,
  if (file.exists("Data/eurostat_baltic_prices_annual.csv"))
    "Code/00_Prepare_Matched_Prices.py" else NULL,

  # Stage 1: Baseline coalition game equilibria, bargaining/stability metrics, and time series
  "Code/01_Extract_Coalition_Payoffs.R",
  "Code/02_Bargaining_and_Stability.R",
  "Code/05_TimeSeries_Outputs.R",

  # Stage 2: Structural robustness and empirical policy extensions
  "Code/07_Sensitivity_and_Robustness.R",
  "Code/08_Modern_Prices_and_RelativeStability.R",
  "Code/09_ICES_Precautionary_and_PostCollapse.R",
  "Code/10_ISIMIP3b_Transient_IDP_Stability.R",
  "Code/11_OECD_Subsidies_and_Fiscal_Feasibility.R",

  # Stage 3: Publication figures, tables, consolidated workbooks, and integrity audit
  "Code/03_Visualize_Results.R",
  "Code/06_Visualize_TimeSeries.R",
  "Code/04_Generate_Supporting_Info.R",
  "Code/12_Regenerate_Clean_Figures_and_Tables.R",
  "Code/13_Export_Consolidated_Workbooks.py",
  "Code/00_Audit_Checks.R"
)

for (s in scripts) {
  if (grepl("\\.py$", s)) run_pyscript(s) else run_rscript(s)
}
cat("\nFull Baltic Sea fisheries coalition-stability replication pipeline completed successfully.\n")

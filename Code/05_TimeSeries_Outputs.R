#!/usr/bin/env Rscript
# 05_TimeSeries_Outputs.R
# Simulates 81-year biomass, landings, and discounted cumulative NPV trajectories across all
# 5 coalition structures and 3 climate regimes from Results/Coalition_Solutions.csv,
# writing Results/TimeSeries_SimYears_AllStructures.csv with exact NPV reconciliation check.

suppressPackageStartupMessages({
  library(dplyr)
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

results_dir <- file.path(project_dir, "Results")
solutions <- read.csv(file.path(results_dir, "Coalition_Solutions.csv"), check.names = FALSE)
payoffs <- read.csv(file.path(results_dir, "Coalition_Payoffs.csv"), check.names = FALSE)

structures <- c("NC", "GC", "C1", "C2", "C3")
t_max <- 80
years <- 0:t_max
records <- list()

for (sc in names(SCENARIO_PARAMS)) {
  params <- SCENARIO_PARAMS[[sc]]
  for (st in structures) {
    sol_row <- solutions %>% filter(Scenario == sc, Structure == st) %>% slice(1)
    stopifnot(nrow(sol_row) == 1)
    X <- c(sol_row$Fs_DK, sol_row$Fs_PL, sol_row$Fs_SE, sol_row$Fh_DK, sol_row$Fh_PL, sol_row$Fh_SE, sol_row$Fc_DK, sol_row$Fc_PL, sol_row$Fc_SE)
    ssb <- simulate_biomass(X, Td = params$Tdif, Sd = params$Sdif, t_max = t_max)
    ser <- compute_fleet_series(ssb, X, t_max = t_max)

    biomass_block <- data.frame(
      Scenario = sc, Structure = st,
      Year = rep(years, times = 3),
      Species = rep(c("Sprat", "Herring", "Cod"), each = length(years)),
      Country = "All", Fleet = NA_character_,
      Biomass_Mt = as.numeric(c(ssb[1, ], ssb[2, ], ssb[3, ]) / 1e9),
      Landings_Mt = NA_real_, Profit_EUR = NA_real_, ProfitDisc_EUR = NA_real_, CumNPVDisc_EUR = NA_real_,
      stringsAsFactors = FALSE
    )

    landings_rows <- list()
    profit_rows <- list()
    for (cc in c("DK", "PL", "SE")) {
      s_cc <- ser[[cc]]
      landings_rows[[length(landings_rows) + 1]] <- data.frame(
        Scenario = sc, Structure = st, Year = years, Species = "Sprat", Country = cc, Fleet = NA_character_,
        Biomass_Mt = NA_real_, Landings_Mt = s_cc$Ls / 1e9, Profit_EUR = NA_real_, ProfitDisc_EUR = NA_real_, CumNPVDisc_EUR = NA_real_, stringsAsFactors = FALSE
      )
      landings_rows[[length(landings_rows) + 1]] <- data.frame(
        Scenario = sc, Structure = st, Year = years, Species = "Herring", Country = cc, Fleet = NA_character_,
        Biomass_Mt = NA_real_, Landings_Mt = s_cc$Lh / 1e9, Profit_EUR = NA_real_, ProfitDisc_EUR = NA_real_, CumNPVDisc_EUR = NA_real_, stringsAsFactors = FALSE
      )
      landings_rows[[length(landings_rows) + 1]] <- data.frame(
        Scenario = sc, Structure = st, Year = years, Species = "Cod", Country = cc, Fleet = NA_character_,
        Biomass_Mt = NA_real_, Landings_Mt = s_cc$Lc / 1e9, Profit_EUR = NA_real_, ProfitDisc_EUR = NA_real_, CumNPVDisc_EUR = NA_real_, stringsAsFactors = FALSE
      )

      profit_rows[[length(profit_rows) + 1]] <- data.frame(
        Scenario = sc, Structure = st, Year = years, Species = "All", Country = cc, Fleet = "Pelagic",
        Biomass_Mt = NA_real_, Landings_Mt = NA_real_, Profit_EUR = s_cc$pel_profit, ProfitDisc_EUR = s_cc$pel_disc, CumNPVDisc_EUR = cumsum(s_cc$pel_disc), stringsAsFactors = FALSE
      )
      profit_rows[[length(profit_rows) + 1]] <- data.frame(
        Scenario = sc, Structure = st, Year = years, Species = "All", Country = cc, Fleet = "Cod",
        Biomass_Mt = NA_real_, Landings_Mt = NA_real_, Profit_EUR = s_cc$cod_profit, ProfitDisc_EUR = s_cc$cod_disc, CumNPVDisc_EUR = cumsum(s_cc$cod_disc), stringsAsFactors = FALSE
      )
      profit_rows[[length(profit_rows) + 1]] <- data.frame(
        Scenario = sc, Structure = st, Year = years, Species = "All", Country = cc, Fleet = "Total",
        Biomass_Mt = NA_real_, Landings_Mt = NA_real_, Profit_EUR = s_cc$pel_profit + s_cc$cod_profit, ProfitDisc_EUR = s_cc$pel_disc + s_cc$cod_disc, CumNPVDisc_EUR = cumsum(s_cc$pel_disc + s_cc$cod_disc), stringsAsFactors = FALSE
      )
    }
    records[[length(records) + 1]] <- biomass_block
    records[[length(records) + 1]] <- do.call(rbind, landings_rows)
    records[[length(records) + 1]] <- do.call(rbind, profit_rows)
  }
}

out <- bind_rows(records)
out_path <- file.path(results_dir, "TimeSeries_SimYears_AllStructures.csv")
write.csv(out, out_path, row.names = FALSE)

final_cum <- out %>% filter(!is.na(CumNPVDisc_EUR), Fleet == "Total", Year == max(years)) %>% select(Scenario, Structure, Country, CumNPVDisc_EUR)
payoffs_long <- bind_rows(
  payoffs %>% transmute(Scenario, Structure, Country = "DK", NPV_EUR = Denmark_NPV),
  payoffs %>% transmute(Scenario, Structure, Country = "PL", NPV_EUR = Poland_NPV),
  payoffs %>% transmute(Scenario, Structure, Country = "SE", NPV_EUR = Sweden_NPV)
)
joined <- final_cum %>% left_join(payoffs_long, by = c("Scenario", "Structure", "Country"))
max_rel_err <- max(abs(joined$CumNPVDisc_EUR - joined$NPV_EUR) / pmax(1, abs(joined$NPV_EUR)))
stopifnot(max_rel_err < 1e-9)
message("Wrote time-series outputs to: ", out_path, " (max_rel_err=", signif(max_rel_err, 4), ")")

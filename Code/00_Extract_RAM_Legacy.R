#!/usr/bin/env Rscript
# 00_Extract_RAM_Legacy.R
# Extracts historical physical SSB (tonnes) and F for Baltic cod, sprat, and herring
# from local RAM Legacy Stock Assessment Database v4.44 into Data/ram_baltic_ssb.csv.

get_script_path <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) return(normalizePath(sub("^--file=", "", file_arg[1])))
  NULL
}
sp <- get_script_path()
if (!is.null(sp)) setwd(normalizePath(file.path(dirname(sp), "..")))

ram_path <- Sys.getenv("RAM_LEGACY_RDS_PATH", unset = file.path("external_data", "RAM_Legacy", "v4.44.rds"))
if (!file.exists(ram_path)) {
  stop(
    "RAM Legacy v4.44 RDS file not found at '", ram_path,
    "'. Set environment variable RAM_LEGACY_RDS_PATH to your local v4.44.rds file."
  )
}
d <- readRDS(ram_path)
ts <- d$timeseries_values_views
bp <- d$bioparams_values_views

stocks <- c("CODBA2532", "SPRAT22-32", "HERR2529-32")
out <- ts[ts$stockid %in% stocks & !is.na(ts$SSB), c("stockid", "year", "SSB", "TC", "F")]
out <- out[order(out$stockid, out$year), ]
dir.create("Data", showWarnings = FALSE, recursive = TRUE)
write.csv(out, "Data/ram_baltic_ssb.csv", row.names = FALSE)

bp_sub <- bp[bp$stockid %in% stocks, intersect(names(bp), c("stockid", "SSBmsy", "Bmsy", "Blim", "Bpa", "Fmsy"))]
write.csv(bp_sub, "Data/ram_baltic_bioparams.csv", row.names = FALSE)
cat(sprintf("Wrote Data/ram_baltic_ssb.csv (%d rows) and Data/ram_baltic_bioparams.csv\n", nrow(out)))


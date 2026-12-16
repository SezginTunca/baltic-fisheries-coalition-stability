#!/usr/bin/env Rscript
# 00_Extract_EU_Law_and_Baltic_Market.R
# Extracts EU Quantitative Law Database (Fjelstul euip, eusa, evoeu) records for
# Directorate-General for Maritime Affairs and Fisheries (DG MARE) infringement cases,
# fisheries State-aid schemes & NACE 03 awards across Denmark, Poland, and Sweden, and
# Common Fisheries Policy / Baltic Multiannual Plan statutory CELEX anchors.

suppressPackageStartupMessages({
  library(dplyr)
})

get_script_path <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) return(normalizePath(sub("^--file=", "", file_arg[1])))
  NULL
}
sp <- get_script_path()
if (!is.null(sp)) setwd(normalizePath(file.path(dirname(sp), "..")))

dir.create("Data", recursive = TRUE, showWarnings = FALSE)
dir.create("Results/Tables", recursive = TRUE, showWarnings = FALSE)

db_root <- Sys.getenv("EU_QUANT_LAW_DB_ROOT", unset = file.path("external_data", "EU_Quant_Law_Databases"))
if (!dir.exists(db_root)) {
  stop(
    "EU Quantitative Law Database directory not found at '", db_root,
    "'. Set environment variable EU_QUANT_LAW_DB_ROOT to a local copy of the Fjelstul euip/eusa/evoeu archive."
  )
}

e_ip <- new.env()
load(file.path(db_root, "euip", "data", "cases.RData"), envir = e_ip)
e_sa_c <- new.env()
load(file.path(db_root, "eusa", "data", "cases.RData"), envir = e_sa_c)
e_sa_a <- new.env()
load(file.path(db_root, "eusa", "data", "awards.RData"), envir = e_sa_a)
e_ev <- new.env()
load(file.path(db_root, "evoeu", "data", "nodes.RData"), envir = e_ev)

# Verify statutory CELEX existence in evoeu
celex_check <- e_ev$nodes[e_ev$nodes$celex %in% c("32007R1098", "32013R1380", "32014R0508"), ]
stopifnot(nrow(celex_check) == 3)

countries <- c("Denmark", "Poland", "Sweden")
rows <- list()

for (cn in countries) {
  ip_sub <- e_ip$cases[
    grepl("Maritime|Fish|MARE", e_ip$cases$department, ignore.case = TRUE) &
      e_ip$cases$member_state == cn,
  ]
  sa_sub <- e_sa_c$cases[
    grepl("MARE", e_sa_c$cases$department_code, ignore.case = TRUE) &
      e_sa_c$cases$member_state == cn,
  ]
  aw_sub <- e_sa_a$awards[
    e_sa_a$awards$member_state == cn &
      grepl("^03|Fish|Aquacult", paste(e_sa_a$awards$nace_code, e_sa_a$awards$nace_description), ignore.case = TRUE),
  ]

  ip_yrs <- if (nrow(ip_sub) > 0) sprintf("%d-%d", min(ip_sub$case_year), max(ip_sub$case_year)) else "None"
  sa_yrs <- if (nrow(sa_sub) > 0) sprintf("%d-%d", min(sa_sub$notification_year), max(sa_sub$notification_year)) else "None"

  aw_n <- nrow(aw_sub)
  aw_sum_meur <- if (aw_n > 0) sum(aw_sub$amount_euros, na.rm = TRUE) / 1e6 else 0.0
  aw_med_keur <- if (aw_n > 0) median(aw_sub$amount_euros, na.rm = TRUE) / 1e3 else 0.0

  # Summarize top instrument among awards (or National scheme if N_Awards==0)
  top_inst <- if (aw_n > 0) {
    tb <- sort(table(aw_sub$aid_instrument), decreasing = TRUE)
    top_nm <- names(tb)[1]
    paste0(toupper(substr(top_nm, 1, 1)), substr(top_nm, 2, nchar(top_nm)))
  } else {
    "Fisheries scheme decisions (no NACE 03 award disclosures)"
  }

  # Legal/institutional summary
  rows[[length(rows) + 1]] <- data.frame(
    Country = cn,
    Infringement_Cases = nrow(ip_sub),
    Infringement_Years = ip_yrs,
    State_Aid_Schemes = nrow(sa_sub),
    State_Aid_Years = sa_yrs,
    Disclosed_Awards_N = aw_n,
    Disclosed_Aid_MEUR = round(aw_sum_meur, 2),
    Median_Award_kEUR = round(aw_med_keur, 1),
    Primary_Aid_Instrument = top_inst,
    stringsAsFactors = FALSE
  )
}

out_df <- bind_rows(rows)
write.csv(out_df, "Data/eu_law_mare_compliance_stateaid.csv", row.names = FALSE)

# Write abbreviation-free pipe table (corresponds to Supporting Information Table S15)
tab_eu_law <- data.frame(
  Country = out_df$Country,
  `Fisheries infringement cases` = as.character(out_df$Infringement_Cases),
  `Infringement window` = out_df$Infringement_Years,
  `State-aid schemes` = as.character(out_df$State_Aid_Schemes),
  `Scheme window` = out_df$State_Aid_Years,
  `Disclosed fisheries awards` = as.character(out_df$Disclosed_Awards_N),
  `Total disclosed aid (million euros)` = sprintf("%.2f", out_df$Disclosed_Aid_MEUR),
  `Primary aid instrument` = out_df$Primary_Aid_Instrument,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

write_pipe_table <- function(df, path, align) {
  hdr <- paste0("|", paste(names(df), collapse = "|"), "|")
  align_cell <- function(a) if (a == "left") ":---" else if (a == "right") "---:" else "---"
  sep <- paste0("|", paste(vapply(align, align_cell, character(1)), collapse = "|"), "|")
  rws <- apply(df, 1, function(r) paste0("|", paste(as.character(r), collapse = "|"), "|"))
  writeLines(c(hdr, sep, rws), path)
}

write_pipe_table(
  tab_eu_law,
  "Results/Tables/TableS9_EU_Law_Compliance_and_StateAid.md",
  align = c("left", "right", "left", "right", "left", "right", "right", "left")
)

cat("Wrote Data/eu_law_mare_compliance_stateaid.csv and Results/Tables/TableS9_EU_Law_Compliance_and_StateAid.md\n")

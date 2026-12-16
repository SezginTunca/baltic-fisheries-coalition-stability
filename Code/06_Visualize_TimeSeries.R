#!/usr/bin/env Rscript
# 06_Visualize_TimeSeries.R
# Generates abbreviation-free time-series Supporting Information figures FigS4-FigS7.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(scales)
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

source("Code/00_Plot_Theme.R")

results_dir <- file.path(project_dir, "Results")
fig_dir <- file.path(results_dir, "Figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

ts <- read.csv(file.path(results_dir, "TimeSeries_SimYears_AllStructures.csv"), check.names = FALSE)

scenario_labels <- SCENARIO_LABELS
structure_labels <- STRUCTURE_LABELS
structure_palette <- PAL_STRUCTURE
structure_linetypes <- LTY_STRUCTURE

theme_pub <- theme_balmar

ts <- ts %>%
  mutate(
    Scenario = factor(Scenario, levels = names(scenario_labels), labels = scenario_labels[names(scenario_labels)]),
    Structure = factor(Structure, levels = names(structure_labels), labels = structure_labels[names(structure_labels)])
  )

## Fig S6: Cumulative discounted total value paths (all structures)
cum_total <- ts %>%
  filter(Fleet == "Total", !is.na(CumNPVDisc_EUR), Country %in% c("DK", "PL", "SE")) %>%
  group_by(Scenario, Structure, Year) %>%
  summarise(CumNPVDisc_EUR = sum(CumNPVDisc_EUR), .groups = "drop") %>%
  mutate(CumNPVDisc_Bn = CumNPVDisc_EUR / 1e9)

fig5 <- ggplot(cum_total, aes(x = Year, y = CumNPVDisc_Bn, color = Structure, linetype = Structure)) +
  geom_line(linewidth = 1.05) +
  facet_wrap(~Scenario, nrow = 1) +
  scale_color_manual(values = structure_palette, drop = FALSE) +
  scale_linetype_manual(values = structure_linetypes, drop = FALSE) +
  scale_x_continuous(breaks = seq(0, 80, by = 20)) +
  scale_y_continuous(labels = label_number(accuracy = 0.1)) +
  labs(
    title = "Cumulative discounted fishery net present value across simulation years",
    x = "Simulation year",
    y = "Cumulative net present value (billion 2012 euros)"
  ) +
  theme_pub()
ggsave(file.path(fig_dir, "FigS6_Cumulative_Total_NPV_All_Structures.png"), fig5, width = 10.6, height = 4.4, dpi = 300)
ggsave(file.path(fig_dir, "FigS6_Cumulative_Total_NPV_All_Structures.pdf"), fig5, width = 10.6, height = 4.4)

## Fig S4: Spawning stock biomass paths (all structures)
biomass_ts <- ts %>% filter(!is.na(Biomass_Mt), Country == "All") %>% mutate(Species = factor(Species, levels = c("Sprat", "Herring", "Cod")))
figs2 <- ggplot(biomass_ts, aes(x = Year, y = Biomass_Mt, color = Structure, linetype = Structure)) +
  geom_line(linewidth = 1.0) +
  facet_grid(Species ~ Scenario, scales = "free_y") +
  scale_color_manual(values = structure_palette, drop = FALSE) +
  scale_linetype_manual(values = structure_linetypes, drop = FALSE) +
  scale_x_continuous(breaks = seq(0, 80, by = 20)) +
  labs(
    title = "Simulated spawning stock biomass across all coalition structures",
    x = "Simulation year",
    y = "Spawning stock biomass (million metric tons)"
  ) +
  theme_pub()
ggsave(file.path(fig_dir, "FigS4_Biomass_Trajectories_All_Structures.png"), figs2, width = 10.6, height = 7.2, dpi = 300)
ggsave(file.path(fig_dir, "FigS4_Biomass_Trajectories_All_Structures.pdf"), figs2, width = 10.6, height = 7.2)

## Fig S5: Annual landings paths (all structures)
landings_ts <- ts %>%
  filter(!is.na(Landings_Mt)) %>%
  group_by(Scenario, Structure, Year, Species) %>%
  summarise(Landings_Mt = sum(Landings_Mt), .groups = "drop") %>%
  mutate(Species = factor(Species, levels = c("Sprat", "Herring", "Cod")))
figs3 <- ggplot(landings_ts, aes(x = Year, y = Landings_Mt, color = Structure, linetype = Structure)) +
  geom_line(linewidth = 1.0) +
  facet_grid(Species ~ Scenario, scales = "free_y") +
  scale_color_manual(values = structure_palette, drop = FALSE) +
  scale_linetype_manual(values = structure_linetypes, drop = FALSE) +
  scale_x_continuous(breaks = seq(0, 80, by = 20)) +
  labs(
    title = "Annual fish landings across all coalition structures",
    x = "Simulation year",
    y = "Annual landings (million metric tons)"
  ) +
  theme_pub()
ggsave(file.path(fig_dir, "FigS5_Landings_Trajectories_All_Structures.png"), figs3, width = 10.6, height = 7.2, dpi = 300)
ggsave(file.path(fig_dir, "FigS5_Landings_Trajectories_All_Structures.pdf"), figs3, width = 10.6, height = 7.2)

## Fig S7: Cumulative discounted net present value by country
country_labels <- c(DK = "Denmark", PL = "Poland", SE = "Sweden")
cum_country <- ts %>%
  filter(Fleet == "Total", !is.na(CumNPVDisc_EUR), Country %in% names(country_labels)) %>%
  mutate(
    Country = factor(Country, levels = names(country_labels), labels = country_labels[names(country_labels)]),
    CumNPVDisc_Bn = CumNPVDisc_EUR / 1e9
  )
figs4 <- ggplot(cum_country, aes(x = Year, y = CumNPVDisc_Bn, color = Structure, linetype = Structure)) +
  geom_line(linewidth = 1.0) +
  facet_grid(Country ~ Scenario, scales = "free_y") +
  scale_color_manual(values = structure_palette, drop = FALSE) +
  scale_linetype_manual(values = structure_linetypes, drop = FALSE) +
  scale_x_continuous(breaks = seq(0, 80, by = 20)) +
  scale_y_continuous(labels = label_number(accuracy = 0.1)) +
  labs(
    title = "Cumulative discounted national fishery value across coalition structures",
    x = "Simulation year",
    y = "Cumulative net present value (billion 2012 euros)"
  ) +
  theme_pub()
ggsave(file.path(fig_dir, "FigS7_Cumulative_NPV_ByCountry_All_Structures.png"), figs4, width = 10.6, height = 7.2, dpi = 300)
ggsave(file.path(fig_dir, "FigS7_Cumulative_NPV_ByCountry_All_Structures.pdf"), figs4, width = 10.6, height = 7.2)
message("Wrote abbreviation-free time-series figures.")

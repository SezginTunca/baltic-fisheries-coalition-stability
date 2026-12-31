# Incentive-Compatible Transfers and Flexible Quotas in Baltic Sea Multispecies Fisheries

Replication codebase (`23` core R and Python scripts) and publication figures (`6` main + `11` supplementary figures in PNG and vector PDF) for:

> **Incentive-compatible transfers and flexible quotas turn welfare gains into stable Baltic Sea multispecies fisheries agreements under climate variability**

**Note on data availability:** **Zero datasets, raw empirical extracts, tabular simulation outputs, or manuscript files are redistributed in this repository.** Publication figures (`Results/Figures/`) are shared alongside the replication scripts for reference. All primary biological, climate, market, and policy datasets originate from public international archives and online statistical databases (Eurostat, ICES Stock Assessment Graphs, RAM Legacy Stock Assessment Database, ISIMIP3b CMIP6, OECD Fisheries Support Estimates, Global Fishing Watch, and EU Quantitative Law databases) and can be retrieved locally using the Stage 0 scripts in [`Code/`](Code).

---

## Repository Structure

```text
.
├── .gitignore
├── LICENSE
├── README.md
├── requirements.txt
├── Code/
│   ├── 00_Model_Core.R
│   ├── 00_Solver_Helpers.R
│   ├── 00_Plot_Theme.R
│   ├── 00_Run_All.R
│   ├── 00_Audit_Checks.R
│   ├── 00_Extract_RAM_Legacy.R
│   ├── 00_Extract_EU_Law_and_Baltic_Market.R
│   ├── 00_Fetch_Empirical_Data.py
│   ├── 00_Prepare_Matched_Prices.py
│   ├── 01_Extract_Coalition_Payoffs.R
│   ├── 02_Bargaining_and_Stability.R
│   ├── 03_Visualize_Results.R
│   ├── 04_Generate_Supporting_Info.R
│   ├── 05_TimeSeries_Outputs.R
│   ├── 06_Visualize_TimeSeries.R
│   ├── 07_Sensitivity_and_Robustness.R
│   ├── 08_Modern_Prices_and_RelativeStability.R
│   ├── 09_ICES_Precautionary_and_PostCollapse.R
│   ├── 10_ISIMIP3b_Transient_IDP_Stability.R
│   ├── 11_OECD_Subsidies_and_Fiscal_Feasibility.R
│   ├── 12_Regenerate_Clean_Figures_and_Tables.R
│   ├── 13_Export_Consolidated_Workbooks.py
│   └── 17_Empirical_Validation_and_Joint_Policy.R
└── Results/
    └── Figures/
        ├── Fig1_Simplex_and_Side_Payments.{png,pdf}
        ├── Fig2_Biomass_Trajectories_NC_vs_GC.{png,pdf}
        ├── Fig3_Sensitivity_Phase_Atlas.{png,pdf}
        ├── Fig4_RelativeStability_Frontier.{png,pdf}
        ├── Fig5_ISIMIP3b_Transient_IDP.{png,pdf}
        ├── Fig6_Proposition2_Horizon_and_Fiscal.{png,pdf}
        └── FigS1..FigS11_*.{png,pdf}
```

---

## Publication Figures

All 6 main manuscript figures and 11 supplementary figures are provided in both high-resolution PNG and vector PDF formats in [`Results/Figures/`](Results/Figures):

- **Main figures:** [`Fig1`](Results/Figures/Fig1_Simplex_and_Side_Payments.png) (Simplex & Side Payments), [`Fig2`](Results/Figures/Fig2_Biomass_Trajectories_NC_vs_GC.png) (Biomass Trajectories NC vs. GC), [`Fig3`](Results/Figures/Fig3_Sensitivity_Phase_Atlas.png) (Sensitivity & Phase Atlas), [`Fig4`](Results/Figures/Fig4_RelativeStability_Frontier.png) (Relative Stability Frontier), [`Fig5`](Results/Figures/Fig5_ISIMIP3b_Transient_IDP.png) (ISIMIP3b Transient IDP Stability), [`Fig6`](Results/Figures/Fig6_Proposition2_Horizon_and_Fiscal.png) (Proposition 2 Horizon & Fiscal Feasibility).
- **Supplementary figures:** `FigS1`–`FigS11` in [`Results/Figures/`](Results/Figures).

---

## Software Requirements

- **R (`>= 4.2`)** with packages:
  - `dplyr`
  - `ggplot2`
  - `scales`
  - `patchwork`
  - `ggrepel`
  - `parallel` (base R)
- **Python (`>= 3.10`)** with packages listed in [`requirements.txt`](requirements.txt):
  ```bash
  python3 -m pip install -r requirements.txt
  ```

---

## External Data Sources and Environment Variables

The Stage 0 data-preparation scripts retrieve public records directly from online statistical repositories (Eurostat and ICES Stock Assessment Graphs) and read locally downloaded third-party archives via optional environment variables (defaulting to `./external_data/`):

| Environment Variable | Used By | External Archive / Source |
| :--- | :--- | :--- |
| `RAM_LEGACY_RDS_PATH` | `00_Extract_RAM_Legacy.R` | RAM Legacy Stock Assessment Database v4.44 (`v4.44.rds`) |
| `EU_QUANT_LAW_DB_ROOT` | `00_Extract_EU_Law_and_Baltic_Market.R` | Fjelstul EU Quantitative Law Databases (`euip`, `eusa`, `evoeu`) |
| `ISIMIP_CLIENT_DIR` | `00_Fetch_Empirical_Data.py` | ISIMIP Files data-retrieval helper directory (`isimip_client`) |
| `OECD_FSE_CSV` | `00_Fetch_Empirical_Data.py` | OECD Fisheries Support Estimate (FSE) country panel CSV |
| `GFW_EEZ_CSV` | `00_Fetch_Empirical_Data.py` | Global Fishing Watch EEZ apparent fishing effort CSV |
| `BALTIC_EXTERNAL_DB_ROOT` | `00_Fetch_Empirical_Data.py` | Optional base folder overriding `./external_data` for the three Python paths above |

Public online databases accessed by `Code/00_Fetch_Empirical_Data.py`:
- **Eurostat:** `fish_ld_main` and `fish_ca_atl27` (<https://ec.europa.eu/eurostat/data/database>)
- **ICES Stock Assessment Graphs:** Baltic sprat, herring, and cod summary tables and reference points (<https://www.ices.dk/data/assessment-tools/Pages/stock-assessment-graphs.aspx>)

---

## Running the Pipeline

After populating `Data/` via Stage 0 (using the environment variables above), execute the full modeling, visualization, and verification workflow from the repository root:

```bash
Rscript Code/00_Run_All.R
```

To verify numerical optimality tolerances, zero-sum transfer identities, Bondareva–Shapley core non-emptiness, exact nucleolus checks, and output table integrity independently:

```bash
Rscript Code/00_Audit_Checks.R
```

Incremental solver execution (updating only newly added specifications without re-running completed multi-core sweeps) is supported in scripts `07`, `08`, and `10` when `BALMAR_INCREMENTAL=1`.

---

## Script Reference by Stage

| Stage | Script | Purpose / Outputs Produced (locally in `Data/` and `Results/`) |
| :--- | :--- | :--- |
| **Core Modules** | `00_Model_Core.R` | MAR(1) three-species biological recursion (`simulate_biomass`), fleet NPV/catch/cost engine (`compute_fleet_series`), coalition objective (`Prof`), and Markdown table writer |
| | `00_Solver_Helpers.R` | Multistart best-response Nash solver (`solve_regime_equilibria`), exact 3-player nucleolus (`compute_exact_3p_nucleolus`), and annually balanced schedules (`compute_cash_balanced_transfers`, `compute_cash_balanced_curve`) |
| | `00_Plot_Theme.R` | Unified colorblind-safe Okabe–Ito palette, canonical factor orderings, barycentric simplex geometry helpers, bilinear phase-surface upsampler, and `theme_balmar()` |
| **Stage 0: ETL** | `00_Extract_RAM_Legacy.R` | Extracts Baltic sprat, herring, and cod SSB/bioparams from RAM Legacy v4.44 into `Data/ram_baltic_*.csv` |
| | `00_Fetch_Empirical_Data.py` | Pulls Eurostat prices, TPW landing volumes, Baltic catch & Area 27 shares, ICES SAG assessments, ISIMIP3b CMIP6 `tos`/`sos` trajectories, and OECD/GFW extracts into `Data/` |
| | `00_Prepare_Matched_Prices.py` | Deflates Eurostat nominal prices to constant 2012 euros via Euro-area HICP (`Data/eurostat_baltic_prices_matched_real2012.csv`) |
| | `00_Extract_EU_Law_and_Baltic_Market.R` | Summarizes DG MARE infringements, State-aid schemes, and CELEX statutory checks into `Data/eu_law_mare_compliance_stateaid.csv` and `TableS9` |
| **Stage 1: Baseline** | `01_Extract_Coalition_Payoffs.R` | Solves all 15 baseline coalition equilibria (`3` climates × `5` structures), verifies Nash deviations `< 0.05` MEUR, and writes `Coalition_Payoffs.csv`, `Coalition_Solutions.csv`, and `Legacy_vs_Repaired_Comparison.csv` |
| | `02_Bargaining_and_Stability.R` | Computes symmetric Nash bargaining, gamma-Shapley, delta-Shapley, egalitarian core allocation, Bondareva–Shapley core diagnostics, and pairwise nucleolus margins (`Stability_Diagnostics.csv`) |
| | `05_TimeSeries_Outputs.R` | Simulates 81-year biomass, landings, and discounted cumulative NPV paths across all coalition structures (`TimeSeries_SimYears_AllStructures.csv`) |
| **Stage 2: Extensions** | `07_Sensitivity_and_Robustness.R` | Runs deterministic robustness specs, zero-stock diagnostics, 200-draw CRN stochastic MC (open-loop vs. closed-loop HCR), 30-draw re-optimization audit, ±20% parameter elasticity tornado, and 2D stability phase grids |
| | `08_Modern_Prices_and_RelativeStability.R` | Solves HICP-deflated constant-2012-euro contemporary price regimes, Baltic dockside cod-moratorium runs, and CFP quota-exchange flexibility corridors (`eta in [0, 1]`) |
| | `09_ICES_Precautionary_and_PostCollapse.R` | Evaluates unilateral coalition limit floors (`Blim`), symmetric statutory TAC caps, precautionary buffers (`Bpa`), composite 2023–2024 post-collapse stock, and persistent cod collapse bycatch moratorium |
| | `10_ISIMIP3b_Transient_IDP_Stability.R` | Solves transient 2025–2100 CMIP6 pathways (`x0_2024` start, 1° ESM spring SST + linear `-0.4` psu bottom-salinity ramp, forcing sensitivity, cod-collapse climate variant), multi-GCM continuation bands, closed-loop HCR continuation, and the stationary regional Baltic climate envelope |
| | `11_OECD_Subsidies_and_Fiscal_Feasibility.R` | Computes 15-year annually balanced schedules, 81-year escrow benchmarks, continuous Proposition 2 horizon curves (`K = 1..81`), empirical Eurostat SD 22–32 attributed OECD FSE budget comparisons, and cost-subsidy sensitivity |
| | `17_Empirical_Validation_and_Joint_Policy.R` | Runs the 61-game empirical validation suite: joint Art. 16(8) corridors under persistent cod collapse & bycatch moratorium, ICES cod-productivity sweep, Eurostat TPW-weighted / pure-industrial pelagic prices, asymmetric national fleet costs, and OECD S03 fuel-only subsidy sensitivity |
| **Stage 3: Outputs** | `03_Visualize_Results.R` | Generates `Fig1`, `Fig2`, `FigS1`, `FigS2`, `Biomass_Trajectories_NC_vs_GC.csv`, and baseline summary Markdown tables |
| | `06_Visualize_TimeSeries.R` | Generates multi-structure trajectory figures `FigS4`–`FigS7` |
| | `04_Generate_Supporting_Info.R` | Generates `All_Scenarios_Nucleolus_Audit.csv`, `TableS1`–`TableS4`, `TableS6`–`TableS8`, and `FigS3` |
| | `12_Regenerate_Clean_Figures_and_Tables.R` | Generates `Fig3`–`Fig6`, `FigS8`–`FigS11`, Main Tables `3`–`4`, and SI Tables `S8`, `S11`, `S13`, `S14` |
| | `13_Export_Consolidated_Workbooks.py` | Packages `Data/*.csv` and `Results/*.csv` into multi-sheet Excel workbooks locally in `Manuscript_Source/` |
| **Pipeline & Audit** | `00_Run_All.R` | End-to-end master pipeline runner across Stages 0–3 |
| | `00_Audit_Checks.R` | Deterministic cross-check of solver convergence, corner bounds, zero-sum transfer balance, core/nucleolus identities, and output table completeness |

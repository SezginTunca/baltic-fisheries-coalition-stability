#!/usr/bin/env python3
"""
13_Export_Consolidated_Workbooks.py
Consolidates all raw/derived input CSVs (Data/*.csv) and model result CSVs (Results/*.csv)
into two verified multi-sheet Excel replication workbooks in Manuscript_Source/:
  - Manuscript_Source/Input_Data_Consolidated.xlsx
  - Manuscript_Source/Results_Consolidated.xlsx
"""

from __future__ import annotations

from pathlib import Path
import openpyxl
import pandas as pd
from openpyxl.utils import get_column_letter
from openpyxl.styles import Font, PatternFill, Alignment

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "Data"
RESULTS_DIR = ROOT / "Results"
SUB_DIR = ROOT / "Manuscript_Source"
SUB_DIR.mkdir(parents=True, exist_ok=True)


def make_sheet_name(stem: str, used: set[str]) -> str:
    clean = "".join(c if c.isalnum() or c == "_" else "_" for c in stem)
    cand = clean[:31]
    i = 1
    while cand in used:
        suffix = f"_{i}"
        cand = clean[: 31 - len(suffix)] + suffix
        i += 1
    used.add(cand)
    return cand


def write_workbook(csv_paths: list[Path], out_path: Path, dict_title: str, descriptions: dict[str, str]) -> None:
    used_names: set[str] = {dict_title}
    sheet_map = []
    for p in sorted(csv_paths):
        sname = make_sheet_name(p.stem, used_names)
        df = pd.read_csv(p)
        sheet_map.append((p.name, sname, df))

    dict_rows = [
        {
            "Source_File": fname,
            "Sheet_Name": sname,
            "Rows": len(df),
            "Columns": len(df.columns),
            "Column_List": ", ".join(str(c) for c in df.columns),
            "Description": descriptions.get(fname, "Project dataset table"),
        }
        for fname, sname, df in sheet_map
    ]
    dict_df = pd.DataFrame(dict_rows)

    with pd.ExcelWriter(out_path, engine="openpyxl") as writer:
        dict_df.to_excel(writer, sheet_name=dict_title, index=False)
        for _, sname, df in sheet_map:
            df.to_excel(writer, sheet_name=sname, index=False)

        hdr_font = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
        hdr_fill = PatternFill("solid", fgColor="1B2A41")
        for ws in writer.book.worksheets:
            ws.freeze_panes = "A2"
            for cell in ws[1]:
                cell.font = hdr_font
                cell.fill = hdr_fill
                cell.alignment = Alignment(horizontal="center", vertical="center")
            for col_idx, col_cells in enumerate(ws.columns, start=1):
                max_len = max((len(str(c.value)) if c.value is not None else 0) for c in col_cells[:200])
                ws.column_dimensions[get_column_letter(col_idx)].width = min(max(max_len + 3, 12), 48)

    # Verification read-back
    wb = openpyxl.load_workbook(out_path, read_only=True)
    assert len(wb.sheetnames) == len(sheet_map) + 1
    for s in wb.sheetnames:
        assert wb[s].max_row >= 1
    wb.close()
    print(f"Wrote {out_path.name} ({len(sheet_map) + 1} sheets).")


def main() -> None:
    input_desc = {
        "eu_law_mare_compliance_stateaid.csv": "EU Quantitative Law Database (euip, eusa) DG MARE infringement and NACE 03 State-aid records",
        "eurostat_baltic_area27_shares_2015_2024.csv": "Eurostat fish_ca_atl27 2015-2024 Baltic Sea (SD 22-32 & 27.3.d) shares of total Northeast Atlantic (Area 27) catches",
        "eurostat_baltic_catch_shares_2015_2024.csv": "Eurostat fish_ca_atl27 2015-2024 Baltic Area 27.3.d national catch shares",
        "eurostat_baltic_prices_2018_2025.csv": "Summary nominal Eurostat fish_ld_main price series (2018-2025)",
        "eurostat_baltic_prices_annual.csv": "Annual nominal Eurostat fish_ld_main prices by country, species, and destination use",
        "eurostat_baltic_prices_annual_deflated.csv": "Annual Eurostat prices deflated to constant 2012 real euros via Euro-area HICP",
        "eurostat_baltic_prices_matched_real2012.csv": "Matched-period and stress-test contemporary price vectors in constant 2012 real euros",
        "eurostat_landings_volumes_tpw_2020_2024.csv": "Eurostat fish_ld_main 2020-2024 landing volumes (tonnes product weight) by industrial reduction vs human consumption",
        "gfw_baltic_eez_effort.csv": "Global Fishing Watch Baltic EEZ apparent fishing effort context",
        "ices_baltic_assessments.csv": "ICES Stock Assessment Graphs time series for Baltic sprat, herring, and cod",
        "ices_reference_points.csv": "ICES Blim, Bpa, FMSY, and composite 2023-2024 initial biomass calibration",
        "isimip3b_baltic_climate_trajectories.csv": "ISIMIP3b CMIP6 Baltic Sea spring SST and summer salinity anomalies (2025-2100)",
        "oecd_fse_baltic_2008_2022.csv": "OECD Fisheries Support Estimate annual panel (2008-2022)",
        "oecd_fse_baltic_summary.csv": "OECD national public fisheries support budgets (DK, PL, SE)",
        "ram_baltic_bioparams.csv": "RAM Legacy v4.44 Baltic biological reference parameters",
        "ram_baltic_ssb.csv": "RAM Legacy v4.44 Baltic spawning-stock biomass historical series",
    }
    res_desc = {
        "All_Scenarios_Nucleolus_Audit.csv": "Pairwise coalition margins, core membership, egalitarian core transfer (PFG_DK_Tr_MEUR; exact core formula when S_PFG > 0, NBS fallback on empty-core rows in sensitivity/conservation sheets), and exact nucleolus/pre-nucleolus transfer (Exact_Nuc_DK_Tr_MEUR) across all scenarios",
        "Biomass_Trajectories_NC_vs_GC.csv": "81-year deterministic spawning-stock biomass paths under non-cooperation and full cooperation",
        "Cash_Balanced_Horizon_Curves.csv": "Proposition 2 continuous K=1..81 annually balanced transfer margin m(K) and demand ratio Phi(K) curves",
        "Coalition_Payoffs.csv": "Baseline national and aggregate NPVs across all 5 coalition structures and 3 climate regimes",
        "Coalition_Solutions.csv": "Baseline equilibrium partial fishing mortalities and solver diagnostics",
        "Discount_Rate_Sweep.csv": "Common social discount rate sweep (delta = 0.02 to 0.05) across 3 climate regimes",
        "Empirical_Validation_and_Joint_Policy.csv": "Joint Art. 16(8) corridor + cod moratorium equilibria, ICES cod-productivity sweep, Eurostat TPW/asymmetric-cost checks, and OECD S03 fuel-subsidy audit",
        "ICES_Precautionary_and_PostCollapse.csv": "Unilateral coalition Blim, symmetric statutory Blim, Bpa buffer, and composite 2023-2024 stock runs",
        "ISIMIP3b_CodCollapse_Stability.csv": "Persistent Eastern Baltic cod collapse (0.22x productivity) and EU bycatch moratorium under primary 2025-2100 transient warming pathways (x0_2024 start, central -0.4 psu bottom-salinity ramp)",
        "ISIMIP3b_Forcing_Sensitivity.csv": "Transient climate sensitivity across bottom-salinity ramps (0.0, -0.4, -1.0 psu), uncorrected ESM sea-surface salinity stress test, salinity lag timing, and forcing slope perturbations (24 runs, x0_2024 start)",
        "ISIMIP3b_IDP_Checkpoints.csv": "Piecewise open-loop decadal continuation subgames (2025-2085) along GC state initialized at x0_2024 under primary forcing",
        "ISIMIP3b_IDP_GCM_Band.csv": "Individual CMIP6 ESM decadal continuation spread and closed-loop feedback HCR continuation (2025-2085, x0_2024 start)",
        "ISIMIP3b_SSP_Stability.csv": "Full-horizon 2025-2100 transient coalition games across 3 SSPs and 3 uncorrected ISIMIP3b ESMs + ensemble mean (x0_2024 start, central -0.4 psu bottom-salinity ramp, all-GCM Nash checks)",
        "Legacy_vs_Repaired_Comparison.csv": "Comparison of 2019 published benchmark vs repaired BALMAR bioeconomic model",
        "Modern_Prices_Stability.csv": "Coalition stability across HICP-deflated constant-2012-euro contemporary price regimes",
        "OECD_Fiscal_and_Subsidy_Distortion.csv": "Annually balanced 15-year and 81-year escrow transfers vs OECD FSE budgets and subsidy runs",
        "Parameter_Elasticity_Tornado.csv": "Standardized +-20% parameter elasticity sweep across 9 bioeconomic parameter groups and 3 climates",
        "QuotaSwap_and_CostPrice_Sweep.csv": "Proportional vs additive quota exchange corridors and operating-cost multiplier / Danish pelagic price-band sweeps (BS climate)",
        "Regional_Baltic_Climate_Envelope.csv": "Stationary regional Baltic coupled-ocean hydrographic envelope (+1.8 to +3.6 C, -1.0 to 0.0 psu; Meier et al. 2022)",
        "RelativeStability_Frontier.csv": "Quota-swap flexibility frontier (eta = 0 to 1) under historical and matched 2020-2021 prices",
        "Sensitivity_Robustness.csv": "Unified sensitivity table (discounting, additive costs, external fleets, soft refuge, capacity cap, closed-loop HCR)",
        "Stability_Diagnostics.csv": "Baseline NBS, Shapley, delta-Shapley, PFG core allocation, and Bondareva-Shapley diagnostics",
        "Stability_Phase_Grid.csv": "2D coalition stability phase contours (discount wedge x pelagic cap and discount wedge x external mortality)",
        "Stochastic_MC_Draws.csv": "200-draw Common Random Numbers realizations comparing Open-Loop and Closed-Loop Feedback HCR",
        "Stochastic_MC_Summary.csv": "200-draw MAR(1) Monte Carlo summary for Open-Loop and Closed-Loop HCR with Wilson 95% CIs",
        "Stochastic_Reopt_Check.csv": "30-draw full per-realization re-optimized Nash equilibrium audit vs fixed-strategy evaluations",
        "TimeSeries_SimYears_AllStructures.csv": "Annual biomass, landings, and discounted cumulative NPVs across all 5 coalition structures",
        "Zero_Stock_Diagnostics.csv": "Zero-stock year counts and terminal biomass across baseline, smooth-refuge, and closed-loop HCR models",
    }

    # Exclude unused contextual CSVs (e.g., gfw_baltic_eez_effort.csv) so Input_Data_Consolidated contains only datasets actively used in the study
    excluded_inputs = {"gfw_baltic_eez_effort.csv"}
    input_csvs = [p for p in DATA_DIR.glob("*.csv") if p.name not in excluded_inputs]
    write_workbook(input_csvs, SUB_DIR / "Input_Data_Consolidated.xlsx", "Data_Dictionary", input_desc)
    write_workbook(list(RESULTS_DIR.glob("*.csv")), SUB_DIR / "Results_Consolidated.xlsx", "Results_Dictionary", res_desc)


if __name__ == "__main__":
    main()

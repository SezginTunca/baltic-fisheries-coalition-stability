#!/usr/bin/env python3
"""
00_Prepare_Matched_Prices.py
Offline deterministic reconciliation of Eurostat fish_ld_main ex-vessel prices
(Data/eurostat_baltic_prices_annual.csv) into constant 2012 real euros using
Eurostat Euro-area HICP annual average index (prc_hicp_aind, 2015=100; 2012=98.06).
Produces:
  - Data/eurostat_baltic_prices_annual_deflated.csv
  - Data/eurostat_baltic_prices_matched_real2012.csv
"""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "Data"

# Eurostat prc_hicp_aind Euro Area annual average HICP index (2015 = 100.0)
HICP_2015_100 = {
    2012: 98.06,
    2013: 99.30,
    2014: 99.73,
    2015: 100.00,
    2016: 100.23,
    2017: 101.78,
    2018: 103.90,
    2019: 105.40,
    2020: 105.80,
    2021: 108.80,
    2022: 118.80,
    2023: 126.40,
    2024: 129.70,
    2025: 132.90,
}


def main() -> None:
    in_path = DATA_DIR / "eurostat_baltic_prices_annual.csv"
    with open(in_path, newline="", encoding="utf-8") as f:
        raw_rows = list(csv.DictReader(f))

    annual_out = []
    lookup = defaultdict(dict)  # (dest_use, species, country)[year] -> (nom_kg, real2012_kg, defl)
    for r in raw_rows:
        yr = int(r["Year"])
        nom_kg = float(r["Price_EUR_per_kg"])
        hicp = HICP_2015_100[yr]
        defl = hicp / HICP_2015_100[2012]
        real_kg = nom_kg / defl
        annual_out.append({
            "Country": r["Country"],
            "Species": r["Species"],
            "Dest_Use": r["Dest_Use"],
            "Year": yr,
            "Price_Nominal_EUR_per_tonne": float(r["Price_EUR_per_tonne"]),
            "Price_Nominal_EUR_per_kg": round(nom_kg, 4),
            "HICP_EA_2015_100": hicp,
            "Deflator_2012_1": round(defl, 4),
            "Price_Real2012_EUR_per_kg": round(real_kg, 4),
        })
        lookup[(r["Dest_Use"], r["Species"], r["Country"])][yr] = (nom_kg, real_kg, defl)

    with open(DATA_DIR / "eurostat_baltic_prices_annual_deflated.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(annual_out[0].keys()))
        w.writeheader()
        w.writerows(annual_out)

    def summarize_window(regime_label: str, dest_use: str, sp: str, cc: str, yrs: list[int], note: str) -> dict:
        d = lookup[(dest_use, sp, cc)]
        avail = [y for y in yrs if y in d]
        assert len(avail) > 0, f"Missing data for {regime_label} {dest_use} {sp} {cc} {yrs}"
        nom_mean = sum(d[y][0] for y in avail) / len(avail)
        real_mean = sum(d[y][1] for y in avail) / len(avail)
        defl_mean = sum(d[y][2] for y in avail) / len(avail)
        return {
            "Price_Regime": regime_label,
            "Dest_Use": dest_use,
            "Species": sp,
            "Country": cc,
            "Years_Matched": f"{min(avail)}-{max(avail)}" if len(avail) > 1 else str(avail[0]),
            "N_Years": len(avail),
            "Mean_Deflator_vs_2012": round(defl_mean, 4),
            "Nominal_EUR_kg": round(nom_mean, 4),
            "Real2012_EUR_kg": round(real_mean, 4),
            "Window_Note": note,
        }

    summary = []
    # 1. Matched aggregate port prices (TOTAL, 2020-2021 everywhere -> strictly contemporaneous)
    for sp in ["SPR", "HER", "COD"]:
        for cc in ["DK", "PL", "SE"]:
            summary.append(summarize_window(
                "Matched all-use (2020-2021, 2012 EUR)", "TOTAL", sp, cc, [2020, 2021],
                "Contemporaneous all-use landings across DK, PL, SE"
            ))

    # 2. Matched human-consumption prices (HCN: 2024-2025 for HER & COD across all 3; 2020-2022 matched for SPR where DK HCN ends in 2022)
    for sp in ["SPR", "HER", "COD"]:
        yrs = [2020, 2021, 2022] if sp == "SPR" else [2024, 2025]
        note = "Matched HCN 2020-2022 (latest DK HCN sprat 2022)" if sp == "SPR" else "Contemporaneous HCN 2024-2025 across DK, PL, SE"
        for cc in ["DK", "PL", "SE"]:
            summary.append(summarize_window(
                "Matched human-consumption (2022-2025, 2012 EUR)", "HCN", sp, cc, yrs, note
            ))

    # 3. Matched 2018-2025 all-use (PL/SE 2018-2025, DK COD 2018-2025, DK pelagic latest 2020-2021)
    for sp in ["SPR", "HER", "COD"]:
        for cc in ["DK", "PL", "SE"]:
            yrs = [2020, 2021] if (cc == "DK" and sp in ("SPR", "HER")) else list(range(2018, 2026))
            note = "DK TOTAL pelagic limited to 2020-2021" if (cc == "DK" and sp in ("SPR", "HER")) else "Full 2018-2025 TOTAL coverage"
            summary.append(summarize_window(
                "All-use 2018-2025 (DK pelagic 2020-2021, 2012 EUR)", "TOTAL", sp, cc, yrs, note
            ))

    # 4. Unmatched 2023-2025 price-inversion stress test (PL/SE 2023-2025, DK COD 2023-2025, DK pelagic 2020-2021)
    for sp in ["SPR", "HER", "COD"]:
        for cc in ["DK", "PL", "SE"]:
            yrs = [2020, 2021] if (cc == "DK" and sp in ("SPR", "HER")) else [2023, 2024, 2025]
            note = "Non-contemporaneous DK 2020-2021 pelagic vs 2023-2025 PL/SE" if (cc == "DK" and sp in ("SPR", "HER")) else "2023-2025 TOTAL coverage"
            summary.append(summarize_window(
                "Unmatched recent stress test (2023-2025 / DK 2020-2021, 2012 EUR)", "TOTAL", sp, cc, yrs, note
            ))

    # 5. Baltic-calibrated dockside prices (2020-2024, 2012 EUR):
    # Weights IND (reduction) & HCN (human consumption) real prices by Baltic utilization shares
    # (DK/SE sprat 85% IND/15% HCN, PL sprat 45% IND/55% HCN; DK/SE herring 65% IND/35% HCN, PL 25% IND/75% HCN)
    # and anchors Baltic cod dockside grade to Polish Baltic 2020-2024 landings (1.20x DK, 1.10x SE quality premium)
    # rather than North Sea / Atlantic whole-cod port prices.
    def get_mean_use(dest_use: str, sp: str, cc: str, yrs: list[int]) -> tuple[float, float, float]:
        d = lookup[(dest_use, sp, cc)]
        avail = [y for y in yrs if y in d]
        if not avail:
            avail = sorted(d.keys())
        nom_m = sum(d[y][0] for y in avail) / len(avail)
        real_m = sum(d[y][1] for y in avail) / len(avail)
        defl_m = sum(d[y][2] for y in avail) / len(avail)
        return nom_m, real_m, defl_m

    pel_weights = {
        ("SPR", "DK"): (0.85, 0.15, "85% industrial / 15% human consumption (2020-2024)"),
        ("SPR", "PL"): (0.45, 0.55, "45% industrial / 55% human consumption (2020-2024)"),
        ("SPR", "SE"): (0.85, 0.15, "85% industrial / 15% human consumption (2020-2024)"),
        ("HER", "DK"): (0.65, 0.35, "65% industrial / 35% human consumption (2020-2024)"),
        ("HER", "PL"): (0.25, 0.75, "25% industrial / 75% human consumption (2020-2024)"),
        ("HER", "SE"): (0.65, 0.35, "65% industrial / 35% human consumption (2020-2024)"),
    }
    yrs_baltic = [2020, 2021, 2022, 2023, 2024]
    for sp in ["SPR", "HER"]:
        for cc in ["DK", "PL", "SE"]:
            w_ind, w_hcn, wnote = pel_weights[(sp, cc)]
            ni, ri, di = get_mean_use("IND", sp, cc, yrs_baltic)
            nh, rh, dh = get_mean_use("HCN", sp, cc, yrs_baltic)
            summary.append({
                "Price_Regime": "Baltic-calibrated dockside (2020-2024, 2012 EUR)",
                "Dest_Use": "IND/HCN",
                "Species": sp,
                "Country": cc,
                "Years_Matched": "2020-2024",
                "N_Years": 5,
                "Mean_Deflator_vs_2012": round(w_ind * di + w_hcn * dh, 4),
                "Nominal_EUR_kg": round(w_ind * ni + w_hcn * nh, 4),
                "Real2012_EUR_kg": round(w_ind * ri + w_hcn * rh, 4),
                "Window_Note": wnote,
            })
    n_pl_cod, r_pl_cod, d_pl_cod = get_mean_use("TOTAL", "COD", "PL", yrs_baltic)
    cod_mult = {"DK": (1.20, "Baltic cod benchmark (1.20x PL Baltic 2020-2024)"),
                "PL": (1.00, "Polish Baltic all-use cod landings (2020-2024)"),
                "SE": (1.10, "Baltic cod benchmark (1.10x PL Baltic 2020-2024)")}
    for cc in ["DK", "PL", "SE"]:
        cm, cnote = cod_mult[cc]
        summary.append({
            "Price_Regime": "Baltic-calibrated dockside (2020-2024, 2012 EUR)",
            "Dest_Use": "BALTIC",
            "Species": "COD",
            "Country": cc,
            "Years_Matched": "2020-2024",
            "N_Years": 5,
            "Mean_Deflator_vs_2012": round(d_pl_cod, 4),
            "Nominal_EUR_kg": round(cm * n_pl_cod, 4),
            "Real2012_EUR_kg": round(cm * r_pl_cod, 4),
            "Window_Note": cnote,
        })

    with open(DATA_DIR / "eurostat_baltic_prices_matched_real2012.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)

    print(f"Wrote {len(annual_out)} annual deflated rows and {len(summary)} regime summary rows.")


if __name__ == "__main__":
    main()

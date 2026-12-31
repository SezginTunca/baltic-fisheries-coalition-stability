#!/usr/bin/env python3
"""
00_Fetch_Empirical_Data.py
Reproducible ETL script pulling empirical Baltic Sea fisheries, ecological,
climate, and fiscal datasets from external archives and public online databases:
  1. Eurostat (fish_ld_main, fish_ca_atl27) -> prices (2018-2025), TPW landing volumes (2020-2024),
     Baltic Area 27.3.d catch shares, and Baltic SD 22-32 share of Area 27 catches (2015-2024)
  2. ICES Stock Assessment Graphs + local RAM Legacy v4.44 -> assessments, Blim/Bpa/FMSY, 2024 state calibration
  3. ISIMIP3b CMIP6 archive -> multi-GCM CMIP6 Baltic Sea tos & sos (1975-2100)
  4. OECD FSE & GFW local databases -> national subsidies & Baltic EEZ effort context
"""

from __future__ import annotations

import csv
import io
import os
import sys
import time
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import requests

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "Data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

EXT_DB_ROOT = Path(os.environ.get("BALTIC_EXTERNAL_DB_ROOT", ROOT / "external_data"))
ISIMIP_SCRIPTS = Path(os.environ.get("ISIMIP_CLIENT_DIR", EXT_DB_ROOT / "ISIMIP_Workspace" / "scripts"))
OECD_RAW = Path(os.environ.get("OECD_FSE_CSV", EXT_DB_ROOT / "OECD_Workspace" / "data" / "OECD_FSE_Fisheries_Support_Panel_Raw.csv"))
GFW_EEZ = Path(os.environ.get("GFW_EEZ_CSV", EXT_DB_ROOT / "Global_Fishing_Watch_Workspace" / "data" / "GFW_Global_Fishing_Effort_EEZ_Master.csv"))


def fetch_json(url: str, timeout: int = 30) -> dict | list:
    r = requests.get(url, headers={"User-Agent": "BALMAR-v3-ETL/1.0"}, timeout=timeout)
    r.raise_for_status()
    return r.json()


def decode_eurostat_jsonstat(d: dict) -> List[Dict[str, object]]:
    dims = d["dimension"]
    ids = d["id"]
    sizes = d["size"]
    vals = d.get("value", {})
    inv = {k: {v: code for code, v in dims[k]["category"]["index"].items()} for k in ids}

    out = []
    for k_str, val in vals.items():
        rem = int(k_str)
        coords = []
        for s in reversed(sizes):
            coords.append(rem % s)
            rem //= s
        coords.reverse()
        rec = {ids[i]: inv[ids[i]][coords[i]] for i in range(len(ids))}
        rec["value"] = float(val)
        out.append(rec)
    return out


# ---------------------------------------------------------------------------
# 1. EUROSTAT: Ex-vessel prices (2018-2025) & Baltic catches (2015-2024)
# ---------------------------------------------------------------------------
def fetch_eurostat() -> None:
    print("[1/4] Fetching Eurostat fish_ld_main & fish_ca_atl27...")
    u_pr = (
        "https://ec.europa.eu/eurostat/api/dissemination/statistics/1.0/data/fish_ld_main"
        "?geo=DK&geo=PL&geo=SE&species=COD&species=HER&species=SPR"
        "&pres=TOTAL&dest_use=TOTAL&dest_use=HCN&dest_use=IND&natvessr=TOTAL"
        "&unit=EUR_T&sinceTimePeriod=2018"
    )
    recs_pr = decode_eurostat_jsonstat(fetch_json(u_pr))

    price_rows = []
    for r in recs_pr:
        price_rows.append({
            "Country": r["geo"],
            "Species": r["species"],
            "Dest_Use": r["dest_use"],
            "Year": int(r["time"]),
            "Price_EUR_per_tonne": r["value"],
            "Price_EUR_per_kg": round(r["value"] / 1000.0, 4),
        })
    price_rows.sort(key=lambda x: (x["Dest_Use"], x["Species"], x["Country"], x["Year"]))

    with open(DATA_DIR / "eurostat_baltic_prices_annual.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(price_rows[0].keys()))
        w.writeheader()
        w.writerows(price_rows)

    # Summarize TOTAL prices for 2018-2025 mean and 2023-2025 recent mean
    # Note: where DK TOTAL HER/SPR stops in 2021, use latest available TOTAL years (2020-2021)
    by_cs: Dict[Tuple[str, str], List[Tuple[int, float]]] = defaultdict(list)
    for r in price_rows:
        if r["Dest_Use"] == "TOTAL":
            by_cs[(r["Country"], r["Species"])].append((r["Year"], r["Price_EUR_per_kg"]))

    summary_rows = []
    for sp in ["SPR", "HER", "COD"]:
        for cc in ["DK", "PL", "SE"]:
            pts = sorted(by_cs[(cc, sp)])
            mean_all = sum(p for _, p in pts) / len(pts)
            pts_rec = [p for y, p in pts if y >= 2023]
            if pts_rec:
                mean_rec = sum(pts_rec) / len(pts_rec)
                rec_note = f"{min(y for y,_ in pts if y>=2023)}-{max(y for y,_ in pts if y>=2023)}"
            else:
                # Latest available TOTAL years (e.g., 2020-2021 for DK pelagic)
                mean_rec = mean_all
                rec_note = f"latest_TOTAL_{pts[0][0]}-{pts[-1][0]}"
            summary_rows.append({
                "Country": cc,
                "Species": sp,
                "Years_Observed": f"{pts[0][0]}-{pts[-1][0]}",
                "N_Years": len(pts),
                "Mean_2018_2025_EUR_kg": round(mean_all, 4),
                "Recent_2023_2025_EUR_kg": round(mean_rec, 4),
                "Recent_Window_Note": rec_note,
            })

    with open(DATA_DIR / "eurostat_baltic_prices_2018_2025.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    # Catch shares in Baltic Area 27.3.d (2015-2024)
    u_ca = (
        "https://ec.europa.eu/eurostat/api/dissemination/statistics/1.0/data/fish_ca_atl27"
        "?geo=DK&geo=PL&geo=SE&species=COD&species=HER&species=SPR"
        "&fishreg=27_3_D&sinceTimePeriod=2015"
    )
    recs_ca = decode_eurostat_jsonstat(fetch_json(u_ca))
    ca_grid: Dict[Tuple[str, str], List[Tuple[int, float]]] = defaultdict(list)
    for r in recs_ca:
        ca_grid[(r["species"], r["geo"])].append((int(r["time"]), r["value"]))

    ca_rows = []
    for sp in ["SPR", "HER", "COD"]:
        means = {}
        for cc in ["DK", "PL", "SE"]:
            pts = ca_grid[(sp, cc)]
            means[cc] = sum(v for _, v in pts) / len(pts) if pts else 0.0
        tot = sum(means.values())
        assert tot > 0, f"Zero Baltic catch total for {sp}"
        for cc in ["DK", "PL", "SE"]:
            ca_rows.append({
                "Species": sp,
                "Country": cc,
                "Mean_Catch_2015_2024_Tonnes": round(means[cc], 1),
                "Total_3Country_Tonnes": round(tot, 1),
                "RS_Share": round(means[cc] / tot, 6),
            })
        # Normalize exact sum to 1.0
        idx_last = len(ca_rows) - 1
        sum_prev = ca_rows[idx_last - 2]["RS_Share"] + ca_rows[idx_last - 1]["RS_Share"]
        ca_rows[idx_last]["RS_Share"] = round(1.0 - sum_prev, 6)

    with open(DATA_DIR / "eurostat_baltic_catch_shares_2015_2024.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ca_rows[0].keys()))
        w.writeheader()
        w.writerows(ca_rows)

    # Total fishery catches (F00): Baltic Sea (SD 22-32 & 27.3.d) share of Area 27 (2015-2024)
    u_a27 = (
        "https://ec.europa.eu/eurostat/api/dissemination/statistics/1.0/data/fish_ca_atl27"
        "?geo=DK&geo=PL&geo=SE&species=F00"
        "&fishreg=27&fishreg=27_3_B_23&fishreg=27_3_C_22&fishreg=27_3_D"
        "&sinceTimePeriod=2015&untilTimePeriod=2024"
    )
    recs_a27 = decode_eurostat_jsonstat(fetch_json(u_a27))
    a27_by_cfy: Dict[Tuple[str, str, int], float] = defaultdict(float)
    a27_years: Dict[str, set] = defaultdict(set)
    for r in recs_a27:
        yr = int(r["time"])
        a27_by_cfy[(r["geo"], r["fishreg"], yr)] += r["value"]
        a27_years[r["geo"]].add(yr)

    a27_rows = []
    for cc in ["DK", "PL", "SE"]:
        yrs = sorted(a27_years[cc])
        a27_vals = [a27_by_cfy[(cc, "27", y)] for y in yrs if (cc, "27", y) in a27_by_cfy]
        d_vals = [a27_by_cfy[(cc, "27_3_D", y)] for y in yrs if (cc, "27_3_D", y) in a27_by_cfy]
        sd_vals = [
            a27_by_cfy.get((cc, "27_3_B_23", y), 0.0)
            + a27_by_cfy.get((cc, "27_3_C_22", y), 0.0)
            + a27_by_cfy.get((cc, "27_3_D", y), 0.0)
            for y in yrs
        ]
        m_a27 = sum(a27_vals) / len(a27_vals)
        m_d = sum(d_vals) / len(d_vals)
        m_sd = sum(sd_vals) / len(sd_vals)
        a27_rows.append({
            "Country": cc,
            "Window": "2015-2024",
            "Area27_Mean_Tonnes": round(m_a27, 1),
            "Baltic_27_3_d_Mean_Tonnes": round(m_d, 1),
            "Baltic_SD22_32_Mean_Tonnes": round(m_sd, 1),
            "Baltic_27_3_d_Share": round(m_d / m_a27, 6),
            "Baltic_SD22_32_Share": round(m_sd / m_a27, 6),
        })

    with open(DATA_DIR / "eurostat_baltic_area27_shares_2015_2024.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(a27_rows[0].keys()))
        w.writeheader()
        w.writerows(a27_rows)

    # Landing volumes (tonnes product weight, TPW) by utilization (IND vs HCN, 2020-2024)
    u_tpw = (
        "https://ec.europa.eu/eurostat/api/dissemination/statistics/1.0/data/fish_ld_main"
        "?geo=DK&geo=PL&geo=SE&species=COD&species=HER&species=SPR"
        "&pres=TOTAL&dest_use=TOTAL&dest_use=HCN&dest_use=IND&natvessr=TOTAL"
        "&unit=TPW&sinceTimePeriod=2020&untilTimePeriod=2024"
    )
    recs_tpw = decode_eurostat_jsonstat(fetch_json(u_tpw))
    tpw_grid: Dict[Tuple[str, str, str], List[Tuple[int, float]]] = defaultdict(list)
    for r in recs_tpw:
        tpw_grid[(r["species"], r["geo"], r["dest_use"])].append((int(r["time"]), r["value"]))

    tpw_rows = []
    for sp in ["SPR", "HER", "COD"]:
        for cc in ["DK", "PL", "SE"]:
            ind_pts = [v for _, v in tpw_grid[(sp, cc, "IND")]]
            hcn_pts = [v for _, v in tpw_grid[(sp, cc, "HCN")]]
            tot_pts = [v for _, v in tpw_grid[(sp, cc, "TOTAL")]]
            m_ind = sum(ind_pts) / len(ind_pts) if ind_pts else 0.0
            m_hcn = sum(hcn_pts) / len(hcn_pts) if hcn_pts else 0.0
            m_tot = sum(tot_pts) / len(tot_pts) if tot_pts else 0.0
            denom = m_ind + m_hcn
            tpw_rows.append({
                "Species": sp,
                "Country": cc,
                "Window": "2020-2024",
                "IND_Mean_TPW": round(m_ind, 1),
                "HCN_Mean_TPW": round(m_hcn, 1),
                "TOTAL_Mean_TPW": round(m_tot, 1),
                "IND_Share_Observed": round(m_ind / denom, 6) if denom > 0 else 0.0,
                "HCN_Share_Observed": round(m_hcn / denom, 6) if denom > 0 else 0.0,
                "N_Years_IND": len(ind_pts),
                "N_Years_HCN": len(hcn_pts),
            })

    with open(DATA_DIR / "eurostat_landings_volumes_tpw_2020_2024.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(tpw_rows[0].keys()))
        w.writeheader()
        w.writerows(tpw_rows)

    print(
        f"  Saved Eurostat prices ({len(price_rows)} annual rows), "
        f"Baltic catch shares, Area 27 shares ({len(a27_rows)} rows), "
        f"and TPW landing volumes ({len(tpw_rows)} rows)."
    )


# ---------------------------------------------------------------------------
# 2. ICES STOCK ASSESSMENT GRAPHS + RAM LEGACY v4.44: Assessments & Reference Points
# ---------------------------------------------------------------------------
def fetch_ices_and_calibrate() -> None:
    print("[2/4] Fetching ICES SAG Baltic assessments & calibrating with RAM Legacy...")
    stocks = [
        ("Sprat", "spr.27.22-32", 20915, "SPRAT22-32", 465395.9834),
        ("Herring", "her.27.25-2932", 19714, "HERR2529-32", 406165.4010),
        ("Cod", "cod.27.24-32", 18863, "CODBA2532", 208287.0018),
    ]

    # Load RAM Legacy physical SSB (tonnes)
    ram_ssb: Dict[Tuple[str, int], float] = {}
    with open(DATA_DIR / "ram_baltic_ssb.csv") as f:
        for row in csv.DictReader(f):
            ram_ssb[(row["stockid"], int(row["year"]))] = float(row["SSB"])

    assess_rows = []
    ref_rows = []

    for sp_name, ices_code, key, ram_id, kappa_t_per_unit in stocks:
        summ = fetch_json(f"https://sag.ices.dk/SAG_API/api/SummaryTable?assessmentKey={key}")
        rp_list = fetch_json(f"https://sag.ices.dk/SAG_API/api/FishStockReferencePoints?assessmentKey={key}")
        rp = rp_list[0] if isinstance(rp_list, list) and rp_list else {}

        units = summ.get("StockSizeUnits", "")
        lines = summ.get("Lines", [])

        # Compute overlap ratio RAM_SSB_tonnes / ICES_SSB_raw over overlapping years
        ratios = []
        for ln in lines:
            yr = ln.get("Year")
            ssb = ln.get("SSB")
            if yr is not None and ssb is not None and ssb > 0 and (ram_id, int(yr)) in ram_ssb:
                ratios.append(ram_ssb[(ram_id, int(yr))] / float(ssb))

        if "tonnes" in units.lower():
            scale_to_tonnes = 1.0
        else:
            # Median overlap ratio converts Relative / B/Bmsy index into physical tonnes
            ratios_sorted = sorted(ratios)
            scale_to_tonnes = ratios_sorted[len(ratios_sorted) // 2]

        for ln in lines:
            ssb_raw = ln.get("SSB")
            assess_rows.append({
                "Species": sp_name,
                "Stock": ices_code,
                "AssessmentYear": summ.get("AssessmentYear"),
                "Year": ln.get("Year"),
                "SSB_Raw": ssb_raw,
                "SSB_Tonnes_Calibrated": round(float(ssb_raw) * scale_to_tonnes, 1) if ssb_raw is not None else "",
                "F": ln.get("F") if ln.get("F") is not None else "",
                "Catches_Tonnes": ln.get("Catches") if ln.get("Catches") is not None else "",
                "StockSizeUnits": units,
            })

        # Get latest non-null SSB year (2024 or 2025)
        valid_ssb = [ln for ln in lines if ln.get("SSB") is not None]
        # Prefer 2024 if present for cross-stock comparability, else terminal valid year
        yr24 = [ln for ln in valid_ssb if ln.get("Year") == 2024]
        ref_ln = yr24[-1] if yr24 else valid_ssb[-1]
        ssb_2024_t = float(ref_ln["SSB"]) * scale_to_tonnes

        blim_raw = rp.get("Blim")
        bpa_raw = rp.get("Bpa")
        fmsy_raw = rp.get("FMSY")

        blim_t = float(blim_raw) * scale_to_tonnes if blim_raw is not None else ""
        bpa_t = float(bpa_raw) * scale_to_tonnes if bpa_raw is not None else ""

        ref_rows.append({
            "Species": sp_name,
            "ICES_Stock": ices_code,
            "AssessmentKey": key,
            "StockSizeUnits": units,
            "Scale_To_Tonnes": round(scale_to_tonnes, 2),
            "Blim_Raw": blim_raw,
            "Bpa_Raw": bpa_raw,
            "FMSY": fmsy_raw if fmsy_raw is not None else "",
            "Blim_Tonnes": round(blim_t, 1) if blim_t != "" else "",
            "Bpa_Tonnes": round(bpa_t, 1) if bpa_t != "" else "",
            "Init_Year": ref_ln["Year"],
            "SSB_Init_Tonnes": round(ssb_2024_t, 1),
            "BALMAR_Kappa_Tonnes": kappa_t_per_unit,
            "x0_Init_BALMAR": round(ssb_2024_t / kappa_t_per_unit, 6),
        })

    with open(DATA_DIR / "ices_baltic_assessments.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(assess_rows[0].keys()))
        w.writeheader()
        w.writerows(assess_rows)

    with open(DATA_DIR / "ices_reference_points.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ref_rows[0].keys()))
        w.writeheader()
        w.writerows(ref_rows)
    print(f"  Saved ICES assessments ({len(assess_rows)} rows) and calibrated reference points:")
    for rr in ref_rows:
        print(f"    {rr['Species']}: Blim={rr['Blim_Tonnes']} t, Init({rr['Init_Year']})={rr['SSB_Init_Tonnes']} t -> x0={rr['x0_Init_BALMAR']}")


# ---------------------------------------------------------------------------
# 3. ISIMIP3b CMIP6: Multi-GCM Baltic Sea tos & sos (1975-2100)
# ---------------------------------------------------------------------------
def fetch_isimip3b() -> None:
    print("[3/4] Fetching ISIMIP3b CMIP6 Baltic Sea tos & sos from ISIMIP3b archive...")
    if ISIMIP_SCRIPTS.exists() and str(ISIMIP_SCRIPTS) not in sys.path:
        sys.path.insert(0, str(ISIMIP_SCRIPTS))
    try:
        from isimip_client import ISIMIPClient
    except ImportError as exc:
        raise ImportError(
            "Unable to import 'isimip_client'. Install it or set ISIMIP_CLIENT_DIR "
            f"(checked: {ISIMIP_SCRIPTS})."
        ) from exc
    client = ISIMIPClient(timeout=45)
    gcms = ["gfdl-esm4", "ipsl-cm6a-lr", "mpi-esm1-2-hr"]
    scenarios = ["historical", "ssp126", "ssp370", "ssp585"]

    jobs: List[Tuple[str, str, dict]] = []
    for gcm in gcms:
        for sc in scenarios:
            f_tos = client.files(
                simulation_round="ISIMIP3b", product="InputData",
                climate_forcing=gcm, climate_scenario=sc,
                climate_variable="tos", resolution="60arcmin", page_size=5
            )
            f_sos = client.files(
                simulation_round="ISIMIP3b", product="InputData",
                climate_forcing=gcm, climate_scenario=sc,
                climate_variable="sos", resolution="60arcmin", page_size=5
            )
            paths = [x["path"] for x in f_tos.get("results", [])] + [x["path"] for x in f_sos.get("results", [])]
            assert len(paths) == 2, f"Expected 2 files for {gcm} {sc}, got {paths}"
            job = client.select_bbox(
                paths, west=14.0, east=22.0, south=54.0, north=60.0,
                compute_mean=True, output_csv=True, poll=False
            )
            jobs.append((gcm, sc, job))
            print(f"  Queued {gcm} {sc}: id={job.get('id')} status={job.get('status')}")
            time.sleep(0.3)

    # Poll all 12 jobs until finished
    deadline = time.time() + 420
    completed: Dict[Tuple[str, str], dict] = {}
    while len(completed) < len(jobs):
        if time.time() > deadline:
            raise TimeoutError("ISIMIP3b CDO jobs timed out")
        for gcm, sc, job in jobs:
            if (gcm, sc) in completed:
                continue
            cur = client.check_job(job["job_url"])
            st = cur.get("status")
            if st == "finished":
                completed[(gcm, sc)] = cur
                print(f"  Finished {gcm} {sc} ({len(completed)}/{len(jobs)})")
            elif st == "failed":
                raise RuntimeError(f"ISIMIP job failed for {gcm} {sc}: {cur}")
        if len(completed) < len(jobs):
            time.sleep(4)

    # Parse monthly CSVs inside each job's zip -> compute seasonal & annual means
    # Note: BALMAR T_t = spring SST (MAM), S_t = summer/annual salinity (JJA/annual)
    raw_series: Dict[Tuple[str, str, int], Dict[str, float]] = {}
    for (gcm, sc), job in completed.items():
        zip_bytes = requests.get(job["file_url"], timeout=60).content
        zf = zipfile.ZipFile(io.BytesIO(zip_bytes))
        monthly: Dict[str, Dict[Tuple[int, int], float]] = {"tos": {}, "sos": {}}
        for name in zf.namelist():
            if not name.endswith(".csv"):
                continue
            var = "tos" if "_tos_" in name else ("sos" if "_sos_" in name else None)
            if var is None:
                continue
            txt = zf.read(name).decode("utf-8", errors="ignore")
            for ln in txt.splitlines():
                if not ln.strip():
                    continue
                parts = ln.split(",")
                if len(parts) < 2:
                    continue
                dt, val_s = parts[0].strip(), parts[1].strip()
                try:
                    yr = int(dt[:4])
                    mo = int(dt[5:7])
                    val = float(val_s)
                except ValueError:
                    continue
                if var == "tos" and val > 200:
                    val -= 273.15
                monthly[var][(yr, mo)] = val

        years = sorted(set(y for y, _ in monthly["tos"].keys()) & set(y for y, _ in monthly["sos"].keys()))
        for yr in years:
            tos_mam = [monthly["tos"][(yr, m)] for m in (3, 4, 5) if (yr, m) in monthly["tos"]]
            tos_ann = [monthly["tos"][(yr, m)] for m in range(1, 13) if (yr, m) in monthly["tos"]]
            sos_jja = [monthly["sos"][(yr, m)] for m in (6, 7, 8) if (yr, m) in monthly["sos"]]
            sos_ann = [monthly["sos"][(yr, m)] for m in range(1, 13) if (yr, m) in monthly["sos"]]
            raw_series[(gcm, sc, yr)] = {
                "tos_mam": sum(tos_mam) / len(tos_mam),
                "tos_ann": sum(tos_ann) / len(tos_ann),
                "sos_jja": sum(sos_jja) / len(sos_jja),
                "sos_ann": sum(sos_ann) / len(sos_ann),
            }

    # Historical baseline (1975-2010 matching BALMAR BS period) per GCM
    hist_base: Dict[str, Dict[str, float]] = {}
    for gcm in gcms:
        yrs_h = [y for y in range(1975, 2011) if (gcm, "historical", y) in raw_series]
        hist_base[gcm] = {
            k: sum(raw_series[(gcm, "historical", y)][k] for y in yrs_h) / len(yrs_h)
            for k in ("tos_mam", "tos_ann", "sos_jja", "sos_ann")
        }
        print(f"  {gcm} hist(1975-2010) base: T_mam={hist_base[gcm]['tos_mam']:.2f} C, S_ann={hist_base[gcm]['sos_ann']:.3f} psu")

    out_rows = []
    for sc in ["ssp126", "ssp370", "ssp585"]:
        for yr in range(2025, 2101):
            for gcm in gcms:
                rec = raw_series[(gcm, sc, yr)]
                hb = hist_base[gcm]
                out_rows.append({
                    "GCM": gcm,
                    "Scenario": sc.upper(),
                    "Year": yr,
                    "T_MAM_C": round(rec["tos_mam"], 4),
                    "S_JJA_psu": round(rec["sos_jja"], 4),
                    "dT_MAM_C": round(rec["tos_mam"] - hb["tos_mam"], 4),
                    "dT_Ann_C": round(rec["tos_ann"] - hb["tos_ann"], 4),
                    "dS_JJA_psu": round(rec["sos_jja"] - hb["sos_jja"], 4),
                    "dS_Ann_psu": round(rec["sos_ann"] - hb["sos_ann"], 4),
                })

    # Add Multi-GCM Ensemble Mean rows
    for sc in ["ssp126", "ssp370", "ssp585"]:
        for yr in range(2025, 2101):
            sub = [r for r in out_rows if r["Scenario"] == sc.upper() and r["Year"] == yr and r["GCM"] in gcms]
            out_rows.append({
                "GCM": "ENSEMBLE_MEAN",
                "Scenario": sc.upper(),
                "Year": yr,
                "T_MAM_C": round(sum(r["T_MAM_C"] for r in sub) / len(sub), 4),
                "S_JJA_psu": round(sum(r["S_JJA_psu"] for r in sub) / len(sub), 4),
                "dT_MAM_C": round(sum(r["dT_MAM_C"] for r in sub) / len(sub), 4),
                "dT_Ann_C": round(sum(r["dT_Ann_C"] for r in sub) / len(sub), 4),
                "dS_JJA_psu": round(sum(r["dS_JJA_psu"] for r in sub) / len(sub), 4),
                "dS_Ann_psu": round(sum(r["dS_Ann_psu"] for r in sub) / len(sub), 4),
            })

    with open(DATA_DIR / "isimip3b_baltic_climate_trajectories.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    print(f"  Saved ISIMIP3b trajectories ({len(out_rows)} rows).")


# ---------------------------------------------------------------------------
# 4. OECD FSE & GLOBAL FISHING WATCH BALTIC CONTEXT
# ---------------------------------------------------------------------------
def extract_oecd_and_gfw() -> None:
    print("[4/4] Extracting OECD FSE (DNK/POL/SWE) & GFW Baltic EEZ effort...")
    if not OECD_RAW.is_file():
        raise FileNotFoundError(
            f"OECD FSE CSV not found at {OECD_RAW}. Set OECD_FSE_CSV or BALTIC_EXTERNAL_DB_ROOT."
        )
    if not GFW_EEZ.is_file():
        raise FileNotFoundError(
            f"GFW EEZ effort CSV not found at {GFW_EEZ}. Set GFW_EEZ_CSV or BALTIC_EXTERNAL_DB_ROOT."
        )
    USD_TO_EUR = 0.89  # 2015-2022 average EUR/USD reference conversion
    cap_cats = {"S01", "S02", "S03", "S04", "S05", "S07"}
    mgmt_cats = {"S09", "S10", "S11", "S12", "S13", "S15", "S16"}

    raw_out = []
    by_cy: Dict[Tuple[str, int], Dict[str, float]] = defaultdict(lambda: {"cap": 0.0, "mgmt": 0.0, "other": 0.0, "total": 0.0})
    with open(OECD_RAW) as f:
        for row in csv.DictReader(f):
            if row["REF_AREA"] in ("DNK", "POL", "SWE") and row["UNIT_MEASURE"] == "USD" and row["Value"]:
                yr = int(row["Year"])
                val_usd = float(row["Value"])
                cat = row["SUPPORT_CAT"]
                raw_out.append({
                    "Country": {"DNK": "DK", "POL": "PL", "SWE": "SE"}[row["REF_AREA"]],
                    "ISO3": row["REF_AREA"],
                    "Year": yr,
                    "Support_Cat": cat,
                    "Support_Cat_Name": row["SUPPORT_CAT_name"],
                    "Support_Pol": row["SUPPORT_POL"],
                    "Value_USD": val_usd,
                    "Value_EUR": round(val_usd * USD_TO_EUR, 2),
                })
                if cat in cap_cats:
                    by_cy[(row["REF_AREA"], yr)]["cap"] += val_usd
                elif cat in mgmt_cats:
                    by_cy[(row["REF_AREA"], yr)]["mgmt"] += val_usd
                else:
                    by_cy[(row["REF_AREA"], yr)]["other"] += val_usd
                by_cy[(row["REF_AREA"], yr)]["total"] += val_usd

    with open(DATA_DIR / "oecd_fse_baltic_2008_2022.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(raw_out[0].keys()))
        w.writeheader()
        w.writerows(raw_out)

    # Summarize 2015-2022 average annual support per country (EUR millions/yr)
    sum_rows = []
    for iso3, cc in [("DNK", "DK"), ("POL", "PL"), ("SWE", "SE")]:
        yrs = sorted(y for (a, y) in by_cy if a == iso3 and y >= 2015)
        cap_m = sum(by_cy[(iso3, y)]["cap"] for y in yrs) / len(yrs) * USD_TO_EUR / 1e6
        mgmt_m = sum(by_cy[(iso3, y)]["mgmt"] for y in yrs) / len(yrs) * USD_TO_EUR / 1e6
        tot_m = sum(by_cy[(iso3, y)]["total"] for y in yrs) / len(yrs) * USD_TO_EUR / 1e6
        sum_rows.append({
            "Country": cc,
            "ISO3": iso3,
            "Window": f"{min(yrs)}-{max(yrs)}",
            "N_Years": len(yrs),
            "Cap_CostReducing_MEUR_yr": round(cap_m, 2),
            "Mgmt_Services_MEUR_yr": round(mgmt_m, 2),
            "Total_FSE_MEUR_yr": round(tot_m, 2),
            "Cap_Share_Pct": round(100.0 * cap_m / tot_m, 1) if tot_m > 0 else 0.0,
        })

    with open(DATA_DIR / "oecd_fse_baltic_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sum_rows[0].keys()))
        w.writeheader()
        w.writerows(sum_rows)

    # GFW Baltic EEZ effort extract
    gfw_out = []
    with open(GFW_EEZ) as f:
        for row in csv.DictReader(f):
            if row.get("sovereign_iso") in ("DNK", "POL", "SWE") and row.get("fao_area") == "27":
                gfw_out.append(row)
    if gfw_out:
        with open(DATA_DIR / "gfw_baltic_eez_effort.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(gfw_out[0].keys()))
            w.writeheader()
            w.writerows(gfw_out)
    print(f"  Saved OECD FSE ({len(raw_out)} rows) and GFW Baltic EEZ ({len(gfw_out)} rows).")


if __name__ == "__main__":
    fetch_eurostat()
    fetch_ices_and_calibrate()
    fetch_isimip3b()
    extract_oecd_and_gfw()
    print("ETL completed successfully.")

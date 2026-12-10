"""Write the small tables the dashboard (project 11) reads from outputs/.

fit.py already writes return_periods.csv in the dashboard's format, this covers
stations.csv, annual_max.csv, trend.csv and fit_stats.csv. Run after fit.py.
"""
from pathlib import Path

import numpy as np
import pandas as pd

import flood_stats as fs
from fit import NAMES, SERIES, LABELS

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
OUT = ROOT / "outputs"


def main():
    stations, annual, trend = [], [], []
    for series_id, (hydat_id, start) in SERIES.items():
        meta = pd.read_csv(RAW / f"{hydat_id}_metadata.csv").iloc[0]
        ams = pd.read_csv(PROC / f"{hydat_id}_annual_max.csv")
        if start:
            ams = ams[ams.year >= start]
        stations.append(dict(
            station_id=series_id, hydat_station=hydat_id, station_name=NAMES[series_id],
            province=meta["Province"], drainage_area_km2=meta["Gross Drainage Area (km2)"],
            effective_drainage_area_km2=meta["Effective Drainage Area (km2)"],
            latitude=meta["Latitude"], longitude=meta["Longitude"],
            regulation=meta["Regulation"], record_start=int(ams.year.min()),
            record_end=int(ams.year.max()), n_years=len(ams),
        ))
        annual.append(pd.DataFrame(dict(
            station_id=series_id, water_year=ams.year, peak_flow_m3s=ams.peak_cms,
            peak_date=ams.peak_date, hydat_flag=ams.peak_flag.fillna(""),
        )))
        q = ams.peak_cms.to_numpy()
        n = len(q)
        S, z, p, sen = fs.mann_kendall(q)
        _, p_hr, _ = fs.mann_kendall_hamed_rao(q)
        t_cp, _, p_pt = fs.pettitt(q)
        trend.append(dict(
            station_id=series_id, mk_tau=round(S / (n * (n - 1) / 2), 3), mk_p_value=round(p, 4),
            mk_p_value_hamed_rao=round(p_hr, 4), sen_slope_m3s_per_yr=round(sen, 2),
            pettitt_change_after=int(ams.year.iloc[t_cp]), pettitt_p_value=round(p_pt, 4),
        ))

    pd.DataFrame(stations).to_csv(OUT / "stations.csv", index=False)
    pd.concat(annual).to_csv(OUT / "annual_max.csv", index=False)
    pd.DataFrame(trend).to_csv(OUT / "trend.csv", index=False)

    summary = pd.read_csv(OUT / "fit_summary.csv")
    fit_stats = pd.DataFrame(dict(
        station_id=summary.station, distribution=summary.fit.map(LABELS), fit=summary.fit,
        ad_stat=summary.ad_stat, ad_p=summary.ad_p, ks_stat=summary.ks_stat, ks_p=summary.ks_p,
        loglik=summary.loglik, aic=summary.aic, params=summary.params, preferred=summary.preferred,
    ))
    fit_stats.to_csv(OUT / "fit_stats.csv", index=False)
    print(pd.DataFrame(trend).to_string(index=False))


if __name__ == "__main__":
    main()

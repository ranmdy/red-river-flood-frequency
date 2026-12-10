"""Build the annual maximum series from the daily HYDAT flows and check it.

For each calendar year I take the max daily mean discharge, then check:
  - how many days are missing, and whether the gap falls in the spring flood window
  - that it agrees with the annual max HYDAT itself publishes (ANNUAL_STATISTICS)
  - how much of the record carries an estimated (E), ice (B) or other flag

Years where the flood window is badly gapped get dropped, everything is logged
to data/processed/<station>_record_check.csv so the choices can be audited.
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"

# Prairie floods here are snowmelt driven, peaks land between late March and June.
# A year missing more than 10% of this window could have missed its peak.
FLOOD_WINDOW = ("03-15", "07-31")
MAX_WINDOW_GAP = 0.10


def build(station):
    daily = pd.read_csv(RAW / f"{station}_daily.csv", parse_dates=["DATE"])
    daily["year"] = daily.DATE.dt.year
    annual_stats = pd.read_csv(RAW / f"{station}_annual_stats.csv")
    hydat_max = (annual_stats[annual_stats.DATA_TYPE_EN == "Discharge"]
                 .assign(year=lambda d: d.IDENTIFIER.str.split(".").str[1].astype(int))
                 .set_index("year")[["MAX_VALUE", "MAX_DATE", "MAX_SYMBOL_EN"]])

    rows = []
    for year, d in daily.groupby("year"):
        q = d.set_index("DATE").DISCHARGE
        window = q[f"{year}-{FLOOD_WINDOW[0]}":f"{year}-{FLOOD_WINDOW[1]}"]
        n_window_days = (pd.Timestamp(f"{year}-{FLOOD_WINDOW[1]}") - pd.Timestamp(f"{year}-{FLOOD_WINDOW[0]}")).days + 1
        window_gap = 1 - window.notna().sum() / n_window_days
        days_in_year = 366 if pd.Timestamp(f"{year}-12-31").dayofyear == 366 else 365
        if q.notna().sum() == 0:
            rows.append(dict(year=year, days_with_flow=0, window_gap=1.0))
            continue
        peak_date = q.idxmax()
        rows.append(dict(
            year=year,
            peak_cms=q.max(),
            peak_date=peak_date.date(),
            peak_flag=d.set_index("DATE").DISCHARGE_SYMBOL_EN.get(peak_date),
            days_with_flow=int(q.notna().sum()),
            days_missing=days_in_year - int(q.notna().sum()),
            window_gap=round(window_gap, 3),
            share_estimated=round((d.DISCHARGE_SYMBOL_EN == "Estimated").mean(), 3),
            hydat_max_cms=hydat_max.MAX_VALUE.get(year),
        ))
    check = pd.DataFrame(rows)
    # current year is always partial and would look like a dry year
    check = check[check.year < pd.Timestamp.today().year]

    check["keep"] = check.window_gap <= MAX_WINDOW_GAP
    check["reason"] = ""
    check.loc[~check.keep, "reason"] = "flood window gap > 10%"
    diff = (check.peak_cms - check.hydat_max_cms).abs() / check.hydat_max_cms
    check["hydat_mismatch"] = diff > 0.01
    check.to_csv(OUT / f"{station}_record_check.csv", index=False)

    ams = check[check.keep][["year", "peak_cms", "peak_date", "peak_flag"]]
    ams.to_csv(OUT / f"{station}_annual_max.csv", index=False)

    first, last = int(check.year.min()), int(check.year.max())
    missing_years = sorted(set(range(first, last + 1)) - set(ams.year))
    print(f"{station}: {first}-{last}, {len(ams)} usable years, dropped/missing: {missing_years}")
    print(f"  peaks flagged: {ams.peak_flag.value_counts(dropna=False).to_dict()}")
    print(f"  years where my max disagrees with HYDAT annual max by >1%: "
          f"{check[check.hydat_mismatch & check.keep].year.tolist()}")
    return ams


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for stn in sys.argv[1:] or ["05OC001", "05MJ001"]:
        build(stn)

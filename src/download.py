"""Pull daily flows, HYDAT annual stats and station metadata from the MSC GeoMet API.

Usage: python src/download.py            (all stations in STATIONS)
       python src/download.py 05OC001    (just one)

The GeoMet hydrometric collections are served straight out of the HYDAT archive,
so this is the same data as the national sqlite file without the 1 GB download.
"""
import sys
import time
from pathlib import Path

import pandas as pd
import requests

API = "https://api.weather.gc.ca/collections"
META_URL = "https://wateroffice.ec.gc.ca/station_metadata/station_result_e.html?stn={}"

# Red River at Emerson is the main one. Headingley is there as a contrast because
# Shellmouth Dam (1972) and the Portage Diversion (1970) sit upstream of it.
STATIONS = ["05OC001", "05MJ001"]

RAW = Path(__file__).resolve().parents[1] / "data" / "raw"


def get_all(collection, station, sort_key, page=10000):
    # Paging has to be sorted. Without sortby the API hands pages back in no
    # fixed order and offset paging then repeats some rows and skips others
    # (found that the hard way, see notes/errors.md).
    rows = []
    offset = 0
    matched = None
    while True:
        params = {"STATION_NUMBER": station, "f": "json", "limit": page, "offset": offset, "sortby": sort_key}
        for attempt in range(4):
            try:
                r = requests.get(f"{API}/{collection}/items", params=params, timeout=120)
                r.raise_for_status()
                break
            except requests.RequestException as e:
                # the API drops the odd request on big pages, a retry usually fixes it
                print(f"  {collection} offset {offset} failed ({e}), retrying")
                time.sleep(5 * (attempt + 1))
        else:
            raise RuntimeError(f"gave up on {collection} for {station}")
        body = r.json()
        matched = body["numberMatched"]
        rows += [f["properties"] for f in body["features"]]
        if len(body["features"]) < page:
            break
        offset += page
    df = pd.DataFrame(rows)
    if len(df) != matched or df[sort_key].duplicated().any():
        raise RuntimeError(f"{collection} {station}: got {len(df)} rows, "
                           f"{df[sort_key].duplicated().sum()} duplicated, API says {matched}")
    return df


def download_station(station):
    print(station)
    daily = get_all("hydrometric-daily-mean", station, "DATE")
    daily = daily[["DATE", "DISCHARGE", "DISCHARGE_SYMBOL_EN", "LEVEL"]].sort_values("DATE")
    daily.to_csv(RAW / f"{station}_daily.csv", index=False)
    print(f"  daily rows: {len(daily)}, {daily.DATE.min()} to {daily.DATE.max()}")

    annual = get_all("hydrometric-annual-statistics", station, "IDENTIFIER")
    annual.to_csv(RAW / f"{station}_annual_stats.csv", index=False)

    peaks = get_all("hydrometric-annual-peaks", station, "IDENTIFIER")
    peaks.to_csv(RAW / f"{station}_annual_peaks.csv", index=False)
    print(f"  annual stats rows: {len(annual)}, instantaneous peak rows: {len(peaks)}")

    # the Water Office metadata endpoint ignores ?stn= and returns every station
    # in Canada as one CSV, so filter it down here
    r = requests.get(META_URL.format(station), timeout=120)
    r.raise_for_status()
    lines = r.content.decode("utf-8-sig").splitlines()
    keep = [lines[0]] + [ln for ln in lines[1:] if ln.startswith(station + ",")]
    (RAW / f"{station}_metadata.csv").write_text("\n".join(keep) + "\n")


if __name__ == "__main__":
    RAW.mkdir(parents=True, exist_ok=True)
    for stn in sys.argv[1:] or STATIONS:
        download_station(stn)

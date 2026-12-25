"""Independence, trend, change point and outlier checks on the annual max series.

Writes outputs/checks.csv (one row per station) and a time series figure
per station with the Pettitt change point and Sen slope drawn on.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

import flood_stats as fs

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
FIGS = ROOT / "figures"
OUT = ROOT / "outputs"

NAMES = {"05OC001": "Red River at Emerson", "05MJ001": "Assiniboine River at Headingley"}
# Known regulation dates, used for a split-sample homogeneity test. Portage
# Diversion went into service in 1970, Shellmouth Dam in 1972.
KNOWN_BREAKS = {"05MJ001": 1970}


def fmt_p(p):
    return "p<0.001" if p < 0.001 else f"p={p:.2f}"


def run_checks(station):
    ams = pd.read_csv(PROC / f"{station}_annual_max.csv")
    years = ams.year.to_numpy()
    q = ams.peak_cms.to_numpy()
    n = len(q)

    r1 = fs.lag1_autocorr(q)
    ww_z, ww_p = fs.wald_wolfowitz(q)
    S, mk_z, mk_p, sen = fs.mann_kendall(q)
    hr_z, hr_p, hr_factor = fs.mann_kendall_hamed_rao(q)
    # MK on log flows too, same p since it is rank based, but Sen slope in % per decade is easier to read
    _, _, _, sen_log = fs.mann_kendall(np.log(q))
    t_cp, K, pt_p = fs.pettitt(q)
    # lag-1 again after taking out each side of the Pettitt split. A shift in the
    # mean makes neighbouring years look alike, so the raw r overstates dependence
    step_resid = np.concatenate([q[:t_cp + 1] - q[:t_cp + 1].mean(), q[t_cp + 1:] - q[t_cp + 1:].mean()])
    mw_half = fs.mann_whitney_split(q, n // 2)
    lo, hi, kn = fs.grubbs_beck(q)

    row = dict(
        station=station, name=NAMES.get(station, station), n_years=n,
        first_year=int(years.min()), last_year=int(years.max()),
        missing_years_in_span=int(years.max() - years.min() + 1 - n),
        lag1_r=round(r1, 3), lag1_crit_95=round(1.96 / np.sqrt(n), 3),
        lag1_r_step_resid=round(fs.lag1_autocorr(step_resid), 3),
        wald_wolfowitz_p=round(ww_p, 4),
        mk_S=int(S), mk_tau=round(S / (n * (n - 1) / 2), 3), mk_z=round(mk_z, 3), mk_p=round(mk_p, 4),
        mk_hamed_rao_p=round(hr_p, 4), hamed_rao_var_factor=round(hr_factor, 3),
        sen_slope_cms_per_yr=round(sen, 2),
        sen_slope_pct_per_decade=round((np.exp(sen_log * 10) - 1) * 100, 1),
        pettitt_change_after=int(years[t_cp]), pettitt_K=int(K), pettitt_p=round(pt_p, 4),
        median_before_cp=round(np.median(q[:t_cp + 1]), 1), median_after_cp=round(np.median(q[t_cp + 1:]), 1),
        mann_whitney_halves_p=round(mw_half.pvalue, 4),
        grubbs_beck_kn=round(kn, 3), gb_low_threshold=round(lo, 1), gb_high_threshold=round(hi, 1),
        low_outliers=";".join(f"{y}:{v:.0f}" for y, v in zip(years, q) if v < lo),
        high_outliers=";".join(f"{y}:{v:.0f}" for y, v in zip(years, q) if v > hi),
    )
    if station in KNOWN_BREAKS:
        split = int(np.searchsorted(years, KNOWN_BREAKS[station]))
        row["known_break_year"] = KNOWN_BREAKS[station]
        row["mann_whitney_known_break_p"] = round(fs.mann_whitney_split(q, split).pvalue, 4)
        row["median_before_break"] = round(np.median(q[:split]), 1)
        row["median_after_break"] = round(np.median(q[split:]), 1)
        # regulation here clips the big floods and leaves ordinary years alone,
        # which a rank test on medians can't see, so compare whole distributions too
        row["ks2_known_break_p"] = round(stats.ks_2samp(q[:split], q[split:]).pvalue, 4)
        row["p90_before_break"] = round(np.quantile(q[:split], 0.9), 1)
        row["p90_after_break"] = round(np.quantile(q[split:], 0.9), 1)

    fig, ax = plt.subplots(figsize=(9, 3.6))
    ax.bar(years, q, color="#4a7bb7", width=0.8)
    for y, v in zip(years, q):
        if v < lo or v > hi:
            ax.bar(y, v, color="#c0504d", width=0.8)
    x_mid = np.median(np.arange(n))
    ax.plot(years, np.median(q) + sen * (np.arange(n) - x_mid), color="k", lw=1.2,
            label=f"Sen slope {sen:+.1f} m³/s/yr (MK {fmt_p(mk_p)})")
    ax.axvline(years[t_cp] + 0.5, color="#e08a1e", ls="--", lw=1.2,
               label=f"Pettitt change after {years[t_cp]} ({fmt_p(pt_p)})")
    # the upper Grubbs-Beck limit sits way above the data, drawing it flattens the plot
    ax.axhline(lo, color="grey", ls=":", lw=1, label=f"Grubbs-Beck 10% limits: {lo:.0f} and {hi:.0f} m³/s")
    ax.set_ylim(0, q.max() * 1.25)
    ax.set_ylabel("Annual max daily flow (m³/s)")
    ax.set_title(f"{NAMES.get(station, station)} ({station}), {n} years")
    ax.legend(fontsize=8, loc="upper left", frameon=False)
    ax.margins(x=0.01)
    fig.tight_layout()
    fig.savefig(FIGS / f"{station}_annual_max_series.png", dpi=150)
    plt.close(fig)
    return row


if __name__ == "__main__":
    FIGS.mkdir(exist_ok=True)
    rows = [run_checks(s) for s in sys.argv[1:] or ["05OC001", "05MJ001"]]
    table = pd.DataFrame(rows)
    OUT.mkdir(exist_ok=True)
    table.to_csv(OUT / "checks.csv", index=False)
    print(table.T.to_string())

"""Fit GEV, LP3 and Gumbel to each annual max series, with bootstrap CIs and GOF.

Outputs (column definitions are in the README)
  outputs/return_levels.csv   one row per station x fit x standard return period
  outputs/return_periods.csv  same thing on a dense T grid, for drawing curves (dashboard)
  outputs/fit_summary.csv     parameters, AD/KS stats with bootstrap p-values, AIC
  figures/<stn>_frequency_curves.png, figures/<stn>_qq.png
"""
import sys
import time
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
OUT = ROOT / "outputs"
FIGS = ROOT / "figures"

NAMES = {
    "05OC001": "Red River at Emerson",
    "05OC001-post1965": "Red River at Emerson, 1965 on",
    "05MJ001": "Assiniboine River at Headingley",
    "05MJ001-post1970": "Assiniboine River at Headingley, 1970 on",
}
# Each series is (HYDAT station, first year used). The sub-records are there
# because of what checks.py found: Pettitt puts Emerson's shift after 1964, and
# Headingley has been regulated since the Portage Diversion opened in 1970.
SERIES = {
    "05OC001": ("05OC001", None),
    "05OC001-post1965": ("05OC001", 1965),
    "05MJ001": ("05MJ001", None),
    "05MJ001-post1970": ("05MJ001", 1970),
}
RETURN_PERIODS = [2, 5, 10, 20, 25, 50, 100, 200, 500]
# starts at 1.05 not 1.01: below that the Gumbel fits go negative at Emerson
DENSE_T = np.unique(np.round(np.concatenate([np.logspace(np.log10(1.05), np.log10(500), 60), RETURN_PERIODS]), 2))
LABELS = {"GEV-LMOM": "GEV (L-moments)", "GEV-MLE": "GEV (MLE)", "LP3-MOM": "LP3 (moments of logs)",
          "LP3-LMOM": "LP3 (L-moments of logs)", "GUM-LMOM": "Gumbel (L-moments)", "GUM-MLE": "Gumbel (MLE)"}
CI_LEVEL = 0.90
N_BOOT = 1000
N_GOF_SIM = 300
COLORS = {"GEV": "#1f5fa8", "LP3": "#c0504d", "GUM": "#5a9a4a"}


def describe(fit_name, dist):
    if fit_name.startswith("LP3"):
        return f"mean_log10={dist.mean:.4f}; sd_log10={dist.sd:.4f}; skew_log10={dist.skew:.3f}"
    if fit_name.startswith("GEV"):
        return f"loc={dist.kwds['loc']:.1f}; scale={dist.kwds['scale']:.1f}; shape_k={dist.args[0]:.3f}"
    return f"loc={dist.kwds['loc']:.1f}; scale={dist.kwds['scale']:.1f}"


def pick_preferred(summary):
    # Rule: among the 3-parameter fits, the one with the highest AD bootstrap p.
    # Gumbel is kept for comparison but left out, it can't bend to the skew.
    three = summary[summary.family != "GUM"]
    return three.sort_values(["ad_p", "aic"], ascending=[False, True]).fit.iloc[0]


def fit_station(station):
    hydat_id, start = SERIES[station]
    ams = pd.read_csv(PROC / f"{hydat_id}_annual_max.csv")
    if start:
        ams = ams[ams.year >= start]
    q = ams.peak_cms.to_numpy()
    n = len(q)
    alpha = (1 - CI_LEVEL) / 2
    T = DENSE_T

    level_rows, dense_rows, summary_rows, fitted = [], [], [], {}
    for fit_name, fit_fn in fs.FITS.items():
        t0 = time.time()
        dist = fit_fn(q)
        fitted[fit_name] = dist
        family, method = fit_name.split("-")
        boot = fs.bootstrap_return_levels(q, fit_fn, T, n_boot=N_BOOT)
        lower, upper = np.quantile(boot, [alpha, 1 - alpha], axis=0)
        point = fs.return_level(dist, T)
        for Ti, p, lo, hi in zip(T, point, lower, upper):
            dense_rows.append(dict(station_id=station, distribution=LABELS[fit_name], fit=fit_name,
                                   return_period_yr=Ti, flow_m3s=round(p, 1),
                                   lower_m3s=round(lo, 1), upper_m3s=round(hi, 1)))
            if Ti not in RETURN_PERIODS:
                continue
            level_rows.append(dict(
                station=station, station_name=NAMES.get(station, station),
                fit=fit_name, distribution=family, method=method,
                return_period_yr=int(Ti), aep=round(1 / Ti, 4),
                flow_cms=round(p, 1), ci_lower_cms=round(lo, 1), ci_upper_cms=round(hi, 1),
                ci_level=CI_LEVEL, n_years=n,
                record_start=int(ams.year.min()), record_end=int(ams.year.max()),
            ))
        ad, ad_p, ks, ks_p = fs.gof_pvalues(q, fit_fn, n_sim=N_GOF_SIM)
        loglik = np.sum(dist.logpdf(q))
        summary_rows.append(dict(
            station=station, fit=fit_name, family=family, method=method,
            params=describe(fit_name, dist), n_boot_ok=len(boot),
            ad_stat=round(ad, 3), ad_p=round(ad_p, 3), ks_stat=round(ks, 3), ks_p=round(ks_p, 3),
            loglik=round(loglik, 2), aic=round(2 * fs.N_PARAMS[family] - 2 * loglik, 2),
        ))
        print(f"  {fit_name:9s} {describe(fit_name, dist):55s} AD p={ad_p:.2f}  ({time.time() - t0:.0f}s)")

    summary = pd.DataFrame(summary_rows)
    best = pick_preferred(summary)
    summary["preferred"] = summary.fit == best
    levels = pd.DataFrame(level_rows)
    levels["preferred"] = levels.fit == best
    dense = pd.DataFrame(dense_rows)
    dense["preferred"] = dense.fit == best
    print(f"  preferred: {best}")

    plot_curves(station, q, fitted, levels, best)
    plot_qq(station, q, fitted)
    return levels, dense, summary


def plot_curves(station, q, fitted, levels, best):
    n = len(q)
    x_sorted = np.sort(q)
    pp = fs.cunnane(n)
    # Gumbel reduced variate on the x axis so Gumbel plots straight and the
    # tail behaviour of the others is easy to see
    y_obs = -np.log(-np.log(pp))
    T_curve = DENSE_T
    y_curve = -np.log(-np.log(1 - 1 / T_curve))

    fig, ax = plt.subplots(figsize=(8, 5.5))
    for name in ["GEV-LMOM", "LP3-MOM", "GUM-LMOM", "GEV-MLE", "LP3-LMOM", "GUM-MLE"]:
        dist = fitted[name]
        fam, method = name.split("-")
        ls = "-" if method in ("LMOM", "MOM") and name != "LP3-LMOM" else ":"
        lw = 2.2 if name == best else 1.2
        ax.plot(y_curve, fs.return_level(dist, T_curve), color=COLORS[fam], ls=ls, lw=lw,
                label=name + ("  (preferred)" if name == best else ""))
    b = levels[levels.fit == best]
    yb = -np.log(-np.log(1 - 1 / b.return_period_yr))
    ax.fill_between(yb, b.ci_lower_cms, b.ci_upper_cms, color=COLORS[best.split("-")[0]], alpha=0.15,
                    label=f"{int(CI_LEVEL * 100)}% bootstrap CI, {best}")
    ax.scatter(y_obs, x_sorted, s=14, color="k", zorder=5, label="Observed (Cunnane)")
    ticks = [2, 5, 10, 25, 50, 100, 200, 500]
    ax.set_xticks(-np.log(-np.log(1 - 1 / np.array(ticks))))
    ax.set_xticklabels(ticks)
    ax.set_xlim(-1.7, -np.log(-np.log(1 - 1 / 600)))
    ax.set_xlabel("Return period (years), Gumbel scale")
    ax.set_ylabel("Annual max daily flow (m³/s)")
    ax.set_title(f"{NAMES.get(station, station)} ({station})")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(FIGS / f"{station}_frequency_curves.png", dpi=150)
    plt.close(fig)


def plot_qq(station, q, fitted):
    n = len(q)
    x_sorted = np.sort(q)
    pp = fs.cunnane(n)
    names = ["GEV-LMOM", "GEV-MLE", "LP3-MOM", "LP3-LMOM", "GUM-LMOM", "GUM-MLE"]
    fig, axes = plt.subplots(2, 3, figsize=(10, 6.5), sharex=True, sharey=True)
    top = x_sorted.max() * 1.1
    for ax, name in zip(axes.flat, names):
        model = fitted[name].ppf(pp)
        ax.scatter(model, x_sorted, s=10, color=COLORS[name.split("-")[0]])
        ax.plot([0, top], [0, top], color="grey", lw=0.8)
        ax.set_title(name, fontsize=10)
        ax.grid(alpha=0.3)
    for ax in axes[1]:
        ax.set_xlabel("Fitted quantile (m³/s)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Observed (m³/s)")
    axes[0, 0].set_xlim(0, top)
    axes[0, 0].set_ylim(0, top)
    fig.suptitle(f"Q-Q plots, {NAMES.get(station, station)} ({station})")
    fig.tight_layout()
    fig.savefig(FIGS / f"{station}_qq.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    FIGS.mkdir(exist_ok=True)
    all_levels, all_dense, all_summary = [], [], []
    for stn in sys.argv[1:] or SERIES:
        print(stn)
        lv, dn, sm = fit_station(stn)
        all_levels.append(lv)
        all_dense.append(dn)
        all_summary.append(sm)
    pd.concat(all_levels).to_csv(OUT / "return_levels.csv", index=False)
    pd.concat(all_dense).to_csv(OUT / "return_periods.csv", index=False)
    pd.concat(all_summary).to_csv(OUT / "fit_summary.csv", index=False)

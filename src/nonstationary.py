"""Simple non-stationary GEV: location linear in time, scale and shape fixed.

Only fitted where checks.py found some sign of a trend or shift (MK or Pettitt
p < 0.10), otherwise the station is listed as skipped. The likelihood ratio test
against the stationary GEV (1 extra parameter, chi-square with 1 df) decides
whether the extra parameter is worth it. Coles (2001) ch. 6 for the setup.
"""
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
RESULTS = ROOT / "results"
FIGS = ROOT / "figures"
TRIGGER_P = 0.10


def main():
    checks = pd.read_csv(PROC / "checks.csv")
    rows = []
    for _, c in checks.iterrows():
        stn = c.station
        triggered = (c.mk_hamed_rao_p < TRIGGER_P) or (c.pettitt_p < TRIGGER_P)
        if not triggered:
            rows.append(dict(station=stn, fitted=False,
                             reason=f"MK p={c.mk_hamed_rao_p:.2f}, Pettitt p={c.pettitt_p:.2f}, no trend to model"))
            continue
        ams = pd.read_csv(PROC / f"{stn}_annual_max.csv")
        years = ams.year.to_numpy()
        q = ams.peak_cms.to_numpy()
        t0 = years.mean()
        res = fs.gev_nonstationary_fit(q, years - t0)
        lr = 2 * (res["stationary_nll"] - res["nll"])
        p_lr = stats.chi2.sf(lr, 1)

        def q100(year):
            return stats.genextreme.ppf(0.99, res["c"], loc=res["mu0"] + res["mu1"] * (year - t0), scale=res["sigma"])

        st = fs.gev_mle(q)
        rows.append(dict(
            station=stn, fitted=True,
            reason=f"MK p={c.mk_hamed_rao_p:.2f}, Pettitt p={c.pettitt_p:.2f}",
            mu0_at_mean_year=round(res["mu0"], 1), mean_year=round(t0, 1),
            mu1_cms_per_decade=round(res["mu1"] * 10, 1),
            sigma=round(res["sigma"], 1), shape_k=round(res["c"], 3),
            nll_stationary=round(res["stationary_nll"], 2), nll_nonstationary=round(res["nll"], 2),
            lr_stat=round(lr, 2), lr_p=round(p_lr, 4),
            aic_stationary=round(2 * 3 + 2 * res["stationary_nll"], 2),
            aic_nonstationary=round(2 * 4 + 2 * res["nll"], 2),
            q100_stationary=round(st.ppf(0.99), 0),
            q100_effective_first_year=round(q100(years.min()), 0),
            q100_effective_last_year=round(q100(years.max()), 0),
        ))

        fig, ax = plt.subplots(figsize=(9, 3.8))
        ax.bar(years, q, color="#bbbbbb", width=0.8, label="Annual max")
        yy = np.arange(years.min(), years.max() + 1)
        for p, T, col in [(0.5, 2, "#5a9a4a"), (0.9, 10, "#e08a1e"), (0.99, 100, "#c0504d")]:
            ns = stats.genextreme.ppf(p, res["c"], loc=res["mu0"] + res["mu1"] * (yy - t0), scale=res["sigma"])
            ax.plot(yy, ns, color=col, lw=1.6, label=f"{T}-yr, non-stationary")
            ax.axhline(st.ppf(p), color=col, lw=0.9, ls="--")
        ax.set_ylabel("Flow (m³/s)")
        ax.set_title(f"{c['name']} ({stn}): effective return levels, LR test p={p_lr:.3f}  (dashed = stationary)")
        ax.legend(fontsize=8, frameon=False, loc="upper left")
        ax.margins(x=0.01)
        fig.tight_layout()
        fig.savefig(FIGS / f"{stn}_nonstationary_gev.png", dpi=150)
        plt.close(fig)

    out = pd.DataFrame(rows)
    out.to_csv(RESULTS / "nonstationary.csv", index=False)
    print(out.T.to_string())


if __name__ == "__main__":
    main()

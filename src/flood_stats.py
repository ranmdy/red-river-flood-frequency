"""Bits of statistics I need for the flood frequency work, kept in one place.

L-moment estimators follow Hosking & Wallis (1997), Regional Frequency Analysis,
Appendix A. scipy's genextreme uses the same sign convention for the shape as
Hosking (c = k, so k < 0 is the heavy upper tail).
"""
import numpy as np
from scipy import optimize, special, stats

EULER = 0.5772156649


def lmoments(x):
    """l1, l2, t3 from unbiased probability weighted moments."""
    x = np.sort(np.asarray(x, float))
    n = len(x)
    i = np.arange(1, n + 1)
    b0 = x.mean()
    b1 = np.sum((i - 1) / (n - 1) * x) / n
    b2 = np.sum((i - 1) * (i - 2) / ((n - 1) * (n - 2)) * x) / n
    l1 = b0
    l2 = 2 * b1 - b0
    l3 = 6 * b2 - 6 * b1 + b0
    return l1, l2, l3 / l2


# Each fit returns a frozen scipy distribution. LP3 is a Pearson III in log10
# space, wrapped below so it behaves the same way.

def gev_lmom(x):
    l1, l2, t3 = lmoments(x)
    z = 2 / (3 + t3) - np.log(2) / np.log(3)
    k = 7.8590 * z + 2.9554 * z ** 2
    alpha = l2 * k / ((1 - 2 ** -k) * special.gamma(1 + k))
    xi = l1 - alpha * (1 - special.gamma(1 + k)) / k
    return stats.genextreme(k, loc=xi, scale=alpha)


def gev_mle(x):
    # starting from the L-moment fit keeps scipy's optimiser out of trouble,
    # from its default start it sometimes lands on a silly shape for n ~ 100
    start = gev_lmom(x)
    c, loc, scale = stats.genextreme.fit(x, start.args[0], loc=start.kwds["loc"], scale=start.kwds["scale"])
    return stats.genextreme(c, loc=loc, scale=scale)


def gumbel_lmom(x):
    l1, l2, _ = lmoments(x)
    alpha = l2 / np.log(2)
    return stats.gumbel_r(loc=l1 - EULER * alpha, scale=alpha)


def gumbel_mle(x):
    loc, scale = stats.gumbel_r.fit(x)
    return stats.gumbel_r(loc=loc, scale=scale)


class LogPearson3:
    """Pearson III fitted to log10(Q). Enough of the scipy interface for my use."""

    def __init__(self, mean, sd, skew):
        self.mean, self.sd, self.skew = mean, sd, skew
        self._p3 = stats.pearson3(skew, loc=mean, scale=sd)

    def ppf(self, p):
        return 10 ** self._p3.ppf(p)

    def cdf(self, q):
        return self._p3.cdf(np.log10(q))

    def logpdf(self, q):
        q = np.asarray(q, float)
        return self._p3.logpdf(np.log10(q)) - np.log(q * np.log(10))


def lp3_moments(x):
    # Bulletin 17B/17C style station skew on log10 flows, with the usual small
    # sample bias correction. No regional skew weighting: there is no generalized
    # skew map for Manitoba that I could find, so this is station skew only.
    y = np.log10(x)
    n = len(y)
    skew = n / ((n - 1) * (n - 2)) * np.sum((y - y.mean()) ** 3) / y.std(ddof=1) ** 3
    return LogPearson3(y.mean(), y.std(ddof=1), skew)


def lp3_lmom(x):
    l1, l2, t3 = lmoments(np.log10(x))
    if abs(t3) >= 1 / 3:
        tm = 1 - abs(t3)
        a = tm * (0.36067 + tm * (-0.59567 + tm * 0.25361)) / (1 + tm * (-2.78861 + tm * (2.56096 - tm * 0.77045)))
    else:
        tm = 3 * np.pi * t3 ** 2
        a = (1 + 0.2906 * tm) / (tm + 0.1882 * tm ** 2 + 0.0442 * tm ** 3)
    skew = np.sign(t3) * 2 / np.sqrt(a)
    sd = l2 * np.sqrt(np.pi) * np.sqrt(a) * np.exp(special.gammaln(a) - special.gammaln(a + 0.5))
    return LogPearson3(l1, sd, skew)


FITS = {
    "GEV-LMOM": gev_lmom,
    "GEV-MLE": gev_mle,
    "LP3-MOM": lp3_moments,
    "LP3-LMOM": lp3_lmom,
    "GUM-LMOM": gumbel_lmom,
    "GUM-MLE": gumbel_mle,
}
N_PARAMS = {"GEV": 3, "LP3": 3, "GUM": 2}


def return_level(dist, T):
    return dist.ppf(1 - 1 / np.asarray(T, float))


def cunnane(n):
    i = np.arange(1, n + 1)
    return (i - 0.4) / (n + 0.2)


def anderson_darling(x, dist):
    x = np.sort(x)
    n = len(x)
    F = np.clip(dist.cdf(x), 1e-12, 1 - 1e-12)
    i = np.arange(1, n + 1)
    return -n - np.sum((2 * i - 1) * (np.log(F) + np.log(1 - F[::-1]))) / n


def ks_stat(x, dist):
    x = np.sort(x)
    n = len(x)
    F = dist.cdf(x)
    i = np.arange(1, n + 1)
    return max(np.max(i / n - F), np.max(F - (i - 1) / n))


def gof_pvalues(x, fit_fn, n_sim=300, seed=1):
    """AD and KS p-values by parametric bootstrap.

    The textbook KS/AD tables assume the parameters were known in advance. They
    weren't, they came from the same data, so the table p-values come out far too
    kind. Refitting on simulated samples (Stephens 1974 idea, done by brute force)
    gives honest p-values.
    """
    rng = np.random.default_rng(seed)
    dist = fit_fn(x)
    ad0, ks0 = anderson_darling(x, dist), ks_stat(x, dist)
    ad_sim, ks_sim = [], []
    for _ in range(n_sim):
        xs = dist.ppf(rng.uniform(size=len(x)))
        try:
            d = fit_fn(xs)
        except Exception:
            continue
        ad_sim.append(anderson_darling(xs, d))
        ks_sim.append(ks_stat(xs, d))
    ad_sim, ks_sim = np.array(ad_sim), np.array(ks_sim)
    return ad0, np.mean(ad_sim >= ad0), ks0, np.mean(ks_sim >= ks0)


def bootstrap_return_levels(x, fit_fn, T, n_boot=1000, seed=7):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n_boot):
        xs = rng.choice(x, size=len(x), replace=True)
        try:
            out.append(return_level(fit_fn(xs), T))
        except Exception:
            pass
    return np.array(out)


def lag1_autocorr(x):
    x = np.asarray(x, float) - np.mean(x)
    return np.sum(x[:-1] * x[1:]) / np.sum(x ** 2)


def wald_wolfowitz(x):
    """Serial correlation test for independence (Wald & Wolfowitz 1943), large sample form."""
    x = np.asarray(x, float)
    n = len(x)
    x = x - x.mean()
    R = np.sum(x[:-1] * x[1:]) + x[-1] * x[0]
    s2, s4 = np.sum(x ** 2), np.sum(x ** 4)
    mean_R = -s2 / (n - 1)
    var_R = (s2 ** 2 - s4) / (n - 1) - mean_R ** 2 + (s2 ** 2 - 2 * s4) / ((n - 1) * (n - 2))
    z = (R - mean_R) / np.sqrt(var_R)
    return z, 2 * stats.norm.sf(abs(z))


def mann_kendall(x):
    """Mann-Kendall trend test with tie correction. Returns S, z, p and Sen's slope."""
    x = np.asarray(x, float)
    n = len(x)
    diffs = np.sign(x[None, :] - x[:, None])
    S = np.sum(np.triu(diffs, 1))
    _, counts = np.unique(x, return_counts=True)
    var_S = (n * (n - 1) * (2 * n + 5) - np.sum(counts * (counts - 1) * (2 * counts + 5))) / 18
    z = (S - np.sign(S)) / np.sqrt(var_S) if S != 0 else 0.0
    p = 2 * stats.norm.sf(abs(z))
    iu = np.triu_indices(n, 1)
    slopes = (x[iu[1]] - x[iu[0]]) / (iu[1] - iu[0])
    return S, z, p, np.median(slopes)


def mann_kendall_hamed_rao(x, max_lag=None):
    """MK with the Hamed & Rao (1998) variance correction for autocorrelation.

    Uses the ranks of the detrended series and only keeps significant lags.
    """
    x = np.asarray(x, float)
    n = len(x)
    S, z0, _, slope = mann_kendall(x)
    resid = x - slope * np.arange(n)
    r = stats.rankdata(resid)
    r = r - r.mean()
    max_lag = max_lag or n - 1
    correction = 0.0
    for k in range(1, max_lag):
        rho = np.sum(r[:-k] * r[k:]) / np.sum(r ** 2)
        if abs(rho) > 1.96 / np.sqrt(n):
            correction += (n - k) * (n - k - 1) * (n - k - 2) * rho
    factor = 1 + 2 / (n * (n - 1) * (n - 2)) * correction
    var_S = n * (n - 1) * (2 * n + 5) / 18 * factor
    z = (S - np.sign(S)) / np.sqrt(var_S) if S != 0 else 0.0
    return z, 2 * stats.norm.sf(abs(z)), factor


def pettitt(x):
    """Pettitt (1979) change point test. Returns index of last point before the change, K, approx p."""
    x = np.asarray(x, float)
    n = len(x)
    signs = np.sign(x[None, :] - x[:, None])
    U = np.array([signs[:t + 1, t + 1:].sum() for t in range(n - 1)])
    t = int(np.argmax(np.abs(U)))
    K = abs(U[t])
    p = min(1.0, 2 * np.exp(-6 * K ** 2 / (n ** 3 + n ** 2)))
    return t, K, p


def mann_whitney_split(x, split_index):
    return stats.mannwhitneyu(x[:split_index], x[split_index:], alternative="two-sided")


def grubbs_beck(x):
    """Grubbs-Beck outlier thresholds on log10 flows at the 10% level (Bulletin 17B).

    K_N from the 17B approximation, which is fitted for 10 <= n <= 149.
    """
    y = np.log10(x)
    n = len(y)
    kn = -0.9043 + 3.345 * np.sqrt(np.log10(n)) - 0.4046 * np.log10(n)
    hi = 10 ** (y.mean() + kn * y.std(ddof=1))
    lo = 10 ** (y.mean() - kn * y.std(ddof=1))
    return lo, hi, kn


def gev_nonstationary_fit(x, t):
    """mu(t) = mu0 + mu1 * t, constant scale and shape. Returns params and negative log-likelihood."""
    x = np.asarray(x, float)
    t = np.asarray(t, float)
    st = gev_mle(x)
    start = [st.kwds["loc"], 0.0, np.log(st.kwds["scale"]), st.args[0]]

    def nll(p):
        mu0, mu1, log_sigma, c = p
        ll = stats.genextreme.logpdf(x, c, loc=mu0 + mu1 * t, scale=np.exp(log_sigma))
        return -np.sum(ll) if np.all(np.isfinite(ll)) else 1e12

    res = optimize.minimize(nll, start, method="Nelder-Mead", options={"maxiter": 20000, "xatol": 1e-6, "fatol": 1e-8})
    # a second pass from the first answer, Nelder-Mead stalls on this surface sometimes
    res = optimize.minimize(nll, res.x, method="Nelder-Mead", options={"maxiter": 20000, "xatol": 1e-6, "fatol": 1e-8})
    mu0, mu1, log_sigma, c = res.x
    stationary_nll = -np.sum(st.logpdf(x))
    return dict(mu0=mu0, mu1=mu1, sigma=np.exp(log_sigma), c=c, nll=res.fun, stationary_nll=stationary_nll)

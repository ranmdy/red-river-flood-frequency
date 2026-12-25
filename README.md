# Red River flood frequency

A flood frequency study for two long Manitoba gauges, the Red River at Emerson (05OC001) and the Assiniboine River at Headingley (05MJ001). It uses Water Survey of Canada data from HYDAT. Everything runs from scripts, from the download through to the return-period tables and figures. Running `./run_all.sh` rebuilds the lot. The results are also browsable in a small dashboard: https://github.com/ranmdy/flood-frequency-dashboard.

I wanted to do the standard at-site analysis properly, not just fit a distribution and read off a 100-year flow. That means checking the record first (gaps, flags, independence, trend, change points, outliers), fitting more than one distribution by more than one method, putting real uncertainty on the answer, and being honest when a test says the stationarity assumption doesn't hold. For Emerson it doesn't, and that ended up being the most interesting part.

## Stations and data

| Station | HYDAT id | Gross / effective drainage area (km²) | Record used | Years | HYDAT regulation flag |
|---|---|---|---|---|---|
| Red River at Emerson | 05OC001 | 103,100 / 64,930 | 1913–2024 | 112 | R |
| Assiniboine River at Headingley | 05MJ001 | 151,900 / 58,420 | 1913–2025 | 113 | R |

Emerson sits on the Canada–US border, so it measures what the Red brings into Manitoba before the Floodway, the Winnipeg ring dikes or anything else Canadian touches it. I picked Headingley as a contrast. It is just upstream of Winnipeg, and two big flood control works upstream have changed it: the Portage Diversion, first operated in spring 1970, and Shellmouth Dam, in operation around 1971–72 (Manitoba's own pages give both years, see the references).

The data comes from the MSC GeoMet API (`api.weather.gc.ca`). It serves the HYDAT archive, so I didn't need to download the full ~1 GB sqlite file. I pulled daily mean discharge, HYDAT's own annual statistics and the annual instantaneous peaks. The station metadata, including the regulation flag, comes from the Water Office station list.

Data credit: Environment and Climate Change Canada, Water Survey of Canada, National Water Data Archive (HYDAT), accessed through MSC GeoMet on 2026-12-09 and 2026-12-10. It contains information licensed under the [Open Government Licence – Canada](https://open.canada.ca/en/open-government-licence-canada). The raw pulls are committed in `data/raw/` (about 3 MB) so the analysis can be rerun offline.

### Building the annual max series

I used the annual maximum of daily mean flow by calendar year, not the instantaneous peaks. The instantaneous peak record is much shorter at both stations (it starts in 1955, so 57 years at Emerson and 62 at Headingley), and for a 100,000 km² prairie basin a daily mean differs very little from the instantaneous peak. Calendar year works as a "water year" here because almost every peak is spring snowmelt: at Emerson, 88 of 112 annual peaks fall in April or May.

`build_series.py` checks each year before using it:

- Days missing in a 15 March–31 July flood window. More than 10% missing and the year is dropped. Only Emerson 1912 failed, because the record starts in May that year.
- My maximum against the annual max HYDAT publishes itself. All years agree to within 1%.
- Data flags on the peak day. At Emerson, 24 of the 112 annual peaks carry the HYDAT "B" (ice conditions) flag, 2 are partial days and 1 is estimated. At Headingley, 30 peaks are ice-flagged. Ice-affected flows are estimates with more error than open-water ones. I kept them, because dropping a quarter of the record would be worse, but it is a source of error the bootstrap CIs don't capture.

Neither station has missing years after that, so the series are continuous.

On regulation: both stations carry the HYDAT `R` flag. Headingley's regulation is obvious and dated. For Emerson I'm assuming the flag refers to US works upstream (Orwell Dam on the Otter Tail, the Lake Traverse / Bois de Sioux structures, Red Lake). These control a small share of the basin, and I wouldn't expect them to move big spring floods much. I haven't verified that against an operating study, so treat it as an assumption.

## Method

All the statistics are in `src/flood_stats.py`. I wrote the L-moment estimators myself, following Hosking (1990) and Hosking and Wallis (1997, Appendix A), rather than pulling in a package. That way every step is visible. MLE uses scipy.

Record checks (`checks.py`):
- Independence: lag-1 autocorrelation against ±1.96/√n, and the Wald–Wolfowitz (1943) serial correlation test. I also repeat the lag-1 check after removing the mean on each side of the Pettitt split, since a shift in the mean alone makes neighbouring years look dependent.
- Trend: Mann–Kendall (Mann 1945; Kendall 1975) with the tie correction, the Hamed and Rao (1998) variance correction for autocorrelation, and Sen's (1968) slope.
- Change point: Pettitt (1979), with the usual approximate p-value.
- Homogeneity: Mann–Whitney on the two halves of the record. At Headingley I also split at the known regulation date (1970), using Mann–Whitney and a two-sample KS test.
- Outliers: Grubbs–Beck (1972) on log flows at the 10% level, with K_N from the Bulletin 17B approximation (IACWD 1982). I didn't implement the Multiple Grubbs–Beck test that Bulletin 17C uses (England et al. 2019). With no low outliers near the single-GB threshold it wouldn't have changed anything here, but it is the more modern test.

Distributions (`fit.py`), six fits per series:
- GEV by L-moments and by MLE
- Log-Pearson III by moments of the log10 flows (the Bulletin 17B/17C style, station skew only) and by L-moments of the logs
- Gumbel by L-moments and by MLE

For LP3 I used station skew only. Bulletin 17C weights the station skew with a regional skew, but I couldn't find a published generalized skew for Manitoba. That is an assumption that matters for LP3's upper tail, especially with only 56–60 years.

Goodness of fit is Anderson–Darling and Kolmogorov–Smirnov. The tabled p-values for both tests assume the parameters were known in advance. Here they were estimated from the same data, and the tables then give p-values that are far too kind (Stephens 1974). So I got p-values by parametric bootstrap: simulate 300 samples from the fitted distribution, refit each one, and see where the observed statistic falls. Probability plots use the Cunnane (1978) plotting position.

Return levels are for T = 2, 5, 10, 20, 25, 50, 100, 200 and 500 years. The CIs are 90% (5th to 95th percentile) nonparametric bootstrap intervals from 1000 resamples of the annual series, refitting each time. The 90% level follows the Bulletin 17C convention.

To pick a preferred fit I used a fixed rule so it's reproducible: among the three-parameter fits (GEV and LP3), the one with the highest AD bootstrap p-value. Gumbel stays in the tables for comparison, but its fixed skew is too stiff to be the design answer.

Non-stationary GEV (`nonstationary.py`): location linear in time (μ = μ0 + μ1·t), with scale and shape held constant, fitted by MLE. It is only run if Mann–Kendall or Pettitt gives p < 0.10. A likelihood ratio test (1 df) against the stationary GEV decides whether the trend term earns its place (Coles 2001, ch. 6).

## Results

### What the checks say

| | Emerson | Headingley |
|---|---|---|
| Lag-1 autocorrelation (95% limit) | 0.249 (0.185) | 0.063 (0.184) |
| Wald–Wolfowitz p | 0.005 | 0.45 |
| Lag-1 after removing the mean on each side of the Pettitt split | 0.099 (limit 0.185) | 0.041 (limit 0.184) |
| Mann–Kendall tau, p | 0.322, p < 0.001 | −0.021, p = 0.74 |
| MK p with Hamed–Rao correction | < 0.001 | 0.74 |
| Sen slope | +7.0 m³/s per year (+10.8% per decade) | −0.1 m³/s per year |
| Pettitt change point | after 1964, p < 0.001 | after 1976, p = 0.44 |
| Median before / after change point | 523 / 974 m³/s | 256 / 228 m³/s |
| Mann–Whitney, two halves | p < 0.001 | p = 0.30 |
| Grubbs–Beck limits (10%) | 64 and 6,854 m³/s, no outliers | 32 and 1,456 m³/s, no outliers |

![Emerson annual max series](figures/05OC001_annual_max_series.png)

Emerson is not stationary over its full record, and the tests are not marginal about it. The median annual peak after 1964 is almost double what it was before. The raw lag-1 autocorrelation is significant, but most of that is the shift itself. Once the mean is taken out on each side of the change point it drops to 0.10, under the 95% limit, and inside 1965–2024 alone it is 0.07. So I don't see real year-to-year dependence here. The Hamed–Rao correction agrees: it only picks up two isolated negative lags (11 and 38 years) and its variance factor comes out at 0.49, which makes the test stronger, not weaker, so the trend stays significant at p < 0.001 either way. I wouldn't read anything into that factor beyond "the correction doesn't weaken the result". Looking at the series, 1913–1940 mostly sits low, a dry stretch that overlaps the 1930s drought. Floods since 1965 have been bigger and more frequent (1979, 1997, 2009, 2011 and 2022 are all in the top six), although the second largest of the whole record is 1950. When I run the same tests on 1965–2024 only, the trend mostly goes away (MK p = 0.22, Pettitt p = 0.10). That points more to a shift between regimes than a steady climb. I can't say from this data alone whether that is climate, land drainage in the basin, or both. Burn and Whitfield (2016) is a good starting point on how flood regimes have been changing across Canada.

![Headingley annual max series](figures/05MJ001_annual_max_series.png)

Headingley passes every test, and I don't believe the "no change" result. Split at 1970, Mann–Whitney gives p = 0.18 and two-sample KS gives p = 0.30. But the 90th percentile of the annual peaks drops from 530 m³/s before 1970 to 380 m³/s after. In 2011, a record flood on the Assiniboine upstream only reached 545 m³/s at Headingley, because the Portage Diversion took a large part of it. Regulation here clips the big years and leaves the ordinary ones alone, so the median barely moves. A median test can't see that, and with only five or six top-decile years on each side, a KS test doesn't have the power either. The statistics and the physical story disagree, and in this case I trust the physical story.

### Return levels

Preferred fit for each series, flows in m³/s, with 90% bootstrap CIs in brackets:

| T (years) | Emerson 1913–2024, GEV-LMOM | Emerson 1965–2024, GEV-LMOM | Headingley 1913–2025, LP3-MOM | Headingley 1970–2025, LP3-LMOM |
|---|---|---|---|---|
| 2 | 708 (624–803) | 977 (851–1,136) | 229 (206–255) | 218 (185–248) |
| 10 | 1,643 (1,425–1,850) | 2,008 (1,715–2,294) | 459 (418–502) | 407 (348–458) |
| 25 | 2,227 (1,874–2,556) | 2,552 (2,088–2,982) | 566 (503–628) | 480 (394–562) |
| 50 | 2,718 (2,224–3,203) | 2,967 (2,325–3,591) | 641 (559–722) | 526 (416–645) |
| 100 | 3,261 (2,570–3,934) | 3,389 (2,530–4,224) | 712 (607–820) | 566 (428–731) |
| 200 | 3,864 (2,956–4,817) | 3,820 (2,726–4,958) | 778 (650–917) | 601 (439–818) |
| 500 | 4,764 (3,440–6,273) | 4,404 (2,969–6,085) | 861 (701–1,042) | 640 (449–926) |

The full table, with all six fits, every return period and the CIs, is in `outputs/return_levels.csv`.

![Emerson frequency curves](figures/05OC001_frequency_curves.png)

Notes on the fits:

At Emerson the three-parameter fits agree closely up to about 50 years and then fan out. At 100 years they range from 3,050 (LP3-LMOM) to 3,584 m³/s (GEV-MLE), and at 500 years from 3,971 to 5,614 m³/s. Gumbel sits well under all of them in the tail and fails AD (p = 0.04–0.05). The full-record GEV has a fairly heavy tail (k = −0.154 by L-moments, −0.219 by MLE). Part of that comes from mixing the low early regime with the higher later one: the 1965–2024 GEV has k = −0.034, close to Gumbel, and Gumbel fits that sub-record well (AD p = 0.89). AIC on the full record slightly prefers LP3 (1714.8 against 1720.6 for GEV-LMOM). My selection rule goes by AD, and the two are close enough that I wouldn't read much into either.

The 1997 flood (3,650 m³/s daily mean at Emerson) comes out at roughly a 160-year event on the full-record GEV-LMOM and about 175 years on LP3-MOM. Those are rough, point estimates only, and the CIs at that range are wide.

Headingley fits poorly whatever I use. AD p-values are 0.04–0.14, and the Q-Q plots show an S-shape: for the GEV and Gumbel fits, observed flows run above the fitted curve between about 400 and 550 m³/s, then flatten off against a ceiling near 600 m³/s. That is what a regulated, capped tail looks like. The 1970-on numbers are the more relevant set for present-day conditions, but extrapolating a regulated series to 200 or 500 years assumes the operating rules hold at floods well beyond anything they've been tested on. I wouldn't use them for design without an inflow analysis upstream of the diversion.

![Headingley Q-Q](figures/05MJ001_qq.png)

### Non-stationary GEV, Emerson only

Headingley didn't meet the p < 0.10 trigger, so this was only fitted for Emerson.

| | Stationary GEV (MLE) | GEV with μ linear in time |
|---|---|---|
| Location | 545 | 582 at 1968.5, +35.3 m³/s per decade |
| Scale | 383 | 385 |
| Shape k | −0.219 | −0.132 |
| AIC | 1719.8 | 1712.0 |
| LR test vs stationary | | χ² = 9.76, p = 0.002 |
| 100-year flow | 3,584 | 2,822 (1913) to 3,213 (2024), "effective" |

![Emerson non-stationary GEV](figures/05OC001_nonstationary_gev.png)

The trend term is clearly justified by the likelihood ratio and by AIC. One point that's easy to get backwards: the effective 100-year flow for 2024 (3,213 m³/s) is lower than the stationary MLE estimate (3,584 m³/s). That isn't a contradiction. When a stationary model is fitted to a series with a shift in it, the shift shows up as extra spread and a heavier tail, so the shape parameter goes from −0.13 to −0.22, and that inflates the far tail. The trend model puts the change where it belongs. It also lands close to the stationary fit on 1965–2024 alone (3,389 m³/s), which is reassuring.

Still, a linear trend is the simplest thing I could fit, and the post-1965 tests suggest a step more than a line. Projecting the line forward would be a guess, not a forecast. Serinaldi and Kilsby (2015) argue that a non-stationary model needs a physical reason, not only a significant fit, and I agree. For design today I'd lean on the 1965–2024 stationary numbers with their CIs. I'd treat the full-record and trend results as the bounds.

## Limitations

- At-site analysis only, with no regional information. 500-year flows from 60–112 years of record are extrapolation, and the CIs say so: at Emerson the 500-year GEV interval runs from 3,440 to 6,273 m³/s.
- The bootstrap CIs cover sampling error only. Rating curve error, ice-affected estimates (about a quarter of the peaks) and model choice are not in them. The spread between the six fits shows the model-choice part.
- No historical or paleoflood information. The Red has well-documented floods from before the gauge (1826 and 1852 at the Red River Settlement), which would pin down the upper tail if brought in with Bulletin 17C's EMA. I haven't done that.
- LP3 uses station skew only, with no regional skew.
- The Emerson regulation flag is explained by assumption, not checked.
- Daily mean flows, not instantaneous peaks. For anything sized on instantaneous flow you'd need a peak-to-daily ratio.
- Headingley's frequency curve describes regulated flow under the operating rules of the last 55 years, not the natural flood hazard.

## Running it

I only ran this on Python 3.14, so I can't promise anything about older versions.

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
./run_all.sh
```

`run_all.sh` runs these in order. Each one can also be run on its own and takes station ids as arguments.

| Script | What it does |
|---|---|
| `src/download.py` | pulls daily flows, annual stats, annual peaks and metadata into `data/raw/` |
| `src/build_series.py` | builds the annual max series and the per-year record check in `data/processed/` |
| `src/checks.py` | independence, trend, change point and outlier tests, then `outputs/checks.csv` and the series figures |
| `src/fit.py` | six fits per series, bootstrap CIs, GOF p-values, frequency curves and Q-Q plots |
| `src/nonstationary.py` | non-stationary GEV where the trend tests call for it |
| `src/export_outputs.py` | stations, annual max, trend and fit stats tables for the dashboard |

The full run takes 8 to 10 minutes on a laptop, mostly the GEV-MLE bootstraps. Seeds are fixed, so the numbers come out the same every time. The download step depends on the API being up. If it isn't, skip it and the rest runs on the committed raw data.

To change stations, edit `STATIONS` in `download.py` and `SERIES` / `NAMES` in `fit.py`. Any HYDAT station with daily discharge should work.

## Output files

Everything a reader or the results dashboard needs is in `outputs/`. Flows are in m³/s, years are calendar years, and missing values are blank.

Series ids: `05OC001` and `05MJ001` are the full records. `05OC001-post1965` and `05MJ001-post1970` are the sub-records described above. In every table, `station_id` (or `station`) holds one of these four.

`stations.csv`, one row per series

| Column | Meaning |
|---|---|
| station_id | series id (see above) |
| hydat_station | the HYDAT station number behind it |
| station_name | readable name, with the period for sub-records |
| province | MB |
| drainage_area_km2, effective_drainage_area_km2 | gross and effective drainage area from HYDAT |
| latitude, longitude | gauge location, decimal degrees |
| regulation | HYDAT flag, R = regulated, N = natural |
| record_start, record_end, n_years | years actually used |

`annual_max.csv`, one row per series and year

| Column | Meaning |
|---|---|
| station_id | series id |
| water_year | calendar year |
| peak_flow_m3s | annual maximum daily mean discharge |
| peak_date | date of that maximum |
| hydat_flag | HYDAT symbol on the peak day ("Ice Conditions", "Estimated", "Partial Day"), blank if none |

`return_periods.csv`, a dense grid for drawing curves: 68 return periods from 1.05 to 500 years, including the standard ones

| Column | Meaning |
|---|---|
| station_id | series id |
| distribution | readable fit name, e.g. "GEV (L-moments)", "LP3 (moments of logs)", "Gumbel (MLE)" |
| fit | short code: GEV-LMOM, GEV-MLE, LP3-MOM, LP3-LMOM, GUM-LMOM, GUM-MLE |
| return_period_yr | T in years |
| flow_m3s | fitted flow |
| lower_m3s, upper_m3s | 90% CI (5th and 95th percentiles), nonparametric bootstrap, 1000 resamples |
| preferred | True for the one preferred fit per series |

`return_levels.csv`, the same at T = 2, 5, 10, 20, 25, 50, 100, 200, 500 with more context

| Column | Meaning |
|---|---|
| station, station_name | series id and name |
| fit, distribution, method | short code, family (GEV, LP3, GUM) and method (LMOM, MLE, MOM) |
| return_period_yr, aep | return period and annual exceedance probability (1/T) |
| flow_cms, ci_lower_cms, ci_upper_cms | flow and 90% bootstrap CI |
| ci_level | 0.9 |
| n_years, record_start, record_end | record used |
| preferred | as above |

`fit_stats.csv` (and the fuller `fit_summary.csv`)

| Column | Meaning |
|---|---|
| station_id, distribution, fit | as above |
| ad_stat, ad_p | Anderson–Darling statistic and parametric bootstrap p-value (300 sims) |
| ks_stat, ks_p | Kolmogorov–Smirnov statistic and bootstrap p-value |
| loglik, aic | log-likelihood at the fitted parameters (LP3 in flow units, so it compares with the others) and AIC |
| params | fitted parameters as text. GEV shape k uses the Hosking / scipy sign, so k < 0 means a heavy upper tail |
| preferred | as above |

`trend.csv`, one row per series

| Column | Meaning |
|---|---|
| mk_tau, mk_p_value | Mann–Kendall tau and two-sided p |
| mk_p_value_hamed_rao | p with the Hamed–Rao autocorrelation correction |
| sen_slope_m3s_per_yr | Sen's slope |
| pettitt_change_after, pettitt_p_value | last year before the Pettitt change point, and its approximate p |

`checks.csv` has every record check for the two full records (column names match the tests listed in the Method section). `nonstationary.csv` has the trend-GEV parameters, the likelihood ratio test and the effective 100-year flows, plus a row explaining why Headingley was skipped.

## Folder layout

```
LICENSE            MIT
data/raw/          API pulls as downloaded (daily, annual stats, peaks, metadata)
data/processed/    annual max series and per-year record checks
src/               the scripts above
outputs/           result tables (documented above)
figures/           series, frequency curve, Q-Q and non-stationary plots
notes/errors.md    everything that went wrong along the way and what I did about it
```

## Status and next steps

Finished: the download and record checks, the six fits per series with bootstrap CIs and bootstrap goodness-of-fit, the non-stationary GEV for Emerson, the output tables for the dashboard, and the write-up. The whole chain reruns from scratch and gives the same numbers. Every problem I hit is in `notes/errors.md`.

Open, in rough order of how much I'd want them:

- Bring in the pre-gauge historical floods and refit with Bulletin 17C's EMA. That is the proper fix for the poorly constrained upper tail at Emerson.
- Find out what the HYDAT regulation flag at Emerson actually refers to, and check it against the US operating studies. At the moment that is an assumption.
- Try a step change in location at the Pettitt point, in place of the linear trend. The post-1965 tests lean that way and I haven't fitted it.
- Run the Multiple Grubbs–Beck test and a regional skew for LP3 if a Manitoba generalized skew can be found.
- Naturalised flows for Headingley, or a station upstream of the Portage Diversion, to describe the natural hazard separately from the regulated one.

Further out, the same pipeline should extend to more stations, and with several gauges a regional analysis (L-moment ratios across the Red and Assiniboine basins) would tighten the tails further.

## Licence

The code is MIT, see `LICENSE`. The HYDAT data is Environment and Climate Change Canada's, under the Open Government Licence – Canada.

## References

- England, J.F., Cohn, T.A., Faber, B.A., Stedinger, J.R., Thomas, W.O., Veilleux, A.G., Kiang, J.E., Mason, R.R. (2019). Guidelines for Determining Flood Flow Frequency, Bulletin 17C. USGS Techniques and Methods 4-B5.
- Interagency Advisory Committee on Water Data (1982). Guidelines for Determining Flood Flow Frequency, Bulletin 17B. USGS, Reston VA.
- Hosking, J.R.M. (1990). L-moments: analysis and estimation of distributions using linear combinations of order statistics. Journal of the Royal Statistical Society B, 52(1), 105–124.
- Hosking, J.R.M., Wallis, J.R. (1997). Regional Frequency Analysis: An Approach Based on L-Moments. Cambridge University Press.
- Coles, S. (2001). An Introduction to Statistical Modeling of Extreme Values. Springer.
- Rao, A.R., Hamed, K.H. (2000). Flood Frequency Analysis. CRC Press.
- Mann, H.B. (1945). Nonparametric tests against trend. Econometrica, 13(3), 245–259.
- Kendall, M.G. (1975). Rank Correlation Methods, 4th ed. Griffin, London.
- Hamed, K.H., Rao, A.R. (1998). A modified Mann-Kendall trend test for autocorrelated data. Journal of Hydrology, 204, 182–196.
- Sen, P.K. (1968). Estimates of the regression coefficient based on Kendall's tau. Journal of the American Statistical Association, 63, 1379–1389.
- Pettitt, A.N. (1979). A non-parametric approach to the change-point problem. Applied Statistics, 28(2), 126–135.
- Wald, A., Wolfowitz, J. (1943). An exact test for randomness in the non-parametric case based on serial correlation. Annals of Mathematical Statistics, 14(4), 378–388.
- Grubbs, F.E., Beck, G. (1972). Extension of sample sizes and percentage points for significance tests of outlying observations. Technometrics, 14(4), 847–854.
- Stephens, M.A. (1974). EDF statistics for goodness of fit and some comparisons. Journal of the American Statistical Association, 69, 730–737.
- Cunnane, C. (1978). Unbiased plotting positions, a review. Journal of Hydrology, 37, 205–222.
- Burn, D.H., Whitfield, P.H. (2016). Changes in floods and flood regimes in Canada. Canadian Water Resources Journal, 41(1–2), 139–150.
- Serinaldi, F., Kilsby, C.G. (2015). Stationarity is undead: Uncertainty dominates the distribution of extremes. Advances in Water Resources, 77, 17–36.
- Manitoba Transportation and Infrastructure, Portage Diversion and Shellmouth Dam pages (gov.mb.ca/mti/wms), for the dates of operation.
- Environment and Climate Change Canada. HYDAT National Water Data Archive, via MSC GeoMet (api.weather.gc.ca). Open Government Licence – Canada.

# Errors and snags

Running log of what went wrong while building this. Newest at the bottom.

**2026-12-09, venv install looked fine but installed nothing.**
I chained `python -m venv` and `pip install -q ... | tail` into one shell command. The shell call hit its 2 minute limit and got pushed to the background, and because of `-q` piped into `tail` there was no output at all, so I only noticed when `site-packages` still had nothing but pip in it. Lesson: don't hide pip output. Re-ran the install on its own with the log written to a file.

**2026-12-09, Water Office metadata URL ignores the station number.**
`station_metadata/station_result_e.html?stn=05OC001` returns a CSV of every station in Canada (about 9000 rows), not just the one asked for. Not a problem once I knew, `download.py` filters it down to the station's row before saving.

**2026-12-09, Emerson is flagged regulated.**
I went in assuming Emerson was the "natural" station and Headingley the regulated one. HYDAT has both flagged `R`. For Emerson I assume the flag is for the US side (Orwell Dam on the Otter Tail, Lake Traverse / Bois de Sioux structures, Red Lake reservoirs), which hold back a small share of a ~100,000 km² basin. Not an error as such, but it changes how the homogeneity results should be read, so it's written up in the README instead of glossed over.

**2026-12-09, pip stalled on the scipy wheel.**
Second try at the install sat on "Downloading scipy ... 20.5 MB", hit "Connection interrupted while downloading" and was still trying to resume when my session ended. Several other projects in this folder were installing at the same time, so the connection was probably just saturated. Next day I switched to `uv pip install --python .venv/bin/python ...`, which had the wheels cached and finished in seconds. `pip install -r requirements.txt` still works if you have the bandwidth, uv is just faster.

**2026-12-10, pandas 3 deprecation warning flood.**
`build_series.py` printed a `Pandas4Warning` for every year because `Timestamp.dayofyear` is on its way out. Swapped the leap-year check over to `calendar.isleap(year)`, which is what I meant anyway.

**2026-12-10, Grubbs-Beck line squashed the series plot.**
For Emerson the upper Grubbs-Beck limit is about 6,850 m³/s, nearly twice the 1997 flood. Drawing it pushed every bar into the bottom half of the plot. Now only the low limit is drawn, both values go in the legend, and the y-axis is capped at 1.25 times the record max. I also changed "p=0.00" labels to "p<0.001".

**2026-12-10, regulation test at Headingley came back "no change".**
This looked wrong. Mann-Whitney on before and after 1970 gives p = 0.18, but the 90th percentile drops from 530 to 380 m³/s, and the 2011 flood (huge upstream) only reached 545 m³/s at Headingley. Mann-Whitney compares medians, and regulation here clips the big years while leaving the ordinary ones alone. I added a two-sample KS test, which also isn't significant (p = 0.30). With only five or six top-decile years on each side, neither test has the power to see it. I didn't fix anything, I just report the numbers as they are, and I fit the post-1970 record on its own anyway because the physical reason for a break is known.

**2026-12-10, fit run killed with exit 144.**
The first full `fit.py` run died partway with exit code 144 and no traceback. Nothing was wrong with the script. The process got killed from outside. Later I found out why: the dashboard project (11) was testing a copy of these scripts and ran `pkill -f "src/(download|build_series|checks|fit|nonstationary).py"` to stop it. That pattern matches my process too, since the path is the same. Restarted it detached (`nohup ... &`) with `python -u` so progress showed in the log. Note for later: `pkill -f` on a relative script path will hit any project with the same layout. It ran through in about 6 minutes, most of that the GEV-MLE bootstraps (around 1 minute per series).

**2026-12-10, API paging returned duplicate and missing days.**
The worst one. I re-ran `run_all.sh` from scratch to check reproducibility, and `build_series.py` crashed with `TypeError: cannot use 'pandas.Series' as a dict key`. Headingley's daily file had the right row count (41,273), but its last date was 2002-10-02 instead of 2025-12-31. GeoMet's `/items` endpoint doesn't guarantee an order unless you pass `sortby`, so with `limit`/`offset` paging, one page can repeat rows from another while whole stretches never come back. The crash happened because a duplicated peak date made `.get(date)` return a Series.
Fix: `download.py` now passes `sortby=DATE` (or `IDENTIFIER` for the annual tables). It also refuses to save if the row count differs from the API's `numberMatched` or if any key is duplicated. I checked the files from the first download, the ones the results were built on: no duplicate dates, no missing days, full span for both stations. The first pull just got lucky, so no results changed. A re-download gave byte-identical daily files.
Lesson: a matching row count proves nothing. Check the keys too.

**2026-12-25, README claim about autocorrelation was wrong.**
Re-reading the write-up against the output files, I had said Emerson's significant lag-1 autocorrelation "on its own would inflate a plain Mann-Kendall result". That didn't sit right with the Hamed-Rao variance factor, which came out at 0.49 (a factor below 1 makes the test stronger, not weaker). I looked at it properly. After detrending, the only significant autocorrelations are at lags 11 and 38, both negative, which is what pulls the factor down. The lag-1 value of 0.25 on the raw series is mostly the shift in the mean: within 1965-2024 it is 0.07, and after taking out the mean on each side of the Pettitt split it is 0.10, under the 0.185 limit. So there is no real year-to-year dependence and the trend result stands, but my explanation was backwards. Rewrote that paragraph and added `lag1_r_step_resid` to `checks.py` and `outputs/checks.csv` so the numbers can be reproduced. Nothing else changed.

**2026-12-25, other README fixes.**
I had written that the instantaneous peak record "has only been kept consistently in recent decades", which was a guess. The data says it starts in 1955 at both stations (57 years at Emerson, 62 at Headingley). Shellmouth Dam was given as 1972, but Manitoba's pages give both 1971 and 1972, so it now says "around 1971-72". The Q-Q comment about Headingley's S-shape now says it applies to the GEV and Gumbel fits, since the LP3 plots look better. Took the internal "project 11" label out of the README and a script header. The citations were checked: Serinaldi and Kilsby (2015) and Burn and Whitfield's page range and title both exist as cited. I couldn't confirm the volume number for Burn and Whitfield from the listing I found, so that detail is from memory.

**2026-12-25, closing out this round.**
Open items are listed under "Status and next steps" in the README. Nothing is broken that I know of. The full chain was last run end to end on 2026-12-10, and `checks.py` was rerun today with the extra column (its other outputs and figures did not change).

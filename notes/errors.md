# Errors and snags

Running log of what went wrong while building this. Newest at the bottom.

**2026-12-09, venv install looked fine but installed nothing.**
I chained `python -m venv` and `pip install -q ... | tail` into one shell command. The shell call hit its 2 minute limit and got pushed to the background, and because of `-q` piped into `tail` there was no output at all, so I only noticed when `site-packages` still had nothing but pip in it. Lesson: don't hide pip output. Re-ran the install on its own with the log written to a file.

**2026-12-09, Water Office metadata URL ignores the station number.**
`station_metadata/station_result_e.html?stn=05OC001` returns a CSV of every station in Canada (about 9000 rows), not just the one asked for. Not a problem once I knew, `download.py` filters it down to the station's row before saving.

**2026-12-09, Emerson is flagged regulated.**
I went in assuming Emerson was the "natural" station and Headingley the regulated one. HYDAT has both flagged `R`. For Emerson that comes from the US side (Orwell Dam on the Otter Tail, Lake Traverse / Bois de Sioux structures, Red Lake reservoirs), which hold back a small share of a ~100,000 km² basin. Not an error as such, but it changes how the homogeneity results should be read, so it's written up in the README instead of glossed over.

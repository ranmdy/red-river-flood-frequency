#!/bin/sh
# Whole chain, download to tables. Takes a few minutes, mostly the bootstraps.
set -e
cd "$(dirname "$0")"
PY=${PY:-.venv/bin/python}
$PY src/download.py
$PY src/build_series.py
$PY src/checks.py
$PY src/fit.py
$PY src/nonstationary.py
$PY src/export_outputs.py

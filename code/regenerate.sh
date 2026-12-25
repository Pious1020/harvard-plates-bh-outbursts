#!/bin/zsh
set -euo pipefail
cd "${0:A:h}"
mkdir -p "$PWD/.tmp"
export TMPDIR="$PWD/.tmp" MPLCONFIGDIR="$PWD/.mplcache" XDG_CACHE_HOME="$PWD/.cache"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
py=/Users/piousvir/Documents/math/space/.venv/bin/python
"$py" apass.py
"$py" monitor/fetch.py
"$py" extract.py
"$py" response.py > response.log
"$py" replay.py > replay.log
"$py" single.py > single.log
"$py" bat.py > bat.log
"$py" inference.py > inference.log
"$py" extension.py > extension.log
"$py" benchmark.py > benchmark.log
"$py" fieldcheck.py > fieldcheck.log
"$py" scatter.py > gamma.log
"$py" stress.py > stress.log
"$py" verify.py > verify.log
"$py" chart.py

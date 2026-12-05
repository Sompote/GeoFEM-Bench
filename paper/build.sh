#!/bin/sh
# Rebuild figures, statistics and result tables from the benchmark and the blind run, then manu.pdf.
# Fetch the latest blind-run results first with: ../tools/blind/box.sh fetch
cd "$(dirname "$0")" && python3 make_workflow.py && python3 make_diagrams.py && python3 make_figs.py && tectonic -X compile manu.tex

#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python exact.py > exact.txt
python slope.py > slope.txt
python profiles.py > profiles.txt
python spectrum.py > spectrum.csv
python spinodal_response.py > spinodal_response.csv
python collocation.py > collocation.txt
python radial.py > radial.csv
python mixed.py > mixed.csv
python finite3.py
python grid.py
python roots.py > roots.txt
python control.py > control.txt
python stats.py > stats.txt
python figures.py
cd spatial
python spatial.py
python match.py
python plot.py
python pair.py > pair.txt

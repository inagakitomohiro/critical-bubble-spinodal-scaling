"""Numerical regression checks. Run from the extracted release directory."""
from pathlib import Path
import subprocess
import sys
import numpy as np
import pandas as pd

if not __debug__:
    raise RuntimeError("Run without Python optimization so assertions are active.")
root = np.fromstring(Path("collocation.txt").read_text().splitlines()[0], sep=",")
assert root[3] == 4 and abs(root[2] - 3.16352097591) < 1.e-7
assert abs(root[5] + root[6]) < 1.e-8 and abs(root[7]) < 1.e-8
print("Quartic cancellation dimension", root[2], flush=True)
grid = pd.read_csv("grid3.csv")
assert len(grid) == 804 and (grid.groupby("model").size() == 201).all()
assert (grid.negative < 0).all() and grid.mu.between(0, 2, inclusive="neither").all()
test = pd.read_csv("check3.csv")
both = grid.merge(test, on=["model", "q"], validate="one_to_one")
assert len(both) == len(test) == 44
err = (both.mu_x - both.mu_y).abs().max()
assert err < 1.e-9
print("Maximum level discrepancy at 44 common points", err, flush=True)
checks = pd.read_csv("spatial/checks.csv")
row = checks[(checks.L == 42) & (checks.q == 0) & (abs(checks.d - root[2]) < 1.e-7)].iloc[0]
assert abs(row.y2_log - 0.40794) < 5.e-6
print("Logarithmic second-moment derivative", row.y2_log, flush=True)
subprocess.run([sys.executable, "check_fig5.py"], check=True)

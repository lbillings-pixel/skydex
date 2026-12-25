"""Distance ranges on a grid of 0.5 per cent around the range found by freedist.py (steps of 4 per cent), for reporting only: the acceptance
rule keeps the coarse range. usage: fine.py <table.npz> <checks.json> <out.json>"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import freedist  # noqa: E402

Z = np.load(sys.argv[1]); t, x, y = Z["t"], Z["x"], Z["y"]; s = np.hypot(np.hypot(Z["ra_psf_err"], Z["dec_psf_err"]) / np.sqrt(2), 0.009); C = json.load(open(sys.argv[2])); w = []
for r in C:
    f = r["free"]; a, b = np.log(f["lo"] / 1.09), np.log(f["hi"] * 1.09); freedist.GRID = np.exp(np.linspace(a, b, int((b - a) / 0.005) + 2)); i = np.array(r["rows"])
    c = freedist.chi2_curve(t[i], x[i], y[i], s[i]); k = max(1.0, c.min() / max(2 * len(i) - 6, 1)); ok = c <= c.min() + 9 * k  # as in freedist.distance_range
    q = dict(best=round(float(freedist.GRID[c.argmin()]), 2), lo=round(float(freedist.GRID[ok].min()), 2), hi=round(float(freedist.GRID[ok].max()), 2), at_edge=bool(ok[0] or ok[-1])); r["free_coarse"] = f; r["free"] = q; w.append((q["lo"] / f["lo"], q["hi"] / f["hi"]))
json.dump(C, open(sys.argv[3], "w")); w = np.array(w); print(len(C), "fine/coarse limits: low", w[:, 0].min().round(3), w[:, 0].max().round(3), "high", w[:, 1].min().round(3), w[:, 1].max().round(3), "| ranges cut by the fine grid:", sum(r["free"]["at_edge"] for r in C), "| coarse low limit >= 8 but fine below:", sum(r["free"]["lo"] < 8 for r in C))

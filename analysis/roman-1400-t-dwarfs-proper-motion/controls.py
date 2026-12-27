"""Two checks made after the selection. usage: controls.py <the eight arguments of leak.py, the last being survivors.json> <out.json>
1. The one published T dwarf in the field that VIDEO can see: SHELLQs J022144.40-053008.6, T2 (Matsuoka+2019, 1908.07910). T2 is outside the T4+ cuts.
2. Direction of the survivors' motions against the drift expected of nearby stars (Galactic lag and the Sun's own motion)."""
import json, sys
from pathlib import Path
import numpy as np
H = Path(__file__).resolve().parent; svf, out_ = sys.argv[8:10]; sys.argv = sys.argv[:9]; __file__ = str(H / "leak.py")
exec((H / "leak.py").read_text(encoding="utf8").split("# --- a. ordinary stars of the field")[0])
ra, de = (2 + 21 / 60 + 44.40 / 3600) * 15, -(5 + 30 / 60 + 8.6 / 3600); d = np.hypot((A[:, 16] - ra) * np.cos(np.radians(de)), A[:, 17] - de) * 3600; i = int(np.argmin(d)); mv = moved(A[i:i + 1]); o = A[i, 8:10]
c = cuts({b: M[b][i:i + 1] for b in BD}, {b: err[b][i:i + 1] for b in BD})
t2 = dict(separation_arcsec=round(float(d[i]), 2), J_eso=round(float(A[i, 4]), 2), offset_J=[round(float(x), 3) for x in o], moved=bool(mv[0]), F087_F129=round(float(M["f087"][i] - M["f129"][i]), 2), F106_F129=round(float(M["f106"][i] - M["f129"][i]), 2), F129_F146=round(float(M["f129"][i] - M["f146"][i]), 2), F129_F213=round(float(M["f129"][i] - M["f213"][i]), 2), passes_cuts=bool(c[0]))
off = np.array([r["offset_arcsec"]["J"] for r in json.load(open(svf))["rows"]]); p = off @ lag(); r = dict(along=int((p > 0).sum()), against=int((p <= 0).sum()), mean_offset=off.mean(0).round(3).tolist(), lag_direction=lag().round(2).tolist())
json.dump(dict(shellqs_T2=t2, direction=r), open(out_, "w"), indent=1); print(t2, r)

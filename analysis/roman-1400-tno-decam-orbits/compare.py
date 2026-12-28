"""Registered check of the controls: our frozen predicted positions (<id>_final.json, committed) against @VictorLiwentao's published tables.
usage: compare.py <data dir> <results dir> <directory with the published s084-909-day-arc and vg39-4391-day-arc tables>   -> controls_compare.json
images: his place for each DECam image against our orbit at the same time.  orbit: his published state (MJD 61400 TDB, barycentric) against ours in every exposure of our own list."""
import sys, json, csv, io
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o
D, OUT, PUB = map(Path, sys.argv[1:4]); R = o.Ref(D / "ref"); res = {}
sec = {}; [sec.update(json.load(open(PUB / "s084-909-day-arc" / f"sections-{i}.json"))) for i in range(3)]
T = lambda t: list(csv.DictReader(io.StringIO(t)))
def state(r): return [float(r[k]) for k in ("x", "y", "z")], [float(r[k]) for k in ("vx", "vy", "vz")]
def season(t): return 2023 if t < 60370 else 2024 if t < 60735 else 2025
fit = T((PUB / "vg39-4391-day-arc" / "final_fit.csv").read_text()); st = T((PUB / "vg39-4391-day-arc" / "final_stats.csv").read_text())
mod = T(sec["models.csv"]); print("S084 models:", [r["model"] for r in mod])
pub = {"R1400-S084": ([(float(r["mjd"]), float(r["ra0"]), float(r["de0"])) for r in T(sec["chips.csv"])], state(next(r for r in mod if r["model"].startswith("joint")))),
       "R1400-K004": ([(float(r["mjd"]), float(r["ra"]), float(r["de"])) for r in fit if r["instrument"] == "D"], state(next(r for r in st if r["tag"] == "all")))}
for i, (im, (x, v)) in pub.items():
    F = json.load(open(OUT / f"{i}_final.json")); B = np.array(F["B"]); p = np.array(F["p"]); z = res[i] = {}
    t = np.array([r[0] for r in im]); h = o.tan(np.array([r[1] for r in im]), np.array([r[2] for r in im]), B); d = np.hypot(*(h - o.path(p, B, t, R.ctio(t), R)[0]).T); y = np.array([season(k) for k in t])
    for s in sorted(set(y)): z[f"images_{s}"] = dict(n=int((y == s).sum()), median=float(np.median(d[y == s])), max=float(d[y == s].max()))
    ph = o.params(np.array(x), np.array(v), B)[0]; P = F["positions"]; ut = np.unique([r["mjd_utc"] for r in P]); q = o.path(np.array([p, ph]), B, ut, R.ctio(ut), R); e = np.hypot(*(q[0] - q[1]).T); at = dict(zip(ut, e))
    for s in (2024, 2025): w = np.array([at[r["mjd_utc"]] for r in P if r["season"] == s]); z[f"orbit_{s}"] = dict(n=len(w), median=float(np.median(w)), max=float(w.max()))
    z["elements"] = dict(ours={k: F["elements"][k]["value"] for k in "aeiq"}, published={k: float(a[0]) for k, a in zip("aeiq", o.elements(ph, B))}); z["passed"] = all(z[f"orbit_{s}"]["median"] <= .5 for s in (2024, 2025)) and all(z[k]["median"] <= .5 for k in ("images_2024", "images_2025") if k in z)
    print(i, json.dumps(z, indent=1))
(OUT / "controls_compare.json").write_text(json.dumps(res, indent=0) + "\n", newline="\n")

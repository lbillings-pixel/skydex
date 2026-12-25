"""Was a catalogued body imaged and detected? 2017 SN403 from SkyBoT (geocentre, two times), shifted to Roman's position.
usage: missed.py <table.npz> <real.json> <cat dir> <skybot t1.json> <skybot t2.json>   (times in the file names; Roman-Earth vector as in prior/full/sn403.py)"""
import json
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pyarrow.parquet as pq  # noqa: E402
from load import tan  # noqa: E402
from plant import inside, tan_poly  # noqa: E402
from run_search import CUT  # noqa: E402

Z = np.load(sys.argv[1]); X = json.load(open(sys.argv[1].replace(".npz", "_exp.json"))); S = np.array([.0032, -.00687, -.00399]); P = []
hms = lambda s, k: (lambda v: (-1 if s.strip()[0] == "-" else 1) * (abs(v[0]) + v[1] / 60 + v[2] / 3600) * k)([float(q) for q in s.replace(":", " ").split()])
for f in sys.argv[4:6]:
    b = next(q for q in json.load(open(f)) if q["Name"] == "2017 SN403"); a, d = np.radians(hms(b["RA (hms)"], 15)), np.radians(hms(b["DEC (dms)"], 1)); v = b["dg (ua)"] * np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]) + S
    x, y = tan(np.degrees(np.arctan2(v[1], v[0])), np.degrees(np.arcsin(v[2] / np.linalg.norm(v)))); P.append((float(re.search(r"_(\d{5}\.\d)", f)[1]) - 61397, float(x), float(y)))
(t0, x0, y0), (t1, x1, y1) = P; vx, vy = (x1 - x0) / (t1 - t0), (y1 - y0) / (t1 - t0); print("rate arcsec/h", round(vx / 24, 2), round(vy / 24, 2)); near = json.load(open(sys.argv[2])); n = 0
for i, e in enumerate(X):
    x, y = x0 + vx * (e["t"] - t0), y0 + vy * (e["t"] - t0)
    if not inside(tan_poly(e), np.array([x]), np.array([y]))[0]: continue
    n += 1; t = pq.read_table(Path(sys.argv[3]) / (e["file"] + ".parquet"), columns=["ra_psf", "dec_psf", "psf_flux", "psf_flux_err", "psf_gof", "sharpness", "semimajor", "warning_flags"]); c = {k: t[k].to_numpy(zero_copy_only=False).astype(float) for k in t.column_names}; cx, cy = tan(c["ra_psf"], c["dec_psf"]); r = np.hypot(cx - x, cy - y); o = [j for j in np.argsort(np.where(np.isfinite(r), r, 9e9))[:25] if r[j] < 12]
    k = np.where(Z["img"] == i)[0]; rs = np.hypot(Z["x"][k] - x, Z["y"][k] - y)
    print(e["file"], "t %.3f" % e["t"], "| moving-source table within 12 arcsec:", [(round(float(Z["x"][q] - x), 2), round(float(Z["y"][q] - y), 2), round(float(31.4 - 2.5 * np.log10(Z["psf_flux"][q])), 2)) for q in k[rs < 12]], "| catalogue AB<25.5 within 12:", [(round(float(cx[j] - x), 2), round(float(cy[j] - y), 2), round(float(31.4 - 2.5 * np.log10(c["psf_flux"][j])), 2), "gof %.1f sh %.2f a %.2f" % (c["psf_gof"][j], c["sharpness"][j], c["semimajor"][j])) for j in o if c["psf_flux"][j] > 10 ** (.4 * (31.4 - 25.5))])
print("exposures covering", n); x, y = x0 + vx * (1.2 - t0), y0 + vy * (1.2 - t0); print("nearest chains", sorted((round(float(np.hypot(q["x"] - x, q["y"] - y)), 1), q["n"], q["epochs"], q["rate"], q["dist"]) for q in near)[:3])

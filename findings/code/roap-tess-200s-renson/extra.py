"""Replacement pixel controls (A5), alias test and rotation period.
usage: extra.py controls <loop/tools> <targets/controls dir> <cut_dir> <out> | extra.py alias <lc_dir> <out>"""
import json, math, sys, warnings
from pathlib import Path
import numpy as np
from astropy.timeseries import LombScargle
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pixels, search  # noqa: E402
warnings.filterwarnings("ignore")


def controls(tools, data, tl, cut, out):
    P = json.load(open(f"{data}/controls_freq.json")); C = {r["tic"]: r for r in json.load(open(f"{data}/s_controls.json"))}; pos = {}; want = (363716787, 434449811, 294266638)
    for p in Path(tl).glob("*.csv"):
        for l in p.read_text().splitlines():
            c = l.split(",")
            if c[0].isdigit() and int(c[0]) in want:
                pos[int(c[0])] = (float(c[4]), float(c[5]))
    pixels.STARS = {t: (*pos[t], [round(P[str(t)][0], 2)], [C[t]["sectors"][-1][0]]) for t in want}
    pixels.download(tools, cut); pixels.measure(cut, out)


def alias(lc, out):
    res = {}
    for t, (ra, de, fs, S) in pixels.STARS.items():
        L = []
        for s in S:
            p = Path(lc) / f"hlsp_qlp_tess_ffi_s{s:04d}-{t:016d}_tess_v01_llc.fits"
            if p.exists():
                tt, y = search.load(p); c = search.clean(tt, y); L.append((s, tt, y / np.median(y) - 1, c))
        if not L:
            continue
        r = res[str(t)] = dict(freqs=[]); fr = np.arange(0.05, 3, 0.002)
        for f in fs:
            row = {}
            for nm, c0 in (("f", f), ("432-f", 432 - f)):
                g = np.arange(c0 - 0.06, c0 + 0.06, 0.0005); pk = []
                for s, _, _, (a, b, _) in L:
                    b = b - b.mean(); pw = LombScargle(a, b, normalization="psd", fit_mean=False, center_data=False).power(g, method="slow"); k = int(pw.argmax()); am = 2 * math.sqrt(pw[k] / len(a))
                    e = math.sqrt(6) / math.pi * (b.std() / math.sqrt(len(a) / 2) / max(am, 1e-12)) / (a[-1] - a[0]); pk.append((s, round(float(g[k]), 4), round(e, 4), round(am * 1e6, 1)))
                v = np.array([q[1] for q in pk]); w = np.array([q[2] for q in pk]) ** -2.; m = (v * w).sum() / w.sum(); row[nm] = dict(per_sector=pk, mean=round(float(m), 4), chi2=round(float(((v - m) ** 2 * w).sum()), 1), dof=len(v) - 1)
            r["freqs"].append(row); print(t, f, row)
        P = np.sum([LombScargle(a, y).power(fr) for _, a, y, _ in L], 0); k = int(P.argmax()); r["rotation"] = dict(P_days=round(float(1 / fr[k]), 3), mean_power=round(float(P[k] / len(L)), 3)); print("   strongest slow period", r["rotation"])
    json.dump(res, open(out, "w"), indent=0)


controls(*sys.argv[2:7]) if sys.argv[1] == "controls" else alias(*sys.argv[2:4])

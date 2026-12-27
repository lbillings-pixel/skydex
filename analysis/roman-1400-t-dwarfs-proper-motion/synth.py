"""Synthetic AB colours of SpeX dwarfs (SPLAT library) in Roman and VISTA filters. usage: synth.py <dir with spex/, *.dat, spex_list.json> <sanghi csv> <out.json>"""
import csv, gzip, io, json, sys
from pathlib import Path
import numpy as np
from astropy.io import fits
d = Path(sys.argv[1]); F = {}
for b, f in (("F087", "F087"), ("F106", "F106"), ("F129", "F129"), ("F146", "F146"), ("F213", "F213"), ("Y", "VISTA.Y"), ("J", "VISTA.J"), ("H", "VISTA.H"), ("Ks", "VISTA.Ks")):
    F[b] = np.loadtxt(d / (f + ".dat")).T
def ab(w, f, b):
    x, t = F[b]; k = t > .01 * t.max()
    if w.min() > x[k].min() + 30 or w.max() < x[k].max() - 30: return np.nan
    g = np.linspace(x[k].min(), x[k].max(), 3000); T = np.interp(g, x, t); y = np.interp(g, w, f); s = (y * T * g).sum() / (T / g).sum()
    return -2.5 * np.log10(s) if s > 0 else np.nan
out = []
for r in json.load(open(d / "spex_list.json")):
    p = d / "spex" / r["file"]
    if not p.exists(): continue
    raw = p.read_bytes(); raw = gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw
    a = fits.open(io.BytesIO(raw))[0].data; w, f = np.array(a[0], float), np.array(a[1], float); w = w * 1e4 if np.nanmax(w) < 100 else w; k = np.isfinite(w) & np.isfinite(f); m = {b: ab(w[k], f[k], b) for b in F}
    out.append({**{x: r[x] for x in ("name", "type", "num", "poor", "vtan")}, **{b: (None if not np.isfinite(m[b]) else round(float(m[b] - m["F129"]), 3)) for b in F}})
json.dump(out, open(sys.argv[3], "w"), indent=0); print(len(out))
# check against Sanghi+2024, same objects by type
S = list(csv.DictReader(open(sys.argv[2], encoding="utf8"))); g = lambda r, k: float(r["Roman_" + k] or "nan"); col = lambda r, b: np.nan if r[b] is None else r[b]
for lo, hi in ((6, 10), (10, 15), (15, 20), (20, 23), (24, 26), (26, 29)):
    A = [r for r in out if lo <= r["num"] < hi and not r["poor"]]; B = [r for r in S if lo <= float(r["Spectral Type"] or -1) < hi]
    print(lo, hi, len(A), {b: (round(float(np.nanmedian([col(r, b) for r in A])), 2), round(float(np.nanmedian([g(r, b) - g(r, "F129") for r in B])), 2)) for b in ("F106", "F146", "F213")}, "F087", round(float(np.nanmedian([col(r, "F087") for r in A])), 2))
print("metal-poor: type, F087, F106, F146, F213 minus F129; H-J")
for r in sorted((r for r in out if r["poor"]), key=lambda r: r["num"]): print(r["name"][:22].ljust(22), r["type"][:9].ljust(9), r["poor"], *(r[b] for b in ("F087", "F106", "F146", "F213")), round(col(r, "H") - col(r, "J"), 2), r["vtan"])

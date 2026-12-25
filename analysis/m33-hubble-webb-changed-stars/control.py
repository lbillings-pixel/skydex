"""Gate 1: changes planted in the real mosaics at displaced positions, measured and classified by the code used on the real stars. Real stars enter only through the central part of their residuals.

usage: control.py <data dir> <phatter_bright.csv> <proc dir> <out.json>
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mos

LEVEL, LOSS = dict(f150w=3000.0, f090w=3000.0, f212n=np.inf), 0.78  # cores above this level read low by about 20%; amendment A1
CASES = {"none": (0, 0, 0), "+1.0": (1, 1, 1), "+2.0": (2, 2, 2), "+3.0": (3, 3, 3), "-1.0": (-1, -1, -1), "-2.0": (-2, -2, -2), "erased": (99, 99, 99), "dust A_V=10": (2.0, 1.2, 4.7)}  # F150W, F212N, F090W


def main(data, csv, proc, out):
    D, H, G = mos.stars(csv); rng = np.random.default_rng(20261224); R = {k: [] for k in CASES}; info = {}; T0 = mos.tiles(proc, D, H)
    for tile in mos.TILES:
        Z = {b: np.load(f"{proc}/m_{b}_{tile}.npz") for b in mos.SW}; M = {b: mos.Mosaic(data, tile, b) for b in mos.SW}; n = len(D); d = {}; pr = {}
        for b in mos.SW:
            M[b].grid = json.load(open(f"{proc}/grid_{b}_{tile}.json")); d[b] = T0[tile, b]; pr[b] = T0[tile, b, "p"]
        ctr = H & np.all([np.abs(d[b]) < 0.5 for b in mos.SW], 0); trip = np.stack([d[b][ctr] for b in mos.SW], 1)
        usable = H & T0[tile, "f150w", "place"] & T0[tile, "f212n", "place"]
        g = np.nonzero(usable & G)[0]; h = rng.permutation(np.nonzero(usable & ~G)[0])[:2000]; J = np.r_[g, h]; ang = rng.uniform(0, 2 * np.pi, len(J)); rad = rng.uniform(1, 3, len(J)) / 3600
        ra = D["ra"][J] + rad * np.cos(ang) / np.cos(np.radians(D["dec"][J])); de = D["dec"][J] + rad * np.sin(ang); nat = trip[rng.integers(0, len(trip), len(J))]; got = {k: {} for k in CASES}; keep = np.ones(len(J), bool)
        for ib, b in enumerate(mos.SW):
            m = M[b]; x, y = m.xy(ra, de); S, fx, fy = m.stamps(x, y); P0 = mos.photometry(S, fx, fy, m.scale); f = 10 ** (-0.4 * (pr[b][J] - 8.90)) / m.jy
            if b == "f150w":
                keep &= np.isfinite(P0[:, 0]) & (P0[:, 0] < 0.58 * f)  # the sample cut "crowding < 0.5 mag" at the displaced place
            z = Z[b]; sel = H[z["idx"]] & (np.abs(d[b][z["idx"]]) < 0.2) & (z["pred"] > 18.0) & (z["pred"] < 19.6) & (D["f160w_crowd"][z["idx"]] < 0.05); T, nt = mos.psf(m, z["x"], z["y"], m.jy, z["pred"], sel); info[f"{b} {tile}"] = nt
            U = [ndimage.shift(T, (v, u), order=3, mode="nearest") for u, v in zip(fx, fy)]
            for k, dm in CASES.items():
                amp = f * 10 ** (-0.4 * (nat[:, ib] + dm[ib])) if dm[0] < 90 else np.zeros(len(J)); Q = S.copy()
                for j in range(len(J)):
                    star = amp[j] * U[j]; star = np.where(star > LEVEL[b], star * LOSS, star); Q[j] += star
                P = mos.photometry(Q, fx, fy, m.scale); q = mos.change(P, pr[b][J], m.jy); sm = mos.smeared(P, pr[b][J], m.jy, T0[tile, b, "wide"], q); got[k][b] = np.where(sm | ~T0[tile, b, "place"][J], np.nan, q)
        for k in CASES:
            c = mos.classify(got[k]["f150w"], got[k]["f212n"], got[k]["f090w"], G[J], T0[tile, "f150w", "sat"][J], T0[tile, "f090w", "sat"][J])
            R[k] += [dict(tile=tile, g=bool(G[J[i]]), h=float(D["f160w_vega"][J[i]]), c=str(c[i]), u=bool(np.isfinite(got["none"]["f090w"][i]) & ~T0[tile, "f090w", "sat"][J[i]]), d=[round(float(got[k][b][i]), 3) for b in mos.SW]) for i in np.nonzero(keep)[0]]
        info[tile] = dict(planted=int(keep.sum()), of=len(J), central=int(ctr.sum()))
    print(info); S = {}
    for k, v in R.items():
        c = np.array([r["c"] for r in v]); g = np.array([r["g"] for r in v]); h = np.array([r["h"] for r in v]); t = np.array([r["tile"] for r in v]); S[k] = {"all": {q: round(float((c == q).mean()), 4) for q in ("V", "F", "B", "S", "")}, "G": {q: round(float((c[g] == q).mean()), 4) for q in ("V", "F", "B", "S", "")}, "n": len(v), "nG": int(g.sum())}
        print(f"{k:12s} n {len(v)}  all {S[k]['all']}  G ({int(g.sum())}) {S[k]['G']}")
        if k in ("+1.0", "-1.0", "none"):
            u = g & np.array([r["u"] for r in v]); print("       class S among G stars with a usable F090W measurement:", int(u.sum()), round(float((c[u] == "S").mean()), 3))
        if k in ("erased", "+2.0", "-2.0"):
            w = {"erased": "V", "+2.0": "F", "-2.0": "B"}[k]; print("      ", w, "by F160W:", [(a, int(s.sum()), round(float((c[s] == w).mean()), 3)) for a in (13.5, 15, 16, 16.5, 17, 17.5, 18) for s in [(h >= a) & (h < a + (1.5 if a < 15 else 1 if a < 16 else 0.5))] if s.sum() > 9], "by tile:", {u: round(float((c[t == u] == w).mean()), 3) for u in mos.TILES})
    json.dump(dict(info=info, summary=S, rows=R), open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:5])

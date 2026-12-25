"""Gates 2-4: known Miras, the nine known movers, the same star in both tiles. Prints rank statistics and the nine known rows only, no other star.

usage: gates.py <data dir> <phatter_bright.csv> <proc dir> <vars dir> <near_sample.json of the earlier run>
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mos
import moved as mv


def main(data, csv, proc, vdir, near):
    D, H, G = mos.stars(csv); n = len(D); T = mos.tiles(proc, D, H); a, b = T["o009", "f150w"], T["o007", "f150w"]; s = H & np.isfinite(a) & np.isfinite(b) & ~T["o009", "f150w", "sat"]; d = (a - b)[s]
    print(f"GATE 4 same star, both tiles: {s.sum()} stars, scatter (1.48 MAD) {1.4826 * np.median(np.abs(d - np.median(d))):.3f}, median {np.median(d):.3f}, largest |difference| {np.abs(d).max():.2f}, above 0.6: {(np.abs(d) > 0.6).sum()}")
    e = (T["o009", "f212n"] - T["o007", "f212n"])[H & np.isfinite(T["o009", "f212n"]) & np.isfinite(T["o007", "f212n"])]; print(f"       F212N, all brightnesses: {len(e)} stars, scatter {1.4826 * np.median(np.abs(e - np.median(e))):.3f}, largest {np.abs(e).max():.2f}, above 0.6: {(np.abs(e) > 0.6).sum()}")
    q = [np.where(H, T["o009", k] - T["o007", k], np.nan) for k in ("f150w", "f212n")]; w = np.isfinite(q[0]) & np.isfinite(q[1]); print(f"       both bands usable in both tiles: {w.sum()} stars, above 0.6 in both bands: {(w & (np.abs(q[0]) > 0.6) & (np.abs(q[1]) > 0.6)).sum()}")
    d150 = np.where(np.isfinite(a), a, b); L = [l for l in open(f"{vdir}/tab_J_AJ_153_170_table2.tsv", encoding="utf-8") if l.strip() and not l.startswith("#")]; hd = [q.strip() for q in L[0].split("\t")]; M = [[q.strip() for q in l.split("\t")] for l in L[3:]]
    mra, mde = (np.array([float(r[hd.index(k)]) for r in M]) for k in ("RAJ2000", "DEJ2000")); col = D["f110w_vega"] - D["f160w_vega"]; red = H & np.isfinite(d150) & (col > 0.7) & (D["f160w_vega"] < 18); R = np.nonzero(red)[0]; mira = []
    for x, y in zip(mra, mde):
        q = np.hypot((D["ra"][R] - x) * np.cos(np.radians(y)), D["dec"][R] - y) * 3600; j = np.argmin(q)
        if q[j] < 0.5:
            mira.append(R[j])
    mira = np.unique(mira); rest = np.setdiff1d(R, mira); C = []; rng = np.random.default_rng(5)
    for i in mira:
        q = np.hypot((D["f160w_vega"][rest] - D["f160w_vega"][i]) / 0.1, (col[rest] - col[i]) / 0.05); C += list(rest[np.argsort(q)[:5]])
    C = np.unique(C); u = mannwhitneyu(np.abs(d150[mira]), np.abs(d150[C]), alternative="greater")
    print(f"GATE 2 known Miras: {len(M)} in the box, {len(mira)} matched within 0.5 arcsec to a red sample star; comparison {len(C)} stars of like F160W and colour; median |D150| {np.median(np.abs(d150[mira])):.3f} against {np.median(np.abs(d150[C])):.3f}; rank test p = {u.pvalue:.1e}")
    N = json.load(open(near)); hp = np.where(np.isfinite(T["o007", "f150w", "p"]), T["o007", "f150w", "p"], T["o009", "f150w", "p"]); print("GATE 3 nine known movers:")
    for m in N:
        i = int(np.argmin(np.hypot((D["ra"] - m["ra"]) * 0.86, D["dec"] - m["dec"]))); t = "o007" if np.isfinite(T["o007", "f150w", "raw"][i]) else "o009"; M1, M2 = mos.Mosaic(data, t, "f150w"), mos.Mosaic(data, t, "f212n")
        for q, bb in ((M1, "f150w"), (M2, "f212n")):
            q.grid = json.load(open(f"{proc}/grid_{bb}_{t}.json"))
        c = mos.classify(*[T[t, k][[i]] for k in mos.SW], G[[i]], T[t, "f150w", "sat"][[i]], T[t, "f090w", "sat"][[i]])[0]; w = mv.moved(M1, M2, D["ra"][i], D["dec"][i], T[t, "f150w", "p"][i], T[t, "f212n", "p"][i], D["ra"], D["dec"], hp)
        print(f"   row {m['row']} (matched row {i}) tile {t} sample H {bool(H[i])} F160W {D['f160w_vega'][i]:.2f} class '{c}' D {[round(float(T[t, k][i]), 2) for k in mos.SW]} raw {[round(float(T[t, k, 'raw'][i]), 2) for k in mos.SW]} ->", "MOVED " + str(w[:2]) if w else "no like star found")


if __name__ == "__main__":
    main(*sys.argv[1:6])

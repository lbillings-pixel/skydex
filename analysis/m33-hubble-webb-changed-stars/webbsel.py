"""Second half of class B: bright Webb F150W sources that no PHATTER star explains (written after the Hubble-selected stars were unblinded, before this part was run).

The rule is the pre-registered one: a source brighter than 18.0 (Vega, on the Hubble F160W scale) without any PHATTER star within 0.10 arcsec that predicts it to within 1.5 mag.
Added, because the mosaics have misaligned patches (amendment A2) and ghosts: the nearest sample stars must pass the local check in F150W and F212N; F212N must confirm the source with a star-like colour;
the place must have PHATTER F160W stars around it; a bright Hubble star that is missing within 5 arcsec marks the source as "moved".

usage: webbsel.py <data dir> <phatter_bright.csv> <proc dir> <phatter trim dir> <out.json>
"""
import glob
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mos


def xy(ra, de):
    return np.c_[(np.asarray(ra) - 23.45) * np.cos(np.radians(30.6)), np.asarray(de) - 30.6] * 3600


def main(data, csv, proc, trim, out):
    D, H, G = mos.stars(csv); T = mos.tiles(proc, D, H); F = sorted(glob.glob(f"{trim}/*_trim.npy")); A = np.concatenate([np.load(f) for f in F]); print("trim files", len(F), "PHATTER rows in the box", len(A))
    q = cKDTree(xy(A["ra"], A["dec"])); box = (D["ra"] > 23.335) & (D["ra"] < 23.575) & (D["dec"] > 30.435) & (D["dec"] < 30.735); e, _ = q.query(xy(D["ra"][box], D["dec"][box])); print("check of the trims against the other archive's bright list: in the box", int(box.sum()), "found within 0.02 arcsec", int((e < 0.02).sum()))
    ok = (A["f160w_snr"] > 4) & (A["f160w_vega"] < 90); h = A["f160w_vega"]; col = np.where((A["f110w_snr"] > 4) & (A["f110w_vega"] < 90), A["f110w_vega"] - h, np.nan); X = xy(A["ra"], A["dec"]); tree = cKDTree(X[ok]); io = np.nonzero(ok)[0]; R = []
    for t in mos.TILES:
        z = np.load(f"{proc}/m_f150w_{t}.npz"); use = H[z["idx"]] & np.isfinite(z["pred"]); c = (D["f110w_vega"] - D["f160w_vega"])[z["idx"]][use]; f = mos.running(c, z["pred"][use] - D["f160w_vega"][z["idx"]][use], np.ones(use.sum(), bool)); mid = float(np.median(z["pred"][use] - D["f160w_vega"][z["idx"]][use])); p = h + np.where(np.isfinite(col), f(np.nan_to_num(col, nan=0.8)), mid)
        w = np.load(f"{proc}/webb_f150w_{t}.npz"); bright = np.isfinite(w["mag"]) & (w["mag"] - mid < 18.0); k = np.nonzero(bright)[0]; W = xy(w["ra"][k], w["dec"][k]); seen = np.array([len(v) for v in tree.query_ball_point(W, 2.0)]) >= 3
        S = np.nonzero(H & np.isfinite(T[t, "f150w", "raw"]))[0]; g = T[t, "f150w", "place"][S] & T[t, "f212n", "place"][S]; _, j = cKDTree(xy(D["ra"][S], D["dec"][S])).query(W, k=5); place = g[j].mean(1) >= 0.8
        expl = np.array([bool(v) and bool(np.any(np.abs(p[io[v]] - w["mag"][i]) < 1.5)) for v, i in zip(tree.query_ball_point(W, 0.10), k)])
        m = mos.Mosaic(data, t, "f212n"); m.grid = json.load(open(f"{proc}/grid_f212n_{t}.json")); n = ~expl & seen & place; kk = k[n]; P = mos.photometry(*m.stamps(*m.xy(w["ra"][kk], w["dec"][kk])), m.scale)
        with np.errstate(all="ignore"):
            m2 = 8.90 - 2.5 * np.log10(P[:, 0] * m.jy)
        z2 = np.load(f"{proc}/m_f212n_{t}.npz"); a, b = np.intersect1d(z["idx"], z2["idx"], return_indices=True)[1:]; hh = H[z["idx"][a]]; cc = (z["mag"][a] - z2["mag"][b])[hh]; lo, hi = np.nanpercentile(cc, [0.5, 99.5]); star = (w["mag"][kk] - m2 > lo - 0.3) & (w["mag"][kk] - m2 < hi + 2.0)
        print(f"{t}: Webb sources brighter than the limit {len(k)}, with PHATTER F160W around {int(seen.sum())}, place usable {int((seen & place).sum())}, explained by a Hubble star {int((seen & place & expl).sum())}, not explained {len(kk)}, of these confirmed in F212N {int(star.sum())} (star colours {lo:.2f} to {hi:.2f})")
        miss = H & np.isfinite(T[t, "f150w", "raw"]) & (T[t, "f150w", "raw"] > 1.5); MX = xy(D["ra"][miss], D["dec"][miss]); MP = T[t, "f150w", "p"][miss]
        for i, s, m22 in zip(kk, star, m2):
            if not s:
                continue
            o = xy(w["ra"][i:i + 1], w["dec"][i:i + 1]); d, j = tree.query(o, k=3); mv = np.hypot(*(MX - o).T); mvd = (mv < 5) & (np.abs(MP - w["mag"][i]) < 0.8)
            br = np.hypot(*(xy(D["ra"], D["dec"]) - o).T); nb = np.nonzero((br < 3) & (T[t, "f150w", "p"] < w["mag"][i] - 2))[0]
            R.append(dict(tile=t, label=int(w["cat"][i, 0]), ra=float(w["ra"][i]), dec=float(w["dec"][i]), h=round(float(w["mag"][i] - mid), 2), col=round(float(w["mag"][i] - m22), 2), nearest=[[round(float(a), 3), round(float(p[io[b]] - w["mag"][i]), 2), round(float(h[io[b]]), 2)] for a, b in zip(d[0], j[0])], moved=round(float(mv[mvd].min()), 2) if mvd.any() else None, bright_near=round(float(br[nb].min()), 2) if len(nb) else None, ci=round(float(w["cat"][i, 13]), 2)))
    json.dump(R, open(out, "w"), indent=1); left = [r for r in R if r["moved"] is None and r["bright_near"] is None]; print("confirmed and unexplained", len(R), "| next to a missing Hubble star of like brightness (moved)", sum(r["moved"] is not None for r in R), "| within 3 arcsec of a star at least 2 mag brighter", sum(r["bright_near"] is not None for r in R), "| left", len(left))
    for r in sorted(left, key=lambda r: r["h"]):
        print("  ", r["tile"], r["label"], f"{r['ra']:.5f} {r['dec']:.5f} H {r['h']} F150W-F212N {r['col']} size {r['ci']} nearest PHATTER (arcsec, predicted minus seen, F160W)", r["nearest"])


if __name__ == "__main__":
    main(*sys.argv[1:6])

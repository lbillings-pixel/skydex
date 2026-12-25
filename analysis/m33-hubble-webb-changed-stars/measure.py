"""Align and measure every sample star in the short-wave mosaics. Prints only totals and the central part of the residuals (|D| < 0.5 mag), as pre-registered.

usage: measure.py <data dir> <phatter_bright.csv> <out dir> [bands, comma separated]
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mos


def main(data, csv, out, bands):
    out = Path(out); out.mkdir(parents=True, exist_ok=True); D, H, G = mos.stars(csv); print("PHATTER bright list", len(D), "sample H", int(H.sum()), "sample G", int(G.sum()))
    for band in bands:
        for tile in mos.TILES:
            m = mos.Mosaic(data, tile, band); x, y = m.xy(D["ra"], D["dec"]); inside = (x > 30) & (y > 30) & (x < m.shape[1] - 30) & (y < m.shape[0] - 30)
            al = inside & H & (D["f160w_vega"] > 16.3) & (D["f160w_vega"] < 18.0) & (D["f160w_crowd"] < 0.2)
            r, ok, N = mos.align(m, D["ra"][al], D["dec"][al]); rr = np.hypot(*r[ok].T)
            idx = np.nonzero(inside)[0]; x, y = m.xy(D["ra"][idx], D["dec"][idx]); S, fx, fy = m.stamps(x, y); P = mos.photometry(S, fx, fy, m.scale)
            with np.errstate(all="ignore"):
                mag = 8.90 - 2.5 * np.log10(P[:, 0] * m.jy)
            full = np.full(len(D), np.nan); full[idx] = mag; use = np.zeros(len(D), bool); use[idx] = H[idx] & np.isfinite(mag) & (P[:, 0] > 5 * P[:, 2])
            p, keep, okc = mos.predict(D, use, full, band); d = full - p; c = keep
            print(f"{band} {tile}: scale {m.scale:.4f}, in mosaic {len(idx)}, with data {int(np.isfinite(P[:, 1]).sum())}, alignment stars {int(ok.sum())} of {len(ok)}, median residual {np.median(rr) * 1000:.1f} mas, H stars in the centre {int(c.sum())},"
                  f" scatter (1.48 MAD) {1.4826 * np.median(np.abs(d[c])):.3f}, core pixels missing in {int((P[:, 4] > 0).sum())}")
            ref = D["f814w_vega"] if band == "f090w" else D["f160w_vega"]
            print("   central median by Hubble magnitude:", [(f"{a:.1f}", int((c & (ref >= a) & (ref < a + 0.5)).sum()), round(float(np.median(d[c & (ref >= a) & (ref < a + 0.5)])), 3)) for a in np.arange(13.0, 20.5, 0.5) if (c & (ref >= a) & (ref < a + 0.5)).sum() > 4])
            np.savez(out / f"m_{band}_{tile}.npz", idx=idx, P=P, x=x, y=y, mag=mag, pred=p[idx], okc=okc[idx], jy=m.jy, scale=m.scale); json.dump({k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in m.grid.items()}, open(out / f"grid_{band}_{tile}.json", "w"))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], (sys.argv[4] if len(sys.argv) > 4 else ",".join(mos.SW)).split(","))

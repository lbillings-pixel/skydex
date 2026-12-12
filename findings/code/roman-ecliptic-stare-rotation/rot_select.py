"""Rotation pipeline: the section 2 selection rule of docs/04_prereg_rotation.md, applied to the pass-B photometry
before any time-series analysis.

An object enters the period analysis if at least one segment (block, detector) has >= 20 usable epochs (section 3.4)
spanning >= 1.7 h, with median per-epoch S/N >= 10 in the primary r = 2 px aperture in that segment.
Per-epoch S/N = F2 / e2: the r = 2 px flux over its error from the empty-sky capsules plus Poisson (rot_phot.py),
before the null-based error scale (which needs the null light curves) and without the systematic floor.
Uses only the object rows (kind == "object"); reads no null or injection rows, fits nothing, uses no variability.

Usage: python -I rot_select.py <phot dir> <out csv>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

N_MIN, SPAN_MIN_H, SNR_MIN = 20, 1.7, 10.0


def main():
    pdir, out = Path(sys.argv[1]), Path(sys.argv[2])
    rows = []
    for f in sorted(pdir.glob("phot_*.parquet")):
        A = pd.read_parquet(f, columns=["oid", "kind", "seg", "t_h", "usable", "F2", "e2"])
        P = A[(A.kind == "object") & A.usable.fillna(False).astype(bool)]
        oid = f.stem.split("_")[1]
        best = None
        segs = []
        for s, g in P.groupby("seg"):
            snr = (g.F2 / g.e2).to_numpy(float)
            r = {"seg": s, "n": int(len(g)), "span_h": float(g.t_h.max() - g.t_h.min()) if len(g) else 0.0,
                 "snr_med": float(np.nanmedian(snr)) if len(g) else np.nan}
            r["passes"] = bool(r["n"] >= N_MIN and r["span_h"] >= SPAN_MIN_H and r["snr_med"] >= SNR_MIN)
            segs.append(r)
            if best is None or (r["passes"], r["snr_med"]) > (best["passes"], best["snr_med"]):
                best = r
        rows.append({"oid": oid, "selected": any(r["passes"] for r in segs), "n_seg_pass": sum(r["passes"] for r in segs),
                     "n_seg_usable": len(segs), "n_usable": int(len(P)),
                     "best_seg": best["seg"] if best else "", "best_n": best["n"] if best else 0,
                     "best_span_h": round(best["span_h"], 3) if best else 0.0,
                     "best_snr_med": round(best["snr_med"], 2) if best else np.nan})
    S = pd.DataFrame(rows)
    out.parent.mkdir(parents=True, exist_ok=True)
    S.to_csv(out, index=False)
    print(f"objects {len(S)}, selected {int(S.selected.sum())}; with >= 1 usable segment {int((S.n_seg_usable > 0).sum())}")


if __name__ == "__main__":
    main()

"""B4 (amendment A9, post hoc, after red-team round 1): F184 morphology. For each Stage A source and each visit, the F184
row nearest to the source (its separation is reported; Stage A matched within 0.15 arcsec) gives is_extended and fwhm; the F184 fwhm is compared with the median of
point-like F184 sources within 0.5 mag in the same cell and visit. Reject if F184 is_extended in either visit (B1 rejects
"extended" sources; the image check judged F129 only). Run on 1062 too: the rule must keep the known T7 dwarf.

Usage: python -I b4_f184_morph.py <cats dir>/<pid> <sel dir> <out csv>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree


def main():
    cdir, sel, out = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    s = pd.read_csv(sel / "stageA.csv")
    P = pd.read_csv(sel / "passes.csv", dtype=str).set_index("cell")
    rows = []
    for i, r in s.iterrows():
        rec = {"idx": i, "cell": r.cell, "m129_A": round(r.m129_A, 2), "c_A": round(r.c_A, 2), "c_B": round(r.c_B, 2)}
        for p, col in (("A", "ref_f184"), ("B", "sec_f184")):
            t = pq.read_table(cdir / r.cell / f"{P.loc[r.cell, col]}_f184.parquet").to_pandas()
            t = t[np.isfinite(t.ra_psf)].reset_index(drop=True)
            k = np.cos(np.radians(r.dec_A)) * 3600
            d, j = cKDTree(np.c_[t.ra_psf * k, t.dec_psf * 3600]).query([r[f"ra_{p}"] * k, r[f"dec_{p}"] * 3600])
            x = t.iloc[int(j)]
            m = 31.4 - 2.5 * np.log10(np.clip(t.psf_flux.values, 1e-9, None))
            mx = 31.4 - 2.5 * np.log10(max(x.psf_flux, 1e-9))
            ref = t[(~t.is_extended.astype(bool)) & (np.abs(m - mx) < 0.5)]
            rec[f"sep184_{p}"] = round(float(d), 3)
            rec[f"ext184_{p}"] = bool(x.is_extended)
            rec[f"fwhm184_{p}"] = round(float(x.fwhm), 3)
            rec[f"fwhm184_ratio_{p}"] = round(float(x.fwhm / np.nanmedian(ref.fwhm)), 2) if len(ref) else np.nan
        rec["reject_B4"] = rec["ext184_A"] or rec["ext184_B"]
        rows.append(rec)
    res = pd.DataFrame(rows)
    res.to_csv(out, index=False)
    pd.set_option("display.width", 250)
    print(res.to_string())
    print("rejected:", int(res.reject_B4.sum()), "of", len(res))


if __name__ == "__main__":
    main()

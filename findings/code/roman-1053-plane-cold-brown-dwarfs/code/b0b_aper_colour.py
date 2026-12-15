"""Added kill test B0b (logged in prereg, after Stage A): is a source's blue F129-F184 colour a PSF-fit failure?
For each Stage A source and each pass, the F129 and F184 rows matched (as in Stage A) give aper01 fluxes. Each band's
aper01 flux is put on the PSF scale with the cell's median psf/aper01 ratio over isolated, point-like stars with
S/N >= 20 (the aperture correction), giving an aperture colour c_ap. The PSF-to-aperture flux ratio of the source itself
is compared with the cell's stars (in magnitudes, dpsf = m_psf - m_ap_corrected; |dpsf| > 0.3 is a failed fit).
Reject if c_ap >= -0.10 in either pass (normal-star colour from the aperture flux). Can only remove candidates.

Usage: python -I b0b_aper_colour.py <cats dir>/<pid> <sel dir> <out csv>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

ZP = 31.4


def mag(f):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(f > 0, ZP - 2.5 * np.log10(f), np.nan)


def read(cdir, cell, visit, filt):
    t = pq.read_table(cdir / cell / f"{visit}_{filt}.parquet").to_pandas()
    t["ra_u"] = t.ra_psf.where(np.isfinite(t.ra_psf), t.ra)
    t["dec_u"] = t.dec_psf.where(np.isfinite(t.dec_psf), t.dec)
    return t[np.isfinite(t.ra_u)].reset_index(drop=True)


def apcorr(t, ra0, dec0):
    p = np.c_[(t.ra_u - ra0) * np.cos(np.radians(dec0)) * 3600, (t.dec_u - dec0) * 3600]
    iso = np.array([len(x) for x in cKDTree(p).query_ball_point(p, 0.5)]) == 1
    good = iso & (t.psf_flux / t.psf_flux_err >= 20).values & (t.aper01_flux > 0).values & (t.psf_flux > 0).values
    if "is_extended" in t:
        good &= ~t.is_extended.astype(bool).values
    return float(np.median(t.psf_flux.values[good] / t.aper01_flux.values[good])), p


def main():
    cdir, sel, out = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    s = pd.read_csv(sel / "stageA.csv")
    passes = pd.read_csv(sel / "passes.csv", dtype=str).set_index("cell")  # visit ids keep leading zeros
    cal = pd.read_csv(sel / "calib_cells.csv").set_index("cell")
    rows = []
    for i, r in s.iterrows():
        pr = passes.loc[r.cell]
        rec = {"idx": i, "tier": r.tier, "cell": r.cell, "m129_A": round(r.m129_A, 2), "c_A": round(r.c_A, 2), "c_B": round(r.c_B, 2)}
        for p, v129, v184, dm129, dm184 in (("A", pr.ref_f129, pr.ref_f184, 0.0, 0.0),
                                           ("B", pr.sec_f129, pr.sec_f184, cal.loc[r.cell, "dm129"], cal.loc[r.cell, "dm184"])):
            a, b = read(cdir, r.cell, v129, "f129"), read(cdir, r.cell, v184, "f184")
            ra0, dec0 = float(a.ra_u.median()), float(a.dec_u.median())
            ka, pa_ = apcorr(a, ra0, dec0)
            kb, pb = apcorr(b, ra0, dec0)
            q = np.array([[(r[f"ra_{p}"] - ra0) * np.cos(np.radians(dec0)) * 3600, (r[f"dec_{p}"] - dec0) * 3600]])
            ia = int(cKDTree(pa_).query(q)[1][0]); ib = int(cKDTree(pb).query(q)[1][0])
            m129_ap = float(mag(a.aper01_flux.values[ia] * ka)[()]) - dm129
            m184_ap = float(mag(b.aper01_flux.values[ib] * kb)[()]) - dm184
            m129_psf = float(mag(a.psf_flux.values[ia])[()]) - dm129
            m184_psf = float(mag(b.psf_flux.values[ib])[()]) - dm184
            rec[f"c_ap_{p}"] = round(m129_ap - m184_ap, 2)
            rec[f"dpsf129_{p}"] = round(m129_psf - m129_ap, 2)
            rec[f"dpsf184_{p}"] = round(m184_psf - m184_ap, 2)
            rec[f"psf_gof184_{p}"] = round(float(b.psf_gof.values[ib]), 3) if "psf_gof" in b else np.nan
        rec["reject_B0b"] = bool(rec["c_ap_A"] >= -0.10 or rec["c_ap_B"] >= -0.10)
        rows.append(rec)
    res = pd.DataFrame(rows)
    res.to_csv(out, index=False)
    pd.set_option("display.width", 250)
    print(res.to_string())
    print("rejected:", int(res.reject_B0b.sum()), "of", len(res))


if __name__ == "__main__":
    main()

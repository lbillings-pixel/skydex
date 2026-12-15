"""Added kill test (logged in prereg as B0, after Stage A): for each Stage A source, the nearest 2MASS PSC source within
1.5 arcsec (local tiles from tmass_tiles.py) and its J-H, H-K (Vega). Methane T dwarfs have J-H <~ 0.3; reddened stars
and M/L dwarfs are redder. Also the cell's calibration (calib_cells.csv) and the source's distance from neighbouring
Stage A sources. Can only remove candidates.

Kill rule (amendment A6, written after Stage A was seen): reject if a 2MASS counterpart within 1.5 arcsec has J-H above
the largest J-H of any T dwarf in UltracoolSheet with J, H errors < 0.1 mag, or if its F184 PSF magnitude disagrees with
2MASS H by more than 0.75 mag after the calibration median (m184 - H - abs184 median of all cells; the F184 flux is then
wrong and the colour meaningless).

Usage: python -I b0_tmass_colour.py <sel dir> <tmass tiles dir> <ultracoolsheet csv> <out csv>
"""
import glob
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def load(tdir):
    fr = []
    for f in sorted(glob.glob(str(Path(tdir) / "tmass_*.tsv"))):
        txt = Path(f).read_text(encoding="utf-8", errors="replace")
        rows = [l for l in txt.splitlines() if l and not l.startswith("#")]
        if "#INFO\trequest=" in txt and len(rows) > 3:
            fr.append(pd.read_csv(io.StringIO("\n".join([rows[0]] + rows[3:])), sep="\t", dtype=str))
    t = pd.concat(fr, ignore_index=True)
    for c in ["RAJ2000", "DEJ2000", "Jmag", "e_Jmag", "Hmag", "e_Hmag", "Kmag", "e_Kmag"]:
        t[c] = pd.to_numeric(t[c], errors="coerce")
    return t.drop_duplicates(["RAJ2000", "DEJ2000"]).reset_index(drop=True)


def main():
    sel, tdir, ucs, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
    u = pd.read_csv(ucs, low_memory=False)
    spt = u.spt_ir.fillna(u.spt_opt).astype(str)
    for c in ["J_2MASS", "H_2MASS", "Jerr_2MASS", "Herr_2MASS"]:
        u[c] = pd.to_numeric(u[c], errors="coerce")
    t_ = u[spt.str.match(r"^T\d") & (u.Jerr_2MASS < 0.1) & (u.Herr_2MASS < 0.1)]
    jh_max = float((t_.J_2MASS - t_.H_2MASS).max())
    print(f"UltracoolSheet T dwarfs with J,H err < 0.1: {len(t_)}; max J-H {jh_max:.2f}")
    s = pd.read_csv(sel / "stageA.csv")
    cal = pd.read_csv(sel / "calib_cells.csv").set_index("cell")
    t = load(tdir)
    rows = []
    for i, r in s.iterrows():
        sep = np.hypot((t.RAJ2000 - r.ra_A) * np.cos(np.radians(r.dec_A)), t.DEJ2000 - r.dec_A) * 3600
        j = int(np.nanargmin(sep.values))
        u = t.iloc[j]
        c = cal.loc[r.cell]
        rows.append({"idx": i, "tier": r.tier, "cell": r.cell, "m129_A": round(r.m129_A, 2), "c_A": round(r.c_A, 2),
                     "c_B": round(r.c_B, 2), "tmass_sep": round(float(sep.iloc[j]), 2),
                     "J": u.Jmag if sep.iloc[j] <= 1.5 else np.nan, "H": u.Hmag if sep.iloc[j] <= 1.5 else np.nan,
                     "K": u.Kmag if sep.iloc[j] <= 1.5 else np.nan, "Qflg": u.Qflg if sep.iloc[j] <= 1.5 else "",
                     "J_H": round(u.Jmag - u.Hmag, 2) if sep.iloc[j] <= 1.5 else np.nan,
                     "H_K": round(u.Hmag - u.Kmag, 2) if sep.iloc[j] <= 1.5 else np.nan,
                     "m129_minus_J": round(r.m129_A - u.Jmag, 2) if sep.iloc[j] <= 1.5 else np.nan,
                     "m184_minus_H": round(r.m184_A - u.Hmag, 2) if sep.iloc[j] <= 1.5 else np.nan,
                     "cell_abs129": round(c.abs129, 3), "cell_abs184": round(c.abs184, 3),
                     "cell_dm129": round(c.dm129, 3), "cell_dm184": round(c.dm184, 3), "cell_status": c.status})
    res = pd.DataFrame(rows)
    a184 = float(np.nanmedian(cal.abs184))
    res["d184_vs_H"] = (res.m184_minus_H - a184).round(2)
    res["reject_B0"] = (res.J_H > jh_max) | (res.d184_vs_H.abs() > 0.75)
    res["tdwarf_JH_max"] = round(jh_max, 2)
    res.to_csv(out, index=False)
    pd.set_option("display.width", 250)
    print(res.to_string())
    print("rejected:", int(res.reject_B0.sum()), "of", len(res))


if __name__ == "__main__":
    main()

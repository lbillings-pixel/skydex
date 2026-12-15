"""Stage B3 motion (pre-registered, CatWISE only per amendment A7): for Stage A sources with F129 < 20.5, every CatWISE2020
row within 15 arcsec (saved by b2_known.py) is moved from the CatWISE epoch (MJD 57170, 2015.4) to the Roman reference
F129 epoch with its proper motion. A row whose propagated position falls within 1.5 arcsec of the Roman source and whose
motion is >= 3 sigma is a moving counterpart ("moved"). Otherwise: "no CatWISE counterpart" (CatWISE W2 limit ~16 in the
plane, so a T dwarf fainter than about F129 = 19 is not expected in it). UKIDSS GPS: not checked (A7).

Usage: python -I b3_motion.py <sel dir> <b2 raw dir> <out csv>
"""
import csv
import sys
from pathlib import Path

import numpy as np
import pandas as pd

EP_CW = 2015.4


def main():
    sel, raw, out = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    s = pd.read_csv(sel / "stageA.csv")
    P = pd.read_csv(sel / "passes.csv", dtype=str).set_index("cell")
    rows = []
    for i, r in s.iterrows():
        rec = {"idx": i, "tier": r.tier, "m129_A": round(r.m129_A, 2)}
        if r.m129_A >= 20.5:
            rec["b3"] = "no motion test (F129 >= 20.5)"; rows.append(rec); continue
        t = pd.Timestamp(P.loc[r.cell, "t_ref_f129"])
        ep = t.year + (t.dayofyear - 0.5) / 365.25
        rec["roman_epoch"] = round(ep, 3)
        f = raw / f"c{i:03d}_catwise.csv"
        cw = list(csv.DictReader(open(f, encoding="utf-8"))) if f.exists() else None
        if cw is None:
            rec["b3"] = "not checked"; rows.append(rec); continue
        best = None
        for x in cw:
            try:
                pmra, pmde = float(x["pmra"]), float(x["pmdec"])
                spa, spd = float(x["sigpmra"]), float(x["sigpmdec"])
            except ValueError:
                continue
            dt = ep - EP_CW
            ra_p = float(x["ra"]) + pmra * dt / 3600 / np.cos(np.radians(r.dec_A))
            de_p = float(x["dec"]) + pmde * dt / 3600
            sep = float(np.hypot((ra_p - r.ra_A) * np.cos(np.radians(r.dec_A)), de_p - r.dec_A) * 3600)
            pm, spm = np.hypot(pmra, pmde), np.hypot(spa, spd)
            if best is None or sep < best[0]:
                best = (sep, x["source_name"], pm, pm / spm if spm > 0 else np.nan, x["w1mpro_pm"], x["w2mpro_pm"])
        if best:
            rec.update({"cw_prop_sep": round(best[0], 2), "cw_name": best[1], "cw_pm": round(best[2], 3),
                        "cw_pm_snr": round(best[3], 1), "cw_W1": best[4], "cw_W2": best[5]})
        moved = best is not None and best[0] <= 1.5 and best[3] >= 3
        rec["b3"] = "moved (CatWISE counterpart after proper motion)" if moved else "no CatWISE counterpart"
        rows.append(rec)
    res = pd.DataFrame(rows)
    res.to_csv(out, index=False)
    pd.set_option("display.width", 250)
    print(res.to_string())


if __name__ == "__main__":
    main()

"""Position uncertainty (Horizons quantity 36/37: RA/Dec and plane-of-sky 3-sigma) at mid-stare, seen from Roman,
for every known TNO / Centaur within 2.5 deg of the field (from known_slow_within3deg.csv) and for the on-chip TNO.
An object whose 3-sigma ellipse reaches the footprint could be on a detector even if its nominal position is not.

Usage: python -I known_tno_uncertainty.py <outputs/phaseB>
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

from romankit import horizons

FIELD = SkyCoord(303.122787 * u.deg, -19.925675 * u.deg)
out = Path(sys.argv[1])
ex = pd.read_csv(out / "exposures_K.csv")
jd = float(ex["mid_jd"].iloc[59])
slow = pd.read_csv(out / "known_slow_within3deg.csv")
sel = slow[slow["class"].isin(["TNO", "CEN"]) & (slow.sep_deg < 2.5)]
names = list(sel["name"])
onc = pd.read_csv(out / "known_on_chip.csv")
names += [n for n in onc[onc["class"].isin(["TNO", "CEN"])]["name"] if n not in names]
rows = []
for n in names:
    des = n.split("(")[-1].rstrip(")") if "(" in n else n
    try:
        r = horizons.observer(f"DES={des};", [jd], quantities="1,36,37")[0]
    except Exception as e:  # noqa: BLE001
        rows.append({"name": n, "error": str(e)[:100]})
        continue
    ra, dec = float(r[3]), float(r[4])
    def num(v):
        try:
            return float(v)
        except ValueError:
            return np.nan
    s_ra, s_dec, smaj, smin, theta = (num(v) for v in r[5:10])   # 3-sigma, arcsec (n.a. -> NaN)
    c = SkyCoord(ra * u.deg, dec * u.deg)
    rows.append({"name": n, "ra": ra, "dec": dec, "sep_from_field_deg": float(c.separation(FIELD).deg),
                 "ra_3sig_arcsec": s_ra, "dec_3sig_arcsec": s_dec, "pos_3sig_major_arcsec": smaj, "pos_3sig_minor_arcsec": smin,
                 "pos_3sig_pa": theta})
U = pd.DataFrame(rows).merge(sel[["name", "class", "V", "rate", "a", "e", "i", "H", "arc_days"]] if len(sel) else sel, on="name", how="left")
U["could_reach_field_3sig"] = np.where(U.pos_3sig_major_arcsec.isna(), "unknown (no covariance from Horizons)",
                                       np.where(U.pos_3sig_major_arcsec / 3600 > U.sep_from_field_deg - 0.43, "yes", "no"))
U.sort_values("sep_from_field_deg").to_csv(out / "known_tno_uncertainty.csv", index=False, float_format="%.4g")
print(U.sort_values("sep_from_field_deg").to_string())

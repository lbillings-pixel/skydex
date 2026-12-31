"""UKIDSS box replies -> one table in the common column names. usage: toframe.py <box dir> <out parquet> [K dates csv of getkdates.py]"""
import sys, glob
import numpy as np, pandas as pd
n = {"sourceID": "sid", "ra": "ra", "dec": "dec", "epoch": "ep", "priOrSec": "prim", "frameSetID": "fs", "jAperMag3": "j", "jAperMag3Err": "ej", "jppErrBits": "bj", "hAperMag3": "h", "hAperMag3Err": "eh", "hppErrBits": "bh",
     "k_1AperMag3": "k1", "k_1AperMag3Err": "e1", "k_1ppErrBits": "b1", "k_1Class": "c1", "k_1Ell": "l1", "k_1Xi": "x1", "k_1Eta": "y1", "k_1AperMag1": "k1a1", "k_1AperMag4": "k1a4",
     "k_2AperMag3": "k2", "k_2AperMag3Err": "e2", "k_2ppErrBits": "b2", "k_2Class": "c2", "k_2Ell": "l2", "k_2Xi": "x2", "k_2Eta": "y2", "k_2AperMag1": "k2a1", "k_2AperMag4": "k2a4", "muRa": "pmra", "muDec": "pmde", "sigMuRa": "epmra", "sigMuDec": "epmde"}
F = [pd.read_csv(f, skipinitialspace=True) for f in sorted(glob.glob(sys.argv[1] + "/b_*.csv"))]; F = [f for f in F if len(f)]
u = pd.concat(F, ignore_index=True).rename(columns=n)[list(n.values())]
for c in u.columns:
    if c not in ("sid", "prim", "fs", "bj", "bh", "b1", "b2"):
        u[c] = pd.to_numeric(u[c], errors="coerce").where(lambda s: s > -9e7).astype("float64" if c in ("ra", "dec") else "float32")
if u.ra.max() < 7:  # WSA gives radians in some replies
    u["ra"], u["dec"] = np.degrees(u.ra), np.degrees(u.dec)
d = u.duplicated("sid").sum(); u = u.drop_duplicates("sid").reset_index(drop=True)
if len(sys.argv) > 3:  # real date of each K epoch (amendment A4)
    D = pd.read_csv(sys.argv[3]).set_index("fs"); u["y1"], u["y2"] = u.fs.map(D.y1), u.fs.map(D.y2); print("K value without a date:", int((u.k1.notna() & u.y1.isna()).sum() + (u.k2.notna() & u.y2.isna()).sum()))
u.to_parquet(sys.argv[2])
print("sources", len(u), "repeated", d, "K1", u.k1.notna().sum(), "K2", u.k2.notna().sum(), "both", (u.k1.notna() & u.k2.notna()).sum(), "primary", ((u.prim == 0) | (u.prim == u.fs)).sum(), "RA", u.ra.min(), u.ra.max(), "Dec", u.dec.min(), u.dec.max())

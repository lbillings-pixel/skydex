"""Match Roman tracks to ITF tracklets seen from Earth, allowing for the unknown distance.
For each track: linear motion fitted to its Roman detections (Roman frame) gives the direction u(t) from Roman.
An object at range D from Roman sits at r_roman(t) + D*u(t) (geocentric); seen from the ITF observatory (geocentre plus
site vector, ignored: <5" at >1 au) its direction is that vector normalised. D is scanned 0.2-8 au; light time ignored
(it is the same for both observers to first order). Usage: python -I itf_match.py"""
import sys; sys.path.insert(0, "tools")
import numpy as np, pandas as pd
from hz import vectors
DU = pd.concat([pd.read_csv("k/out2/detections_unmatched.csv"), pd.read_csv("k/out2/detections_known.csv")])
C = pd.read_csv("k/out2/catalog.csv").set_index("oid"); I = pd.read_csv("k/itf_field.csv")
I["mjd"] = 61314.0 + I.day - 1 if True else 0          # all rows are 2026-10-01 here; MJD 61314.0 = 2026-10-01 0h
assert (I.mo == 10).all() and (I.day < 2).all()
def unit(ra, de): ra, de = np.radians(ra), np.radians(de); return np.stack([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)], -1)
def radec(v): v = v / np.linalg.norm(v, axis=-1, keepdims=True); return np.degrees(np.arctan2(v[..., 1], v[..., 0])) % 360, np.degrees(np.arcsin(v[..., 2]))
jds = sorted(set(np.round(I.mjd + 2400000.5, 6)))
RG = {round(j, 6): np.array(vectors("@399", [j], units="AU-D", ttype="UT")[0][:3]) for j in jds}   # Roman, geocentric (Horizons -211)
Ds = np.geomspace(0.2, 8, 400); out = []
for oid, d in DU.groupby("oid"):
    t = d.mjd_utc_mid.values; t0 = t.mean()
    cr, cd = np.polyfit(t - t0, d.ra_deg.values, 1), np.polyfit(t - t0, d.dec_deg.values, 1)
    for trk, g in I.groupby("trk"):
        tt = g.mjd.values; ru = unit(np.polyval(cr, tt - t0), np.polyval(cd, tt - t0))           # Roman-frame directions
        geo = np.stack([RG[round(j + 2400000.5, 6)] for j in tt])[None] + Ds[:, None, None] * ru[None]
        ra, de = radec(geo); sep = np.hypot((ra - g.ra.values) * np.cos(np.radians(de)), de - g.dec.values) * 3600
        k = np.argmin(sep.mean(1)); dt = (tt[-1] - tt[0]) * 24
        rate_itf = np.hypot((g.ra.values[-1] - g.ra.values[0]) * np.cos(np.radians(g.dec.values[0])), g.dec.values[-1] - g.dec.values[0]) * 3600 / dt
        out.append(dict(oid=oid, trk=trk, status=C.loc[oid, "status"], best_D_au=Ds[k], sep_mean=sep[k].mean(), sep_max=sep[k].max(),
                        rate_roman=C.loc[oid, "rate_arcsec_h"], rate_itf=rate_itf, V_roman=C.loc[oid, "V_est"], mag_itf=g.mag.astype(float).mean(),
                        hours_from_roman=(tt.mean() - t.max()) * 24))
O = pd.DataFrame(out).sort_values("sep_mean"); O.to_csv("k/itf_match.csv", index=False)
pd.set_option("display.width", 200); print(O.head(8).round(3).to_string(index=False))
print("\nper ITF tracklet, best and second-best track:"); print(O.groupby("trk").head(2).round(2).to_string(index=False))

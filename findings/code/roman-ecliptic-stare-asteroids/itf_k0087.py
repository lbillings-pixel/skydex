"""K0087 vs Pan-STARRS ITF tracklet P22qzt7, with the observatory's own position (F52, Haleakala) included, and a
chance-match rate from the same search on shifted copies of the ITF tracklets. Usage: python -I itf_k0087.py"""
import sys; sys.path.insert(0, "tools")
import numpy as np, pandas as pd
from astropy.utils import iers; iers.conf.auto_download = False
from astropy.coordinates import EarthLocation; from astropy.time import Time; import astropy.units as u
from hz import vectors
DU = pd.concat([pd.read_csv("k/out2/detections_unmatched.csv"), pd.read_csv("k/out2/detections_known.csv")]); C = pd.read_csv("k/out2/catalog.csv").set_index("oid")
I = pd.read_csv("k/itf_field.csv"); I["mjd"] = 61313.0 + I.day
F52 = EarthLocation.from_geodetic(lon=-156.25694 * u.deg, lat=20.70721 * u.deg, height=3060 * u.m)   # Pan-STARRS 2, approx
def unit(ra, de): ra, de = np.radians(ra), np.radians(de); return np.stack([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)], -1)
def radec(v): v = v / np.linalg.norm(v, axis=-1, keepdims=True); return np.degrees(np.arctan2(v[..., 1], v[..., 0])) % 360, np.degrees(np.arcsin(v[..., 2]))
tt_all = np.sort(I.mjd.unique()); RG = {m: np.array(vectors("@399", [m + 2400000.5], units="AU-D", ttype="UT")[0][:3]) for m in tt_all}
SITE = {m: F52.get_gcrs(Time(m, format="mjd", scale="utc")).cartesian.xyz.to(u.au).value for m in tt_all}
Ds = np.geomspace(0.2, 8, 2000); fits = {}
for oid, d in DU.groupby("oid"):
    t = d.mjd_utc_mid.values; t0 = t.mean(); fits[oid] = (t0, np.polyfit(t - t0, d.ra_deg.values, 1), np.polyfit(t - t0, d.dec_deg.values, 1))
def match(oid, g, dra=0.0, dde=0.0, site=True):
    t0, cr, cd = fits[oid]; tt = g.mjd.values
    ru = unit(np.polyval(cr, tt - t0), np.polyval(cd, tt - t0)); obs = np.stack([RG[m] - (SITE[m] if site else 0) for m in tt])
    ra, de = radec(obs[None] + Ds[:, None, None] * ru[None]); sep = np.hypot((ra - g.ra.values - dra) * np.cos(np.radians(de)), de - g.dec.values - dde) * 3600
    k = np.argmin(np.sqrt((sep ** 2).mean(1))); return Ds[k], sep[k]
g = I[I.trk == "P22qzt7"]
for site in (False, True):
    D, s = match("K0087", g, site=site); print(f"K0087 vs P22qzt7, {'topocentric (F52 site)' if site else 'geocentric'}: best D {D:.3f} au, separations {np.round(s, 2)}\"")
D, s = match("K0081", g); print(f"K0081 (known) vs P22qzt7 topocentric: D {D:.3f}, separations {np.round(s, 2)}\"")
# rate and direction from each side
dt = (g.mjd.values[-1] - g.mjd.values[0]) * 24; dra = (g.ra.values[-1] - g.ra.values[0]) * np.cos(np.radians(g.dec.values[0])) * 3600; dde = (g.dec.values[-1] - g.dec.values[0]) * 3600
print(f"P22qzt7: rate {np.hypot(dra, dde) / dt:.2f}\"/h PA {np.degrees(np.arctan2(dra, dde)) % 360:.1f}  |  K0087 Roman: rate {C.loc['K0087', 'rate_arcsec_h']}\"/h PA {C.loc['K0087', 'pa_deg']}")
# chance rate: shift all 4 ITF tracklets by random offsets (0.2-2 deg) and count any track matching within 5" rms
rng = np.random.default_rng(1); hits = 0; N = 300
for i in range(N):
    a = rng.uniform(0, 2 * np.pi); r = rng.uniform(0.2, 2.0)
    for trk, gg in I.groupby("trk"):
        if any(np.sqrt((match(o, gg, r * np.cos(a), r * np.sin(a))[1] ** 2).mean()) < 5 for o in fits): hits += 1; break
print(f"chance: {hits} of {N} shifted copies of the 4 tracklets give any track within 5\" rms (position only, rate not required)")

# ---- chance rate with the criterion actually met: rms < 1" AND rate within 0.5"/h AND PA within 2 deg
def rate_pa(gg):
    dt = (gg.mjd.values[-1] - gg.mjd.values[0]) * 24; a = (gg.ra.values[-1] - gg.ra.values[0]) * np.cos(np.radians(gg.dec.values[0])) * 3600; b = (gg.dec.values[-1] - gg.dec.values[0]) * 3600
    return np.hypot(a, b) / dt, np.degrees(np.arctan2(a, b)) % 360
pairs = []
for trk, gg in I.groupby("trk"):
    rt, pa = rate_pa(gg)
    for o in fits:
        if abs(C.loc[o, "rate_arcsec_h"] - rt) < 0.5 and abs((C.loc[o, "pa_deg"] - pa + 180) % 360 - 180) < 2: pairs.append((trk, o))
print("track-tracklet pairs agreeing in rate (0.5\"/h) and direction (2 deg), whatever the position:", pairs)
N2 = 3000; hit2 = 0
for i in range(N2):
    a = rng.uniform(0, 2 * np.pi); r = rng.uniform(0.2, 2.0)
    if any(np.sqrt((match(o, I[I.trk == trk], r * np.cos(a), r * np.sin(a))[1] ** 2).mean()) < 1.0 for trk, o in pairs): hit2 += 1
print(f"chance with the full criterion: {hit2} of {N2} random shifts give a match (rms < 1\" plus rate and direction)")
Cu = C[(C.status == "unmatched")].sort_values("V_est")
print("unmatched objects brighter than V 23.0 (Pan-STARRS w limit ~22.5):", Cu[Cu.V_est < 23.0][["V_est", "rate_arcsec_h"]].round(2).to_dict("index"))

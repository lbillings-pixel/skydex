"""Footprints and depths behind gate 1. No colour selection. usage: depth.py <roman inventory.json> <roman catalogue dir> <eso sample.csv>
<vsa_j.csv> <deepdrill sample.csv> <out.json>"""
import csv, glob, json, random, sys
import numpy as np
from scipy.spatial import cKDTree
import pyarrow.parquet as pq
inv, cdir, eso, vsa, dd, out = sys.argv[1:]
res = {}
def rd(f): return [{k.strip('"'): v for k, v in r.items()} for r in csv.DictReader(open(f, encoding="utf8"))]
def fl(x):
    try: return float(x)
    except (TypeError, ValueError): return np.nan
# Roman footprint: detector centres per filter, cells of 0.02 deg, detector 0.125 x 0.125 deg taken as a circle of 0.07 deg
R = [r for r in json.load(open(inv)) if r["program"] == 1400 and r["detector"] and r["ra"] is not None and r["productLevel"].startswith("1, 2")]
c0 = np.cos(np.radians(-4.8)); ra, de = np.arange(33, 38.5, .02), np.arange(-7.2, -2.5, .02)
G = np.array([(a * c0, d) for a in ra for d in de]); A = .02 * .02 * c0
cov = {}
for f in ("F087", "F106", "F129", "F146", "F213"):
    P = np.array([(r["ra"] * c0, r["dec"]) for r in R if r["optical_element"] == f])
    cov[f] = cKDTree(P).query(G)[0] < .07; res["roman_deg2_" + f] = round(float(cov[f].sum() * A), 2)
allf = np.all([cov[f] for f in ("F106", "F129", "F213")], axis=0)
# VIDEO: three tiles, limits from the archives' own source lists (vsa_foot.csv, ESO 'all')
tiles = [(33.8136, 35.0585, -5.6419, -4.1002), (34.9137, 36.1332, -5.5626, -4.0730), (35.9601, 37.1879, -5.4823, -3.9854)]
V = np.zeros(len(G), bool)
for a, b, c, d in tiles: V |= (G[:, 0] > a * c0) & (G[:, 0] < b * c0) & (G[:, 1] > c) & (G[:, 1] < d)
res["video_deg2"] = round(float(V.sum() * A), 2); res["video_and_roman_deg2"] = round(float((V & allf).sum() * A), 2)
D = rd(dd); X = np.array([(fl(r["ra"]) * c0, fl(r["dec"])) for r in D]); S = cKDTree(X).query(G)[0] < .06
res["deepdrill_deg2"] = round(float(S.sum() * A), 2); res["deepdrill_and_roman_deg2"] = round(float((S & allf).sum() * A), 2)
s = np.array([fl(r["snr"]) for r in D]); f = np.array([fl(r["fluxaper2_4p5"]) for r in D])
res["deepdrill_flux_uJy_at_snr5"] = round(float(np.nanmedian(f[(s > 4.8) & (s < 5.2)])), 2)
# VIDEO J: ESO magnitudes against VSA (Vega), and how many VSA sources are found again
E = rd(eso); e = np.array([[fl(r[k]) for k in ("RA2000", "DEC2000", "J_MAG_APER_2", "J_MAGERR_APER_2")] for r in E]); e = e[(e[:, 2] > 10) & (e[:, 2] < 40)]
v = np.array([[fl(r[k]) for k in ("ra", "dec", "jAperMag3", "jAperMag3Err")] for r in rd(vsa)])
d, i = cKDTree(np.c_[e[:, 0] * c0, e[:, 1]]).query(np.c_[v[:, 0] * c0, v[:, 1]]); m = d * 3600 < .5
b = m & (v[:, 2] > 18.5) & (v[:, 2] < 20.5); off = float(np.nanmedian(e[i[b], 2] - v[b, 2])); res["eso_minus_vsa_J"] = round(off, 3)
res["J_scatter_eso_vsa"] = {str(x): round(float(1.4826 * np.nanmedian(np.abs(e[i[k], 2] - v[k, 2] - off))), 3) for x in (21, 22, 22.5, 23, 23.5, 24) for k in [m & (abs(v[:, 2] - x) < .15)]}
box = (e[:, 0] > 35.21) & (e[:, 0] < 35.39) & (e[:, 1] > -5.19) & (e[:, 1] < -4.61); h = e[box, 2] - off
res["eso_J_counts_vega_0p25"] = {f"{x:.2f}": int((abs(h - x) < .125).sum()) for x in np.arange(20, 25.01, .25)}
# Roman 5 sigma, from the catalogues' own PSF flux errors
for f in ("f106", "f129", "f146"):
    L = sorted(glob.glob(cdir + f"/*_{f}.parquet")); random.seed(1); L = random.sample(L, min(20, len(L))); q = []
    for p in L:
        t = pq.read_table(p, columns=["psf_flux", "psf_flux_err", "kron_abmag"]).to_pydict(); F, Er, K = (np.array(t[k], float) for k in ("psf_flux", "psf_flux_err", "kron_abmag"))
        k = (F / Er > 4) & (F / Er < 6); zp = np.nanmedian((K + 2.5 * np.log10(F))[(F / Er > 50)]); q.append(zp - 2.5 * np.log10(np.nanmedian(5 * Er[k])))
    res["roman_5sigma_AB_" + f] = [round(float(np.nanmedian(q)), 2), len(L)]
json.dump(res, open(out, "w"), indent=1); print(json.dumps(res, indent=1))

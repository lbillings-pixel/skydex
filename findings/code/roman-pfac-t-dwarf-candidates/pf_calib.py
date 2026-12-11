"""PFAC calibration from aggregate properties only (no candidate is looked at):
  1. Error model per band from repeat visits: leave-one-out normalised residuals r = (f_i - mu_-i) / sqrt(e_i^2 + e_mu-i^2)
     of compact-or-not, unflagged detections, binned by detection S/N; k = 1.4826 MAD(r) in S/N 5-30 (noise inflation) and
     a fractional floor from S/N > 100 such that sigma^2 = (k e)^2 + (floor f)^2. F087 has a single visit: it borrows k
     from F106 (stated in the plan).
  2. Deduplicate sources shared by overlapping skycells (within 0.1"; keep the one with more F158 visits).
  3. Five-band area: 15" sky grid squares holding detections in every band.
  4. Depth per band: magnitude at which the median S/N (with the error model) is 10 and 5.
Writes pf/calib.json and pf/sources.parquet (deduplicated, with inflated errors e2_<band>).

Usage: python -I pf_calib.py pf/merged pf/calib.json pf/sources.parquet
"""
import glob, json, os, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

mdir, outj, outs = sys.argv[1:4]
BANDS = ["f087", "f106", "f129", "f158", "f184"]
ZP = 31.4
cells = sorted(p for p in glob.glob(os.path.join(mdir, "*.parquet")) if not p.endswith("_det.parquet"))

# ---- 1. error model
res = {b: [] for b in BANDS}
for p in cells:
    det = pd.read_parquet(p[:-8] + "_det.parquet")
    det = det[(det.psf_flags == 0) & (det.warning_flags == 0) & (det.ec > 0)]
    det["w"] = 1 / det.ec ** 2
    for b in BANDS:
        s = det[det["filter"] == b]
        gb = s.groupby("sid")
        n = gb.fc.transform("size")
        s = s[n >= 2]
        if s.empty:
            continue
        sw = s.groupby("sid").w.transform("sum")
        sfw = (s.fc * s.w).groupby(s.sid).transform("sum")
        w_o = sw - s.w
        mu_o = (sfw - s.fc * s.w) / w_o
        r = (s.fc - mu_o) / np.sqrt(s.ec ** 2 + 1 / w_o)
        res[b].append(pd.DataFrame(dict(r=r.values, snr=(s.fc / s.ec).values, f=s.fc.values, e=s.ec.values, mu=mu_o.values)))
model = {}
for b in BANDS:
    if not res[b]:
        continue
    R = pd.concat(res[b])
    rows = []
    for lo, hi in [(5, 10), (10, 20), (20, 30), (30, 50), (50, 100), (100, 300), (300, 1e9)]:
        x = R[(R.snr >= lo) & (R.snr < hi)]
        rows.append(dict(snr_lo=lo, snr_hi=hi, n=len(x), k=1.4826 * np.median(np.abs(x.r - np.median(x.r))) if len(x) > 30 else np.nan))
    faint = R[(R.snr >= 5) & (R.snr < 30)]
    k = 1.4826 * np.median(np.abs(faint.r - np.median(faint.r)))
    bright = R[R.snr > 100]
    # fractional floor: robust scatter of (f - mu)/mu minus the inflated noise part, in quadrature
    fr = (bright.f - bright.mu) / bright.mu
    tot = 1.4826 * np.median(np.abs(fr - np.median(fr))) / np.sqrt(2)  # two noisy terms -> per-measurement
    noise = np.median(k * bright.e / bright.mu)
    floor = float(np.sqrt(max(tot ** 2 - noise ** 2, 0)))
    model[b] = dict(k=float(k), floor=floor, n_res=len(R), bins=rows)
for b, src in (("f106", "f129"), ("f087", "f106")):  # single-visit bands borrow (f106 only in the romancal-1.0.x diagnostic)
    if b not in model or not model[b].get("n_res"):
        model[b] = dict(k=model[src]["k"], floor=model[src]["floor"], n_res=0, bins=[], note=f"single visit: borrowed from {src}")

# ---- 2. sources, dedup across skycells
S = pd.concat([pd.read_parquet(p) for p in cells], ignore_index=True)
ra0, de0 = S.ra.median(), S.dec.median()
xy = np.c_[(S.ra - ra0) * np.cos(np.radians(de0)) * 3600, (S.dec - de0) * 3600]
pairs = cKDTree(xy).query_pairs(0.10, output_type="ndarray")
pairs = pairs[S.cell.values[pairs[:, 0]] != S.cell.values[pairs[:, 1]]]
nf = S.n_f158.fillna(0).values
drop = set()
for i, j in pairs:
    if i in drop or j in drop:
        continue
    drop.add(j if nf[i] >= nf[j] else i)
S = S.drop(index=list(drop)).reset_index(drop=True)
for b in BANDS:
    if f"f_{b}" not in S:
        continue
    m = model[b]
    S[f"e2_{b}"] = np.sqrt((m["k"] * S[f"e_{b}"]) ** 2 + (m["floor"] * S[f"f_{b}"].clip(lower=0)) ** 2)
    S[f"m_{b}"] = np.where(S[f"f_{b}"] > 0, ZP - 2.5 * np.log10(S[f"f_{b}"].clip(lower=1e-9)), np.nan)

# ---- 3. five-band area on a 15" grid
xy = np.c_[(S.ra - ra0) * np.cos(np.radians(de0)) * 3600, (S.dec - de0) * 3600]
gx, gy = np.floor(xy[:, 0] / 15).astype(int), np.floor(xy[:, 1] / 15).astype(int)
key = gx * 100000 + gy
have = {b: set(key[S[f"n_{b}"].fillna(0).values > 0]) for b in BANDS}
all5 = set.intersection(*have.values())
area = len(all5) * (15 / 3600) ** 2
S["grid5"] = np.isin(key, list(all5))

# ---- 4. depth (median S/N 10 and 5) inside the five-band area
depth = {}
for b in BANDS:
    x = S[S.grid5 & (S[f"f_{b}"] > 0)]
    snr = x[f"f_{b}"] / x[f"e2_{b}"]
    mm = x[f"m_{b}"]
    out = {}
    for t in (10, 5):
        bins = np.arange(22, 30, 0.25)
        med = [np.median(snr[(mm >= lo) & (mm < lo + 0.25)]) if ((mm >= lo) & (mm < lo + 0.25)).sum() > 20 else np.nan for lo in bins]
        ok = [lo + 0.125 for lo, v in zip(bins, med) if np.isfinite(v) and v >= t]
        out[f"snr{t}"] = float(max(ok)) if ok else np.nan
    depth[b] = out
S.to_parquet(outs, index=False)
J = dict(model=model, n_cells=len(cells), n_sources=len(S), n_dupes_dropped=len(drop), area_deg2_5band=area,
         grid_arcsec=15, depth_mag=depth, centre=[ra0, de0])
json.dump(J, open(outj, "w"), indent=1, default=float)
print(json.dumps({k: v for k, v in J.items() if k != "model"}, indent=1, default=float))
for b in BANDS:
    m = model[b]
    print(b, "k=%.2f floor=%.3f n=%d" % (m["k"], m["floor"], m["n_res"]), [(r["snr_lo"], round(r["k"], 2) if np.isfinite(r["k"]) else None) for r in m["bins"]])

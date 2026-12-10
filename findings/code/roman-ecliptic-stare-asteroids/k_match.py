"""Match tracked objects to JPL SB Ident predictions (Roman-centred), and list predicted-but-unrecovered objects.

Usage: python -I k_match.py   (reads k/sbident_*.json, k/real_objects.parquet, k/real_object_members.parquet, k/orphans.parquet)
"""
import glob
import json
import re

import numpy as np
import pandas as pd

RA0, DEC0 = 303.1875, -19.9726


def gnom(ra, dec):
    a, d, a0, d0 = map(np.radians, (ra, dec, RA0, DEC0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return (np.degrees(np.cos(d) * np.sin(a - a0) / c) * 3600,
            np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c) * 3600)


def sex(s):
    p = [float(v) for v in re.findall(r"[\d.]+", s)]
    return (-1 if s.strip().startswith("-") else 1) * (p[0] + p[1] / 60 + p[2] / 3600)


Ob = pd.read_parquet("k/real_objects.parquet")
Mem = pd.read_parquet("k/real_object_members.parquet")
Or = pd.read_parquet("k/orphans.parquet", columns=["x", "y", "x_centroid", "y_centroid", "det"])
aff = {}
for det, g in Or.groupby("det"):
    g = g.sample(min(len(g), 5000), random_state=0)
    A = np.vstack([g.x, g.y, np.ones(len(g))]).T
    aff[det] = (np.linalg.lstsq(A, g.x_centroid.values, rcond=None)[0], np.linalg.lstsq(A, g.y_centroid.values, rcond=None)[0])


def on_detector(x, y):
    for det, (cx, cy) in aff.items():
        px, py = cx @ [x, y, 1], cy @ [x, y, 1]
        if 12 < px < 4076 and 12 < py < 4076:
            return det
    return 0


def obj_pos(oid, th):
    m = Mem[Mem.oid == oid]
    t = m.t_h.values
    deg = int(Ob.loc[Ob.oid == oid, "deg"].iloc[0])
    cx = np.polyfit(t - t.mean(), m.x.values, deg)
    cy = np.polyfit(t - t.mean(), m.y.values, deg)
    return np.polyval(cx, th - t.mean()), np.polyval(cy, th - t.mean()), np.polyval(np.polyder(cx), th - t.mean()), np.polyval(np.polyder(cy), th - t.mean())


known = []
for path in sorted(glob.glob("k/sbident_*.json")):
    r = json.load(open(path))
    th = r["_t_h"]
    for row in r.get("data_second_pass", []):
        d = dict(zip(r["fields_second"], row))
        ra = sex(d["Astrometric RA (hh:mm:ss)"]) * 15
        dec = sex(d["Astrometric Dec (dd mm'ss\")"])
        x, y = gnom(ra, dec)
        v = d["Visual magnitude (V)"]
        known.append(dict(name=d["Object name"].strip(), t_h=th, ra=ra, dec=dec, x=float(x), y=float(y),
                          V=float(v) if re.match(r"^[\d.]+", str(v)) else np.nan,
                          vra=float(d['RA rate ("/h)']), vdec=float(d['Dec rate ("/h)'])))
K = pd.DataFrame(known)
K.to_csv("k/jpl_roman.csv", index=False)
print("epochs", sorted(K.t_h.unique()), "known objects in padded box per epoch", K.groupby("t_h").size().to_dict())
rows = []
for o in Ob.itertuples():
    best = None
    for th, g in K.groupby("t_h"):
        extrap = max(0.0, o.t_first - th, th - o.t_last)
        px, py, vx, vy = obj_pos(o.oid, th)
        sep = np.hypot(g.x - px, g.y - py)
        # sky-plane rates: tangent-plane x ~ +RA*cos(dec)
        dv = np.hypot(g.vra - vx, g.vdec - vy)
        i = sep.idxmin()
        cand = dict(oid=o.oid, t_h=th, extrap_h=extrap, name=g.name[i], sep=float(sep[i]), dv=float(dv[i]), V=g.V[i], n=o.n, rate=o.rate)
        if best is None or (cand["extrap_h"], cand["sep"]) < (best["extrap_h"], best["sep"]):
            best = cand
    rows.append(best)
R = pd.DataFrame(rows)
R["status"] = np.where((R.sep < 5) & (R.dv < 1.0), "known", np.where((R.sep < 60) & (R.dv < 1.0), "possibly known", "no match"))
R.to_csv("k/known_match.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 400)
print(R.status.value_counts().to_dict())
print("matched (sep < 5\", dv < 1\"/h):"); print(R[R.status == "known"].sort_values("sep").round(2).to_string())
print("near misses:"); print(R[R.status == "possibly known"].sort_values("sep").round(2).to_string())
print("unmatched: nearest-known separation quantiles (arcsec)", R[R.status == "no match"].sep.quantile([0, .1, .5, .9]).round(0).to_dict())
# predicted known objects that fall on a detector at the middle epoch but were not recovered
mid = sorted(K.t_h.unique())[len(K.t_h.unique()) // 2]
g = K[K.t_h == mid].copy()
g["det"] = [on_detector(x, y) for x, y in zip(g.x, g.y)]
g = g[g.det > 0]
g["recovered"] = g.name.isin(R[R.status == "known"].name)
g.assign(rate=np.hypot(g.vra, g.vdec))[["name", "V", "det", "vra", "vdec", "rate", "recovered", "ra", "dec", "t_h"]].to_csv("k/known_predicted.csv", index=False)
print(f"known objects predicted on a detector at t={mid} h: {len(g)}; recovered {int(g.recovered.sum())}")
print(g.sort_values("V")[["name", "V", "det", "vra", "vdec", "recovered", "ra", "dec"]].round(3).to_string())

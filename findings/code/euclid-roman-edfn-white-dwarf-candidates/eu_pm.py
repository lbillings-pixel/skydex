"""Proper motions from Euclid DR1 per-epoch stacks + Roman (standard branch: Roman-Euclid separation <= 0.5"), per eu/PLAN.md.
Inputs from eu_cal.py (euc_aligned.parquet, rom_det.parquet; positions in arcsec in one galaxy-defined tangent frame).
Steps: cluster Euclid detections across stacks (0.3"); cluster Roman detections across exposures (0.12");
Euclid per-epoch error model from residuals of point-like and galaxy clusters vs magnitude; Roman object position = median
of detections with robust error; pair Roman object -> nearest Euclid cluster within 0.5"; weighted linear fits
(all epochs; Euclid-only). Output <out>/pm_objects.parquet and printed diagnostics.
Usage: python -I eu_pm.py <caldir>"""
import sys, os, numpy as np, pandas as pd
from scipy.spatial import cKDTree

cd = sys.argv[1]
E = pd.read_parquet(os.path.join(cd, "euc_aligned.parquet"))
R = pd.read_parquet(os.path.join(cd, "rom_det.parquet"))
YR = 365.25

def cluster(x, y, grp, link):
    """Sequential seeding by group (stack / exposure): returns cluster id per row. Seed position = running mean."""
    cid = np.full(len(x), -1); sx, sy, sn = [], [], []
    order = pd.Series(np.arange(len(x))).groupby(grp).apply(list)
    tree = None
    for idx in order:
        idx = np.asarray(idx)
        if tree is not None:
            d, j = tree.query(np.c_[x[idx], y[idx]], distance_upper_bound=link)
            hit = np.isfinite(d)
            # one detection per cluster per group: keep the closest
            jj = j[hit]; dd = d[hit]; ii = idx[hit]
            o = np.lexsort((dd, jj)); first = np.r_[True, jj[o][1:] != jj[o][:-1]]
            win = ii[o][first]; cid[win] = jj[o][first]
            SX = np.asarray(sx); SY = np.asarray(sy); SN = np.asarray(sn, float)
            np.add.at(SX, jj[o][first], x[win]); np.add.at(SY, jj[o][first], y[win]); np.add.at(SN, jj[o][first], 1)
            sx, sy, sn = list(SX), list(SY), list(SN)
        new = idx[cid[idx] < 0]
        base = len(sx); cid[new] = base + np.arange(len(new))
        sx += list(x[new]); sy += list(y[new]); sn += [1.0] * len(new)
        tree = cKDTree(np.c_[np.asarray(sx) / np.asarray(sn), np.asarray(sy) / np.asarray(sn)])
    return cid

# ---------------- Euclid clusters ----------------
E = E[(E.spurious_flag == 0)].reset_index(drop=True)
E["cid"] = cluster(E.xa.values, E.ya.values, E["stack"].values, 0.3)
E["t"] = E.mjd_mean
E["mj"] = np.where(E.flux_j_templfit > 0, -2.5 * np.log10(E.flux_j_templfit.clip(lower=1e-9)) + 23.9, np.nan)
E["mh"] = np.where(E.flux_h_templfit > 0, -2.5 * np.log10(E.flux_h_templfit.clip(lower=1e-9)) + 23.9, np.nan)
E["deep"] = (E.purpose == "DATA_RELEASE_DEEP").astype(int)
# magnitude used for the error model: VIS if detected in VIS, else H
E["merr_key"] = np.where(E.vis_det == 1, E.mvis, E.mh + 1.0)

def wfit(t, x, s):
    w = 1 / s ** 2; t0 = np.sum(w * t) / np.sum(w); A = np.c_[np.ones_like(t), t - t0]
    C = np.linalg.inv(A.T @ (A * w[:, None])); b = C @ (A.T @ (w * x))
    chi = np.sum(w * (x - A @ b) ** 2)
    return b[1], np.sqrt(C[1, 1]), b[0], t0, chi

# error model, pass 1: per-detection residual from the cluster's own linear fit (point-like) or mean (galaxies)
g = E.groupby("cid"); ne = g.t.transform("size")
E["plp"] = g.point_like_prob.transform("median")
M = E[ne >= 8].copy()
def resid(df):
    t = (df.t.values - df.t.mean()) / YR
    out = []
    for c in ("xa", "ya"):
        A = np.c_[np.ones_like(t), t] if df.plp.iloc[0] > 0.5 else np.ones((len(t), 1))
        b = np.linalg.lstsq(A, df[c].values, rcond=None)[0]; out.append(df[c].values - A @ b)
    k = 2 if df.plp.iloc[0] > 0.5 else 1
    return pd.DataFrame({"rx": out[0], "ry": out[1], "corr": np.sqrt(len(t) / (len(t) - k))}, index=df.index)
sub = M[(M.plp > 0.5) | (M.plp < 0.02)]
sub = sub[sub.cid.isin(sub.cid.drop_duplicates().sample(min(40000, sub.cid.nunique()), random_state=1))]
RS = sub.groupby("cid", group_keys=False).apply(resid)
sub = sub.join(RS)
sub["r1"] = np.sqrt(0.5 * (sub.rx ** 2 + sub.ry ** 2)) * sub["corr"]
sub["mbin"] = np.clip(np.floor(sub.merr_key * 2) / 2, 17, 27.5)
sub["cls"] = np.where(sub.plp > 0.5, "pt", "gal")
EM = sub.groupby(["cls", "deep", "mbin"]).r1.apply(lambda r: 1.4826 * np.median(np.abs(r)) * 1.0).rename("sig").reset_index()
EM.to_csv(os.path.join(cd, "euclid_errmodel.csv"), index=False)
print("Euclid per-epoch sigma (mas), point-like, by deep flag and mag:")
print((EM[EM.cls == "pt"].pivot(index="mbin", columns="deep", values="sig") * 1000).round(1).to_string())
print("galaxies:"); print((EM[EM.cls == "gal"].pivot(index="mbin", columns="deep", values="sig") * 1000).round(1).to_string())
lut = {(c, d, m): s for c, d, m, s in EM[["cls", "deep", "mbin", "sig"]].itertuples(index=False)}
def esig(cls, deep, m):
    mb = np.clip(np.floor(m * 2) / 2, 17, 27.5)
    return np.array([lut.get((c, d, b), np.nan) for c, d, b in zip(cls, deep, mb)])
E["cls"] = np.where(E.plp > 0.5, "pt", "gal")
E["sig"] = esig(E.cls.values, E.deep.values, E.merr_key.fillna(27.5).values)
E["sig"] = E.sig.fillna(E.sig.max()).clip(lower=0.003)

# ---------------- Roman objects ----------------
R = R[((R.image_flags.astype("int64") & 1) == 0) & np.isfinite(R.xa) & np.isfinite(R.ya)].reset_index(drop=True)  # drop DO_NOT_USE only (eu_flagtest.py: other pixel flags cost ~1.2x in scatter)
R["fr"] = R.visit.astype(str) + "_" + R.exp.astype(str)
R["rid"] = cluster(R.xa.values, R.ya.values, R.fr.values, 0.12)
R["night"] = np.floor(R.t - 0.3).astype(int)
g = R.groupby("rid")
RO = pd.DataFrame({"rx": g.xa.median(), "ry": g.ya.median(), "rt": g.t.mean(), "rn": g.size(), "rnights": g.night.nunique(),
                   "rext": g.is_extended.mean(), "rnn": g.nn_distance.median()})
for c, k in (("xa", "rsx"), ("ya", "rsy")):
    dev = (R[c] - R.rid.map(RO["rx" if c == "xa" else "ry"])).abs()
    RO[k] = 1.4826 * dev.groupby(R.rid).median() / np.sqrt(RO.rn) * 1.2533
RO.loc[RO.rn <= 2, ["rsx", "rsy"]] = np.nan
mags = R.pivot_table(index="rid", columns="filt", values="mag", aggfunc="median")
for f in ("f062", "f146", "f184"):
    RO[f"m_{f}"] = mags[f] if f in mags else np.nan
RO = RO[RO.rn >= 3]
print(f"Roman objects with >=3 detections: {len(RO)}; median detections {RO.rn.median():.0f}")
RO.to_parquet(os.path.join(cd, "rom_objects.parquet"))
E.to_parquet(os.path.join(cd, "euc_det.parquet"), index=False)

# ---------------- pairing and fits ----------------
EC = E.groupby("cid").agg(ex=("xa", "median"), ey=("ya", "median"), en=("t", "size"), plp=("plp", "first"),
                          mvis=("mvis", "median"), mj=("mj", "median"), mh=("mh", "median"), visfrac=("vis_det", "mean"),
                          gaia=("gaia_id", "min"), blend=("blended_prob", "median"), deblend=("deblended_flag", "max"))
tE = cKDTree(np.c_[EC.ex, EC.ey])
d, j = tE.query(np.c_[RO.rx, RO.ry], distance_upper_bound=0.5)
ok = np.isfinite(d)
P = RO[ok].copy(); P["cid"] = EC.index.values[j[ok]]; P["sep"] = d[ok]
P = P.sort_values("sep").drop_duplicates("cid")  # one Roman object per Euclid cluster
Eg = dict(tuple(E[E.cid.isin(P.cid)].groupby("cid")))
rows = []
for r in P.itertuples():
    e = Eg[r.cid]
    if len(e) < 3: continue
    t = np.r_[e.t.values, r.rt] / YR; out = dict(rid=r.Index, cid=r.cid)
    for ax, rc, rs in (("x", r.rx, r.rsx), ("y", r.ry, r.rsy)):
        rs = np.sqrt((rs if np.isfinite(rs) else 0.03) ** 2 + 0.004 ** 2)
        pm, spm, c0, t0, chi = wfit(t, np.r_[e[f"{ax}a"].values, rc], np.r_[e.sig.values, rs])
        pe, spe, _, _, chie = wfit(e.t.values / YR, e[f"{ax}a"].values, e.sig.values)
        out.update({f"pm{ax}": pm * 1000, f"spm{ax}": spm * 1000, f"chi{ax}": chi, f"pme{ax}": pe * 1000, f"spme{ax}": spe * 1000, f"chie{ax}": chie})
    out.update(ne=len(e), tspan_e=(e.t.max() - e.t.min()) / YR, dof=2 * (len(e) + 1) - 4)
    rows.append(out)
F = pd.DataFrame(rows).merge(P.reset_index(), left_on=["rid", "cid"], right_on=["rid", "cid"]).merge(EC, left_on="cid", right_index=True)
F["pm"] = np.hypot(F.pmx, F.pmy); F["spm"] = np.sqrt(0.5 * (F.spmx ** 2 + F.spmy ** 2))
F["pme"] = np.hypot(F.pmex, F.pmey); F["spme"] = np.sqrt(0.5 * (F.spmex ** 2 + F.spmey ** 2))
F["rchi"] = (F.chix + F.chiy) / F.dof
F.to_parquet(os.path.join(cd, "pm_objects.parquet"), index=False)
print(f"paired objects with fits: {len(F)}")
gal = F[(F.plp < 0.02) & (F.rext > 0.5)]
for lo in (18, 20, 21, 22, 23, 24):
    s = gal[(gal.mvis >= lo) & (gal.mvis < lo + 1)]
    if len(s) > 20:
        print(f"galaxies VIS {lo}-{lo + 1}: n {len(s)}  median pm (x,y) {s.pmx.median():+.2f} {s.pmy.median():+.2f} mas/yr; "
              f"robust scatter {1.4826 * np.median(np.abs(s.pmx - s.pmx.median())):.2f} {1.4826 * np.median(np.abs(s.pmy - s.pmy.median())):.2f}; "
              f"median formal {s.spm.median():.2f}")

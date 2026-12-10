"""Per-object pixel confirmation and photometry from the difference-image measurements.

Usage: python -I k_conf.py <prefix>   (reads <prefix>_pairs.csv, <prefix>_stars.csv; writes <prefix>_obj.csv, <prefix>_epochs.csv)
Rule (fixed before looking at the results): an object is pixel-confirmed if it has >= 2 epochs, the stacked
statistic Z = sum(z_i)/sqrt(n) of the r = 2 px capsule is >= 5 after dropping epochs further than max(6, |median|)
from the median (cosmic rays in the on- or reference exposure; only when n >= 3), and at least two epochs have z_i >= 2.
The clip was one-sided (high only) in the first run; it was made two-sided after that run showed cosmic rays
in reference exposures driving large negative outliers. The empty-sky control tracks use the same rule.
"""
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore')
pre = sys.argv[1]
P = pd.read_csv(pre + "_pairs.csv"); S = pd.read_csv(pre + "_stars.csv")
P = P.merge(S[["iexp", "det", "f2_over_kron", "f4_over_kron"]], on=["iexp", "det"])
P = P[(P.bad2 <= 0.2 * P.n2) & (P.bad4 <= 0.2 * P.n4)].copy()
ck2 = [f"c2_{k}" for k in range(8)]; ck4 = [f"c4_{k}" for k in range(8)]
zc2 = P[ck2].values / (P.sig_pix.values * np.sqrt(P.n2.values))[:, None]; zc4 = P[ck4].values / (P.sig_pix.values * np.sqrt(P.n4.values))[:, None]
def rstd(a): a = a[np.isfinite(a)]; return 1.4826 * np.median(np.abs(a - np.median(a)))
k2 = {f: rstd(zc2[P.filt.values == f]) for f in P.filt.unique()}; k4 = {f: rstd(zc4[P.filt.values == f]) for f in P.filt.unique()}
P["s2"] = P.sig_pix * np.sqrt(P.n2) * P.filt.map(k2); P["s4"] = P.sig_pix * np.sqrt(P.n4) * P.filt.map(k4)
zz = (P[ck2].values / P.s2.values[:, None]); zz = zz[np.isfinite(zz)]
print("noise scale vs pixel-MAD estimate, r=2:", {f: round(v, 2) for f, v in k2.items()}, "r=4:", {f: round(v, 2) for f, v in k4.items()})
print(f"empty-sky control capsules: {len(zz)}; |z|>5: {(np.abs(zz) > 5).mean():.4f} (z>5: {(zz > 5).mean():.4f}, z<-5: {(zz < -5).mean():.4f}); |z|>3: {(np.abs(zz) > 3).mean():.4f} (Gaussian 0.0027)")
P["z2"] = P.f2 / P.s2
for k in range(8): P[f"zc_{k}"] = P[f"c2_{k}"] / P.s2
P["F4"] = P.f4 / P.f4_over_kron; P["E4"] = P.s4 / P.f4_over_kron; P["F2"] = P.f2 / P.f2_over_kron; P["E2"] = P.s2 / P.f2_over_kron
ep = P.groupby(["oid", "filt", "det", "iexp"]).agg(t_h=("t_h", "first"), nref=("iref", "size"), z2=("z2", "median"), F4=("F4", "median"), E4=("E4", "median"), F2=("F2", "median"), E2=("E2", "median"),
    static4=("static4", "median"), static_sig=("static_sig", "median"), n4=("n4", "first"), trail_px=("trail_px", "first"), **{f"zc_{k}": (f"zc_{k}", "median") for k in range(8)}).reset_index()
if len(sys.argv) > 2 and sys.argv[2] == "rej":
    Mem = pd.read_parquet("k/real_members.parquet", columns=["tid", "iexp", "det"]).rename(columns={"tid": "oid"}).drop_duplicates()
else:
    Mem = pd.read_parquet("k/real_object_members.parquet", columns=["oid", "iexp", "det"]).drop_duplicates()
Mem["member"] = True
ep = ep.merge(Mem, on=["oid", "iexp", "det"], how="left"); ep["member"] = ep.member.fillna(False).astype(bool)
# r = 2 px capsule fluxes are put on the r = 4 px scale with the bright movers themselves (a trail's
# enclosed fraction differs from a star's), per filter
big = ep[(ep.F4 / ep.E4 > 30)]
r2cal = (big.F2 / big.F4).groupby(big.filt).median().to_dict()
print("r=2 / r=4 capsule flux ratio from bright movers:", {k: round(v, 3) for k, v in r2cal.items()}, "n =", big.groupby("filt").size().to_dict())
ep["F2"] = ep.F2 / ep.filt.map(r2cal).fillna(1.0); ep["E2"] = ep.E2 / ep.filt.map(r2cal).fillna(1.0)
ep.to_csv(pre + "_epochs.csv", index=False)
def stat(z):
    z = np.asarray(z, float); z = z[np.isfinite(z)]; n = len(z)
    if n == 0: return 0, np.nan, 0, False
    keep = z[np.abs(z - np.median(z)) <= max(6.0, abs(np.median(z)))] if n >= 3 else z
    Z = keep.sum() / np.sqrt(len(keep)); n2 = int((z >= 2).sum())
    return n, Z, n2, bool(n >= 2 and Z >= 5 and n2 >= 2)
rows, ctrl = [], []
for oid, g in ep.groupby("oid"):
    n, Z, n2, ok = stat(g.z2)
    r = dict(oid=oid, n_epochs=n, Z=Z, n_z2=n2, confirmed=ok, static_frac=float(np.median(g.static4 / (g.static_sig * np.sqrt(g.n4)))))
    nn, Zn, n2n, okn = stat(g[~g.member].z2)
    r.update(n_nonmember=nn, Z_nonmember=Zn, n_z2_nonmember=n2n)
    for f, gf in g.groupby("filt"):
        nf = len(gf); s4 = np.median(gf.F4) / (1.25 * np.median(gf.E4) / np.sqrt(nf))
        use4 = s4 >= 10
        F = np.median(gf.F4 if use4 else gf.F2); Eo = 1.25 * np.median(gf.E4 if use4 else gf.E2) / np.sqrt(nf)
        r[f"nep_{f}"] = nf; r[f"flux_{f}"] = F; r[f"ferr_{f}"] = Eo; r[f"ap_{f}"] = 4 if use4 else 2
        r[f"r2_r4_{f}"] = np.median(gf.F2) / np.median(gf.F4) if np.median(gf.F4) > 0 else np.nan
    rows.append(r)
    for k in range(8): ctrl.append(stat(g[f"zc_{k}"]))
O = pd.DataFrame(rows); O.to_csv(pre + "_obj.csv", index=False)
ctrl = pd.DataFrame(ctrl, columns=["n", "Z", "n2", "ok"])
print("objects measured:", len(O), "| confirmed:", int(O.confirmed.sum()), "| epochs per object quantiles:", O.n_epochs.quantile([0, .1, .5, .9, 1]).to_dict())
print("Z quantiles (objects):", O.Z.quantile([0, .05, .1, .25, .5, .9]).round(1).to_dict())
print("control tracks:", len(ctrl), "with >=2 epochs:", int((ctrl.n >= 2).sum()), "| passing the rule:", int(ctrl.ok.sum()), "| Z quantiles:", ctrl.Z.quantile([.01, .5, .99, .999, 1]).round(2).to_dict())
import json
json.dump(dict(control_capsules=int(len(zz)), control_capsules_frac_beyond_5sigma=float((np.abs(zz) > 5).mean()), control_capsules_frac_beyond_3sigma=float((np.abs(zz) > 3).mean()),
               control_tracks=int((ctrl.n >= 2).sum()), control_tracks_passing=int(ctrl.ok.sum()), noise_scale_r2={k: float(v) for k, v in k2.items()}, noise_scale_r4={k: float(v) for k, v in k4.items()},
               r2_to_r4_scale={k: float(v) for k, v in r2cal.items()}, n_pairs=int(len(P)), n_epoch_measurements=int(len(ep))), open(pre + "_conf.json", "w"), indent=1)
hi = O[[c for c in O.columns if c.startswith("r2_r4")]]
print("r=2 / r=4 scaled-flux ratio for bright objects (should be ~1):", {c: round(float(O.loc[(O[c.replace('r2_r4', 'flux')] / O[c.replace('r2_r4', 'ferr')] > 30), c].median()), 3) for c in hi.columns})
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
nm = O[O.n_nonmember >= 2]
print("prediction test (epochs where the catalogue had no detection of the object): objects with >= 2 such epochs:", len(nm), "| Z_nonmember quantiles:", nm.Z_nonmember.quantile([0, .1, .25, .5, .75, .9]).round(2).to_dict(), "| Z>=3:", int((nm.Z_nonmember >= 3).sum()), "Z>=2:", int((nm.Z_nonmember >= 2).sum()), "Z<0:", int((nm.Z_nonmember < 0).sum()))
print("first-rule (one-sided clip) failures now passing are listed with the rest below")
print(O[O.oid.isin(["K0001", "K0017", "K0178", "K0130", "K0021", "K0112", "K0134", "K0164", "K0150", "K0055", "K0008", "K0053", "K0181"])][["oid", "n_epochs", "Z", "n_z2", "n_nonmember", "Z_nonmember", "static_frac"]].round(2).to_string())
print(O[~O.confirmed][["oid", "n_epochs", "Z", "n_z2", "n_nonmember", "Z_nonmember", "static_frac"]].round(2).to_string())

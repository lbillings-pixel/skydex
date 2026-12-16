"""Diagnostic after the amendment-3 PC2 failure (not a rule change): our acceleration from (i) the pre-registered
acc+jerk curvature fit, (ii) an acc-only fit, each with errors rescaled to chi2/nu = 1, against the Gaia
nearest_stars_dynamics 'acc' and 'jrk' rows. Same sigma as the *_b run (R(G) late-era factor)."""
import numpy as np, pandas as pd
import search as S, search_c as SC, dr4epoch as de

A = pd.read_csv("data/nsd_acc.csv", dtype={"source_id": "int64"})
allm = pd.read_csv("data/nsd_all_models.csv", dtype={"source_id": "int64"})
jrk = allm[allm.model_type == "jrk"].set_index("source_id")
tg = pd.read_csv("data/targets.csv", dtype={"source_id": "int64"}).set_index("source_id")
rows = []
for r in A.itertuples():
    try:
        d, sig, _ = S.prepare(f"data/ep/ep_{r.source_id}.csv", 0.0)
    except Exception:
        continue
    if sig is None:
        continue
    sig = SC.era_sigma(d, sig, float(tg.phot_g_mean_mag[r.source_id]))
    out = dict(source_id=r.source_id, name=tg.main_id[r.source_id], n=len(d))
    Ac = S.design_curv(d)
    for lab, A_ in (("accjerk", Ac), ("acconly", Ac[:, :7])):
        p, C, _, _ = de.wls(A_, d.w.values, sig)
        res = (d.w.values - A_ @ p) / sig
        f = max(np.sum(res ** 2) / (len(d) - A_.shape[1]), 1.0)
        e = np.sqrt(np.diag(C)[5:7] * f)
        for ref, R in (("acc", (r.accel_ra, r.accel_ra_error, r.accel_dec, r.accel_dec_error)),
                       ("jrk", tuple(jrk.loc[r.source_id, ["accel_ra", "accel_ra_error", "accel_dec", "accel_dec_error"]]) if r.source_id in jrk.index else (np.nan,) * 4)):
            z = max(abs((p[5] - R[0]) / np.hypot(e[0], R[1])), abs((p[6] - R[2]) / np.hypot(e[1], R[3])))
            out[f"z_{lab}_vs_{ref}"] = z
        out[f"chi2nu_{lab}"] = f
    rows.append(out)
t = pd.DataFrame(rows)
t.to_csv("diag/pc2_models.csv", index=False)
for c in [x for x in t.columns if x.startswith("z_")]:
    print(c, "agree(<=3):", int((t[c] <= 3).sum()), "of", int(t[c].notna().sum()))
print(t[["chi2nu_accjerk", "chi2nu_acconly"]].describe().round(2).to_string())

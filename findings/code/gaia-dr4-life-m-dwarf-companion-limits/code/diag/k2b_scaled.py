"""Diagnostic (not part of the prereg pipeline): K2b as written uses formal half-fit covariances. Here each half's
covariance is scaled by max(1, chi2_half / (n_half - 9)). Calibration: stars with a DR4 NSS orbital solution."""
import sys
from multiprocessing import Pool
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, ".")
import dr4epoch as de, search as S, search_c as SC
from vet_C import polish, rs_stats

v = pd.read_csv("out/vetting_b.csv", dtype={"source_id": "int64"})
tg = pd.read_csv("data/targets.csv", dtype={"source_id": "int64"}).set_index("source_id")

def one(sid):
    G = float(tg.loc[sid].phot_g_mean_mag)
    d, sig, _ = S.prepare(f"data/ep/ep_{sid}.csv", 0.0); sig = SC.era_sigma(d, sig, G); n = len(d)
    P, e, tp = polish(d, sig, rs_stats(d, sig)["P_best"])  # exactly as vet_C
    h = n // 2; parts = []
    for m in (slice(0, h), slice(h, None)):
        dd = d.iloc[m].reset_index(drop=True); A = de.design_orbit(dd, P, e, tp)
        pp, cc, _, chi2 = de.wls(A, dd.w.values, sig[m])
        parts.append((pp[5:9], cc[5:9, 5:9], max(1.0, chi2 / (len(dd) - 9))))
    dv = parts[0][0] - parts[1][0]
    raw = float(dv @ np.linalg.solve(parts[0][1] + parts[1][1], dv))
    sc = float(dv @ np.linalg.solve(parts[0][1] * parts[0][2] + parts[1][1] * parts[1][2], dv))
    return dict(source_id=sid, p_raw=stats.chi2.sf(raw, 4), p_scaled=stats.chi2.sf(sc, 4), f1=parts[0][2], f2=parts[1][2])

if __name__ == "__main__":
    ids = list(v[v.K2b_pass.notna()].source_id)
    with Pool(8) as p: r = pd.DataFrame(p.map(one, ids))
    r = r.merge(v[["source_id", "name", "nss_types", "in_nsd", "P", "K2b_p"]], on="source_id")
    r.to_csv("diag/k2b_scaled.csv", index=False)
    orb = r.nss_types.astype(str).str.contains("Orbital")
    for lab, s in (("NSS orbital", r[orb]), ("other NSS/none", r[~orb])):
        print(lab, len(s), "pass raw", int((s.p_raw > .0027).sum()), "pass scaled", int((s.p_scaled > .0027).sum()))
    print("max |p_raw - K2b_p|", float((r.p_raw - r.K2b_p).abs().max()))

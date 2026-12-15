"""Amendment 8 (post hoc, advisor point 3): vetting losses in completeness. For a seeded random subsample of S40
stars, replay each star's injections exactly (same seed and rng order as search.analyse), take those passing the
detection rule used (rs-only, K0 failed), and apply K2a (8-block jackknife, min >= 0.5 T) and K3 (scan-angle n = 2, 3
harmonics <= 0.5 x candidate dchi2) exactly as vet.py does. Output: pass fraction per (a, M) cell; limits.py divides
the exposures by it. K2b and the manual rules are not applied (K2b needs the polished fit; noted as a limitation).
Usage: python inj_vet.py s40 60"""
import json
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

import dr4epoch as de
import search

tag, NSTAR = sys.argv[1], int(sys.argv[2])
res = json.load(open(f"out/{tag}_results.json"))
T_orb, T_curv = res["T_orb"], res["T_curv"]
nm = pd.read_csv("data/noise_model.csv")


def s_of_G(G):
    k = int(np.clip(np.searchsorted(nm.g_hi.values, G, side="right"), 0, len(nm) - 1))
    return float(nm.s_G.values[k])


def stats_cols(d, sig, Y):
    W = 1 / sig ** 2
    c5 = search.chi2_many(de.design5(d), Y, W)
    cc = search.chi2_many(search.design_curv(d), Y, W)
    co, _ = search.orbit_search(d, Y, W)
    n = len(d)
    return c5 - co, c5 - cc, (c5 - co) / np.maximum(co / (n - 12), 1), (c5 - cc) / np.maximum(cc / (n - 9), 1)


def one(row):
    sid, G, mwd, plx = row
    rng = np.random.default_rng(sid % 2 ** 32)
    d, sig, _ = search.prepare(f"data/ep/ep_{sid}.csv", s_of_G(G))
    n = len(d)
    A5 = de.design5(d)
    rng.normal(size=(n, search.NSIM))  # advance the generator past the nulls
    NI = search.NINJ
    mp = np.exp(rng.uniform(np.log(0.5), np.log(80), NI))
    a = np.exp(rng.uniform(np.log(0.3), np.log(15), NI))
    e = rng.uniform(0, 0.6, NI)
    inc = np.rad2deg(np.arccos(rng.uniform(-1, 1, NI)))
    Om = rng.uniform(0, 180, NI)
    w = rng.uniform(0, 360, NI)
    mtot = mwd + mp / search.MJ_PER_MSUN
    P_d = np.sqrt(a ** 3 / mtot) * 365.25
    tp = rng.uniform(0, 1, NI) * P_d / 365.25
    a0 = a * (mp / search.MJ_PER_MSUN) / mtot * plx
    Y = np.column_stack([d.w.values + search.signal(d, *x) for x in zip(a0, P_d, e, inc, Om, w, tp)])
    do, dc, do_rs, dc_rs = stats_cols(d, sig, Y)
    z = np.load(f"out/{tag}/{sid}.npz")
    assert np.allclose(z["inj_a0"], a0) and np.allclose(z["dchi2_orb"][201:], do, rtol=1e-6, atol=1e-6), sid
    det_o, det_c = do_rs > T_orb, dc_rs > T_curv
    det = det_o | det_c
    idx = np.where(det)[0]
    if len(idx) == 0:
        return pd.DataFrame()
    kind_orb = det_o[idx]
    Yd = Y[:, idx]
    jk = np.full((8, len(idx)), np.inf)
    for k, b in enumerate(np.array_split(np.arange(n), 8)):
        m = np.ones(n, bool)
        m[b] = False
        jo, jc, _, _ = stats_cols(d[m].reset_index(drop=True), sig[m], Yd[m])
        jk[k] = np.where(kind_orb, jo, jc)
    T = np.where(kind_orb, T_orb, T_curv)
    k2a = jk.min(0) >= 0.5 * T
    psi = d.theta.values
    Asc = np.column_stack([A5, np.cos(2 * psi), np.sin(2 * psi), np.cos(3 * psi), np.sin(3 * psi)])
    W = 1 / sig ** 2
    dsc = search.chi2_many(A5, Yd, W) - search.chi2_many(Asc, Yd, W)
    k3 = dsc <= 0.5 * np.where(kind_orb, do[idx], dc[idx])
    return pd.DataFrame(dict(source_id=sid, mp=mp[idx], a=a[idx], kind_orb=kind_orb, K2a=k2a, K3=k3))


if __name__ == "__main__":
    st = pd.read_csv(f"out/{tag}_stars.csv", dtype={"source_id": "int64"})
    st = st[st.ok == True].sample(NSTAR, random_state=7)
    s40 = pd.read_csv("data/s40.csv", dtype={"source_id": "int64"}).set_index("source_id")
    rows = []
    for sid in st.source_id:
        S = s40.loc[sid]
        mwd = S.corrected_mass if np.isfinite(S.corrected_mass) else (S.gaia_mass if np.isfinite(S.gaia_mass) else 0.6)
        rows.append((int(sid), float(S.phot_g_mean_mag), float(mwd), float(S.parallax)))
    with Pool(12) as p:
        out = pd.concat(p.map(one, rows), ignore_index=True)
    out["a_bin"] = pd.cut(out.a, [0.3, 1, 3, 10], right=False).astype(str)
    out["m_bin"] = pd.cut(out.mp, [1, 4, 13, 80], right=False).astype(str)
    out["pass"] = out.K2a & out.K3
    out.to_csv(f"out/{tag}_inj_vet.csv", index=False)
    g = out[(out.a_bin != "nan") & (out.m_bin != "nan")].groupby(["a_bin", "m_bin"]).agg(
        n=("pass", "size"), K2a=("K2a", "mean"), K3=("K3", "mean"), pass_frac=("pass", "mean"))
    g.to_csv(f"out/{tag}_inj_vet_cells.csv")
    print(g.round(3).to_string())
    print("overall pass", round(out["pass"].mean(), 3), "K2a", round(out.K2a.mean(), 3), "K3", round(out.K3.mean(), 3),
          "n", len(out))

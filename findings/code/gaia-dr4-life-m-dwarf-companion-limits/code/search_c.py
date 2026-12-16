"""C search driver (prereg 'Statistics', 'Detection limits'). Frozen dr4epoch.py / search.py from A are used unchanged.
Per star: real data, NNULL Gaussian nulls (formal errors around the 5-parameter fit), and the injection grid
(NP periods x NM masses x ND draws). Statistics: S_orb = dchi2_orb_rs, S_curv = dchi2_curv_rs (search.py definitions).
Sigma = formal error (s_G = 0); optional per-era scaling (data/era_scaling.json, set by era_test.py before targets).
Usage: python search_c.py <sample csv> <tag>   (writes out/<tag>/<source_id>.npz and out/<tag>_status.csv)"""
import json
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import dr4epoch as de  # noqa: E402
import search as S  # noqa: E402

NNULL = 100
PGRID_INJ = np.exp(np.linspace(np.log(30), np.log(3000), 12))
MGRID_INJ = np.exp(np.linspace(np.log(0.3), np.log(80), 10))  # M_J
ND = 16
T_ERA_YR = 2018.5
ERA = json.load(open("data/era_scaling.json")) if os.path.exists("data/era_scaling.json") else {"apply": False}


def epoch_year(d):
    return 2017.5 + d.dt.values  # dr4epoch dt is Julian years from T_REF_NS = J2017.5 (t_ns counts from J2010.0)


# Amendment 3: signal-independent late-era factor R(G) from the controls' era test (per 1-mag G bin, floor 1;
# G below the lowest bin uses it; above the highest uses it).
R_BINS = {int(b["G"].split("-")[0]): max(1.0, float(b["median"])) for b in ERA.get("bins", [])}


def era_factor(G):
    if not ERA.get("apply") or not R_BINS:
        return 1.0
    lo = int(np.floor(G))
    lo = min(max(lo, min(R_BINS)), max(R_BINS))
    return R_BINS.get(lo, 1.0)


def era_sigma(d, sig, G):
    """Late-era (>= 2018.5) sigma *= R(G); same factor for real data, nulls and injections (amendment 3)."""
    out = sig.copy()
    out[epoch_year(d) >= T_ERA_YR] *= era_factor(G)
    return out


def run_star(sid, m_host, plx, seed, G):
    p = f"data/ep/ep_{sid}.csv"
    d, sig, ndrop = S.prepare(p, 0.0)
    if sig is None:
        return dict(ok=False, n_transit=len(d))
    sig = era_sigma(d, sig, G)
    n = len(d)
    W = 1 / sig ** 2
    rng = np.random.default_rng(seed)
    A5 = de.design5(d)
    p5 = de.wls(A5, d.w.values, sig)[0]
    base = A5 @ p5
    Ynull = base[:, None] + rng.normal(size=(n, NNULL)) * sig[:, None]
    P, M = np.meshgrid(PGRID_INJ, MGRID_INJ, indexing="ij")
    P, M = np.repeat(P.ravel(), ND), np.repeat(M.ravel(), ND)
    k = len(P)
    e = rng.uniform(0, 0.5, k)
    inc = np.rad2deg(np.arccos(rng.uniform(-1, 1, k)))
    Om, w = rng.uniform(0, 180, k), rng.uniform(0, 360, k)
    tp = rng.uniform(0, 1, k) * P / 365.25
    mtot = m_host + M / S.MJ_PER_MSUN
    a = ((P / 365.25) ** 2 * mtot) ** (1 / 3)
    a0 = a * (M / S.MJ_PER_MSUN) / mtot * plx
    Yinj = np.column_stack([d.w.values + S.signal(d, *x) for x in zip(a0, P, e, inc, Om, w, tp)])
    Y = np.column_stack([d.w.values, Ynull, Yinj])
    c5 = S.chi2_many(A5, Y, W)
    Ac = S.design_curv(d)
    cc = S.chi2_many(Ac, Y, W)
    co, Pb = S.orbit_search(d, Y, W)
    f_o = np.maximum(co / (n - 12), 1.0)
    f_c = np.maximum(cc / (n - 9), 1.0)
    s_orb, s_curv = (c5 - co) / f_o, (c5 - cc) / f_c
    # curvature fit of the real data (PC2): acceleration terms, errors rescaled by f_c
    pc, Cc, _, _ = de.wls(Ac, d.w.values, sig)
    Cc = Cc * f_c[0]
    return dict(ok=True, n_transit=n, n_dropped=ndrop, chi2nu_5=float(c5[0] / (n - 5)), sig_med=float(np.median(sig)),
                S_orb=s_orb[0], S_curv=s_curv[0], P_best=Pb[0],
                null_orb=s_orb[1:NNULL + 1], null_curv=s_curv[1:NNULL + 1],
                inj_orb=s_orb[NNULL + 1:], inj_curv=s_curv[NNULL + 1:], inj_P=P, inj_M=M,
                acc=pc[5:7], acc_err=np.sqrt(np.diag(Cc)[5:7]), jerk=pc[7:9], jerk_err=np.sqrt(np.diag(Cc)[7:9]),
                era_applied=bool(ERA.get("apply")), era_factor=era_factor(G))


def work(args):
    sid, m_host, plx, G, tag = args
    out = f"out/{tag}/{sid}.npz"
    if os.path.exists(out):
        return sid, "done"
    try:
        r = run_star(sid, m_host, plx, seed=int(sid % 2 ** 31), G=G)
    except Exception as ex:  # noqa: BLE001
        return sid, f"error {ex!r}"[:200]
    if not r["ok"]:
        return sid, f"too_few {r['n_transit']}"
    np.savez_compressed(out, **{k_: np.asarray(v) for k_, v in r.items()})
    return sid, "ok"


if __name__ == "__main__":
    from multiprocessing import Pool
    csv_, tag = sys.argv[1], sys.argv[2]
    os.makedirs(f"out/{tag}", exist_ok=True)
    s = pd.read_csv(csv_, dtype={"source_id": "int64"})
    if "m_host" not in s:
        s["m_host"] = 0.3  # controls: nominal mass (only their nulls/statistics are used)
    s = s[[os.path.exists(f"data/ep/ep_{x}.csv") for x in s.source_id]]
    # amendment 3: parallax fallback 1000 / LIFE distance when DR4 gaia_source has none (NSS-acceleration stars)
    plx = s.parallax.where(s.parallax.notna(), 1000.0 / s.get("dist_st_value", pd.Series(np.nan, index=s.index)))
    if plx.isna().any():
        raise SystemExit(f"no parallax for {int(plx.isna().sum())} stars")
    jobs = [(int(r.source_id), float(r.m_host), float(x), float(r.phot_g_mean_mag), tag) for r, x in zip(s.itertuples(), plx)]
    with Pool(int(os.environ.get("NPROC", "8"))) as pool:
        res = list(pool.imap_unordered(work, jobs, chunksize=1))
    st = pd.DataFrame(res, columns=["source_id", "status"])
    st.to_csv(f"out/{tag}_status.csv", index=False)
    print(st.status.str.split().str[0].value_counts().to_dict())

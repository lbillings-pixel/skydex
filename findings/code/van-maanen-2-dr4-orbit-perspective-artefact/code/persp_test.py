"""Hypothesis test: DR4 solutions with rv_used = 3 include a perspective-acceleration term from a fitted (or used)
radial velocity, which the tabulated orbit/acceleration compensate. Impose the DR4 solution plus a perspective
term w_p = -(v_r/d) dt^2 (s pmra + c pmdec), with v_r free (linear) or fixed at rv_used_in_astrometry, and compare
with the free fit. Official NSS mask, per-transit binning, DR4 jitter."""
import os

import numpy as np
import pandas as pd

import dr4epoch as de
import search


def binned(sid, ep, fl, stype):
    dc, _ = de.read_ccd(ep, mask=de.nss_mask(fl, stype), drop_sm=False)
    g = []
    for t, x in dc.groupby("transit_id"):
        wt = 1 / x.err.values ** 2
        g.append(dict(t_ns=np.sum(wt * x.t_ns) / wt.sum(), theta=np.sum(wt * x.theta) / wt.sum(),
                      w=np.sum(wt * x.w) / wt.sum(), err=1 / np.sqrt(wt.sum()), fw=x.fw.iloc[0]))
    g = pd.DataFrame(g)
    g["dt"] = (g.t_ns - de.T_REF_NS) / de.NS_PER_YR
    return g


def test(label, sid, r, ep, fl, stype, ti, acc, rv_fixed):
    g = binned(sid, ep, fl, stype)
    sig = np.sqrt(g.err.values ** 2 + r.astrometric_jitter ** 2)
    A5 = de.design5(g)
    Ao = de.design_orbit(g, r.period, r.eccentricity, r.t_periastron / 365.25)[:, 5:]
    Ac = search.design_curv(g)[:, 5:]
    s, c = np.sin(g.theta.values), np.cos(g.theta.values)
    k = (r.parallax / 1000 / 206265) / 4.74047  # (v_r/d) per km/s, 1/yr
    Ap = -(g.dt.values ** 2) * (s * r.pmra + c * r.pmdec) * k  # per km/s of v_r
    # round 2 (red team): perspective also changes the parallax, d(plx)/dt = -plx v_r/d
    Ax = -g.dt.values * g.fw.values * r.parallax * k  # per km/s of v_r
    imp = Ao @ ti + (Ac @ acc if acc is not None else 0)
    free = de.wls(np.column_stack([A5, Ao] + ([Ac] if acc is not None else [])), g.w.values, sig)[3]
    c_imp = de.wls(A5, g.w.values - imp, sig)[3]
    p, C, _, c_vr = de.wls(np.column_stack([A5, Ap]), g.w.values - imp, sig)
    p2, C2, _, c_vr2 = de.wls(np.column_stack([A5, Ap + Ax]), g.w.values - imp, sig)
    p3, C3, _, _ = de.wls(np.column_stack([A5, Ap, Ax]), g.w.values - imp, sig)
    out = dict(star=label, n=len(g), chi2_free=round(free, 1), chi2_imposed=round(c_imp, 1),
               chi2_imposed_plus_free_vr=round(c_vr, 1), vr_fit=round(p[5], 1), vr_err=round(np.sqrt(C[5, 5]), 1),
               chi2_imposed_plus_full_persp=round(c_vr2, 1), vr_fit_full=round(p2[5], 1),
               vr_err_full=round(np.sqrt(C2[5, 5]), 1), vr_from_plx_term=round(p3[6], 1),
               vr_from_plx_term_err=round(np.sqrt(C3[6, 6]), 1))
    rvs = RVS.get(int(sid))
    if rvs is not None:
        out["rvs_single"] = rvs
        out["chi2_imposed_full_persp_at_rvs"] = round(de.wls(A5, g.w.values - imp - rvs * (Ap + Ax), sig)[3], 1)
    if rv_fixed is not None and np.isfinite(rv_fixed):
        for sgn in (1, -1):
            out[f"chi2_imposed_vr{'+' if sgn > 0 else '-'}{abs(rv_fixed):.0f}"] = round(
                de.wls(A5, g.w.values - imp - sgn * rv_fixed * Ap, sig)[3], 1)
    print(out, flush=True)
    return out


rows = []
_rv = pd.read_csv("raw/all_source_rvs.csv", dtype={"source_id": "int64"})  # DR4 all_source_rvs (RVS, flagged invalid)
RVS = dict(zip(_rv.source_id, _rv.radial_velocity_single))
vm = pd.read_csv("raw/vm2_multi.csv").iloc[0]
rows.append(test("van Maanen 2 (OrbitalAlternativeJerk)", 2552928187080872832, vm, "data/ep/ep_2552928187080872832.csv",
                 "raw/flnss_2552928187080872832.csv", "OrbitalAlternativeJerk",
                 np.array([vm.a_thiele_innes, vm.b_thiele_innes, vm.f_thiele_innes, vm.g_thiele_innes]),
                 np.array([vm.acceleration_ra, vm.acceleration_dec, vm.derivative_acceleration_ra,
                           vm.derivative_acceleration_dec]), None))
tb = pd.read_csv("raw/k5/two_body.csv", dtype={"source_id": "int64"})
for r in tb[tb.rv_used == 3].itertuples():
    fl = f"raw/flnss_{r.source_id}.csv"
    if not os.path.exists(fl):
        de.fetch_nss_flags(r.source_id, fl)
    if r.solution_type not in set(pd.read_csv(fl).solution_type):
        continue
    ti = np.array([r.a_thiele_innes, r.b_thiele_innes, r.f_thiele_innes, r.g_thiele_innes])
    if not np.all(np.isfinite(ti)):
        ti = np.array(de.campbell_to_thiele_innes(r.semi_major_axis, r.inclination, r.pos_ascending_node,
                                                  r.arg_periastron))
    rr = r._replace(eccentricity=r.eccentricity if np.isfinite(r.eccentricity) else 0.0,
                    t_periastron=r.t_periastron if np.isfinite(r.t_periastron) else 0.0)
    rows.append(test(f"{r.source_id} ({r.solution_type}, mu={np.hypot(r.pmra, r.pmdec):.0f})", r.source_id, rr,
                     f"data/ep/ep_{r.source_id}.csv", fl, r.solution_type, ti, None, r.rv_used_in_astrometry))
pd.DataFrame(rows).to_csv("out/persp_test.csv", index=False)

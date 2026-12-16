"""Gaia DR4 epoch astrometry: reader and linear along-scan model.

Facts used (DR4 documentation, datamodel 25.3.1 and section 4.5.1):
- centroid_pos_al: mas, local-plane w coordinate measured from the tangent point (ra0, dec0); calibration and
  attitude already applied.
- obs_time_tcb: ns since J2010.0 (TCB), per CCD. obs_time_bary_corr: ns, TCB(bary) - TCB(Gaia), per transit.
- Reference epoch J2017.5 = J2010.0 + 7.5 Julian years.
- Model (eq. 4.144 / 11.9): w = s*da + c*dd + dt*(s*pmra + c*pmdec) + f_w*plx + s*(B X + G Y) + c*(A X + F Y),
  s = sin(theta), c = cos(theta), theta = scan_pos_angle.
- AGIS weights: sigma^2 = centroid_pos_error_al^2 + agis_source_excess_noise^2 (omit the excess noise when
  changing the source model).
"""
import io
import re
import sys
import urllib.request

import numpy as np
import pandas as pd

NS_PER_YR = 365.25 * 86400e9
T_REF_NS = 7.5 * NS_PER_YR  # J2017.5 relative to J2010.0
URL = ("https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID={sid}"
       "&DATA_STRUCTURE=DATAMODEL_STANDARD&RELEASE=Gaia%20DR4&FORMAT=csv")
UA = {"User-Agent": "skydex-analysis"}


def fetch(source_id, path):
    req = urllib.request.Request(URL.format(sid=source_id), headers=UA)
    with urllib.request.urlopen(req, timeout=120) as r:
        data = r.read()
    with open(path, "wb") as f:
        f.write(data)
    return path


def _arr(cell, dtype=float):
    if not isinstance(cell, str):
        return np.full(10, np.nan)
    items = [x.strip() for x in cell.strip("()").split(",")]
    if dtype is bool:
        return np.array([x == "true" for x in items])
    return np.array([float(x) if x not in ("", "null", "NaN") else np.nan for x in items])


FLAGS_URL = ("https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_FLAGS_NSS&ID={sid}"
             "&DATA_STRUCTURE=DATAMODEL_STANDARD&RELEASE=Gaia%20DR4&FORMAT=csv")


def fetch_nss_flags(source_id, path):
    req = urllib.request.Request(FLAGS_URL.format(sid=source_id), headers=UA)
    with urllib.request.urlopen(req, timeout=120) as r:
        data = r.read()
    with open(path, "wb") as f:
        f.write(data)
    return path


def nss_mask(flags_path, solution_type):
    """{transit_id: bool[10]} of CCDs the NSS solution of this type used (al_used and al_ccd_used)."""
    fl = pd.read_csv(flags_path)
    fl = fl[fl.solution_type == solution_type]
    return {int(r.transit_id): _arr(r.al_ccd_used, bool) & (str(r.al_used).lower() == "true")
            for r in fl.itertuples()}


def read_ccd(path, use_agis=True, drop_sm=True, mask=None):
    """One row per CCD observation (long format). mask: {transit_id: bool[10]} replaces used_by_agis_al."""
    df = pd.read_csv(path)
    rows = []
    for _, r in df.iterrows():
        t = _arr(r.obs_time_tcb)
        th = np.deg2rad(_arr(r.scan_pos_angle))
        w = _arr(r.centroid_pos_al)
        e = _arr(r.centroid_pos_error_al)
        cf = _arr(r.colour_factor_al)
        used = _arr(r.used_by_agis_al, bool)
        if mask is not None:
            used = mask.get(int(r.transit_id), np.zeros(10, bool))
        for k in range(10):
            rows.append(dict(transit_id=r.transit_id, ccd=k, t_ns=t[k] + r.obs_time_bary_corr, theta=th[k],
                             w=w[k], err=e[k], fw=r.parallax_factor_al, colour_factor=cf[k], used=used[k],
                             nu_eff=r.nu_eff_used_in_astrometry))
    out = pd.DataFrame(rows)
    meta = dict(source_id=int(df.source_id.iloc[0]), ra0=float(df.ra0.iloc[0]), dec0=float(df.dec0.iloc[0]),
                excess_noise=float(df.agis_source_excess_noise.iloc[0]), n_transits=len(df))
    ok = np.isfinite(out.w) & np.isfinite(out.err) & np.isfinite(out.t_ns)
    if use_agis:
        ok &= out.used
    if drop_sm:
        ok &= out.ccd > 0
    out = out[ok].reset_index(drop=True)
    out["dt"] = (out.t_ns - T_REF_NS) / NS_PER_YR
    return out, meta


OBMT_CUT_TCB_NS = 154999999999813535  # NSS: observations before 2014-11-29 23:33:20 TCB removed (doc 11.1.3.1)


def read_transits(path, clip=3.0, min_ccd=5, close_h=0.1, gclass_rule=False, return_ccd=False):
    """NSS-style input (DR4 doc 11.1.3.1): AF only; time cut; blended transits rejected; ccd_proc_flags in
    {0, 8192}; per-transit 3-sigma MAD clip about the median, >= min_ccd CCDs before and after; pairs of
    transits closer than close_h hours both removed; then inverse-variance weighted mean per transit.
    Returns one row per transit: t_ns (bary), theta (mean), w, err, fw, transit_id."""
    df = pd.read_csv(path, dtype={"transit_id": "int64"})
    rows = []
    for r in df.itertuples():
        if str(r.blended).lower() == "true":
            continue
        if gclass_rule and r.g_class > 1 and r.g_mag <= 13.3:  # calibration faint star windows (doc wording ambiguous)
            continue
        t = _arr(r.obs_time_tcb); th = np.deg2rad(_arr(r.scan_pos_angle)); w = _arr(r.centroid_pos_al)
        e = _arr(r.centroid_pos_error_al); cpf = _arr(r.ccd_proc_flags)
        ok = np.isfinite(w) & np.isfinite(e) & np.isfinite(t) & np.isfinite(th) & np.isin(cpf, (0, 8192))
        ok[0] = False
        ok &= t > OBMT_CUT_TCB_NS
        if ok.sum() < min_ccd:
            continue
        med = np.median(w[ok]); mad = 1.4826 * np.median(np.abs(w[ok] - med))
        if mad > 0:
            ok &= np.abs(w - med) <= clip * mad
        if ok.sum() < min_ccd:
            continue
        wt = 1 / e[ok] ** 2
        rows.append(dict(transit_id=int(r.transit_id), t_ns=np.sum(wt * t[ok]) / wt.sum() + r.obs_time_bary_corr,
                         theta=np.sum(wt * th[ok]) / wt.sum(), w=np.sum(wt * w[ok]) / wt.sum(),
                         err=1 / np.sqrt(wt.sum()), fw=r.parallax_factor_al, n_ccd=int(ok.sum()),
                         ccd_mask=ok))
    out = pd.DataFrame(rows).sort_values("t_ns").reset_index(drop=True)
    gap_h = np.diff(out.t_ns.values) / 3.6e12
    close = np.zeros(len(out), bool)
    close[:-1] |= gap_h < close_h
    close[1:] |= gap_h < close_h
    out = out[~close].reset_index(drop=True)
    out["dt"] = (out.t_ns - T_REF_NS) / NS_PER_YR
    return out


def drop_worst_transit(d, A, sig, zmax=5.0):
    """NSS allows at most one outlying transit to be rejected (doc 11.2.4.3.1; threshold not documented, 5 used).
    Returns (d, kept_mask)."""
    p, cov, r, chi2 = wls(A, d.w.values, sig)
    z = np.abs(r / sig)
    keep = np.ones(len(d), bool)
    if z.max() > zmax:
        keep[np.argmax(z)] = False
    return d[keep].reset_index(drop=True), keep


def design5(d):
    s, c = np.sin(d.theta.values), np.cos(d.theta.values)
    dt = d.dt.values
    return np.column_stack([s, c, d.fw.values, dt * s, dt * c])  # da*, dd, plx, pmra, pmdec


def wls(A, y, sig):
    W = 1.0 / sig ** 2
    N = A.T @ (A * W[:, None])
    cov = np.linalg.inv(N)
    p = cov @ (A.T @ (W * y))
    r = y - A @ p
    return p, cov, r, float(np.sum(r ** 2 * W))


def fit5(d, excess_noise=0.0):
    sig = np.sqrt(d.err.values ** 2 + excess_noise ** 2)
    return wls(design5(d), d.w.values, sig)


def kepler_E(M, e):
    E = M + e * np.sin(M)
    for _ in range(50):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def xy(dt_yr, P_d, e, tp_yr):
    """Elliptical rectangular coordinates X, Y; times in yr relative to J2017.5."""
    M = 2 * np.pi * (dt_yr - tp_yr) * 365.25 / P_d
    E = kepler_E(np.mod(M, 2 * np.pi), e)
    return np.cos(E) - e, np.sqrt(1 - e ** 2) * np.sin(E)


def design_orbit(d, P_d, e, tp_yr):
    """Linear in (da*, dd, plx, pmra, pmdec, A, B, F, G) for fixed P, e, Tp."""
    X, Y = xy(d.dt.values, P_d, e, tp_yr)
    s, c = np.sin(d.theta.values), np.cos(d.theta.values)
    return np.column_stack([design5(d), c * X, s * X, c * Y, s * Y])  # A, B, F, G


def model_orbit(d, theta):
    """theta = (da*, dd, plx, pmra, pmdec, A, B, F, G, P_d, e, tp_yr)."""
    return design_orbit(d, theta[9], theta[10], theta[11]) @ np.asarray(theta[:9])


def full_cov(d, sig, theta, steps=(1e-4, 1e-5, 1e-4)):
    """Covariance of all 12 parameters from the numerical Jacobian at theta (Gauss-Newton)."""
    theta = np.asarray(theta, float)
    J = np.empty((len(d), 12))
    J[:, :9] = design_orbit(d, *theta[9:12])
    for k, h in zip((9, 10, 11), steps):
        hp, hm = theta.copy(), theta.copy()
        hp[k] += h; hm[k] -= h
        J[:, k] = (model_orbit(d, hp) - model_orbit(d, hm)) / (2 * h)
    W = 1 / sig ** 2
    return np.linalg.inv(J.T @ (J * W[:, None]))


def campbell_errors(theta, cov):
    """Linearised errors on (a0, i, Omega, omega) from the Thiele-Innes covariance (numerical Jacobian of
    campbell_to_thiele_innes, inverted; avoids Monte Carlo bias along the curved omega-Tp degeneracy and angle wraps)."""
    c0 = np.array(thiele_innes_to_campbell(*theta[5:9]))
    J = np.empty((4, 4))
    steps = (1e-6 * max(c0[0], 1e-3), 1e-5, 1e-5, 1e-5)
    for k, h in enumerate(steps):
        cp, cm = c0.copy(), c0.copy()
        cp[k] += h; cm[k] -= h
        J[:, k] = (np.array(campbell_to_thiele_innes(*cp)) - np.array(campbell_to_thiele_innes(*cm))) / (2 * h)
    Jinv = np.linalg.inv(J)  # d(campbell)/d(TI)
    C = Jinv @ cov[5:9, 5:9] @ Jinv.T
    return np.sqrt(np.diag(C))


def thiele_innes_to_campbell(A, B, F, G):
    u = (A ** 2 + B ** 2 + F ** 2 + G ** 2) / 2
    v = A * G - B * F
    a0 = np.sqrt(u + np.sqrt((u + v) * (u - v)))
    wpO = np.arctan2(B - F, A + G)
    wmO = np.arctan2(-B - F, A - G)
    w = (wpO + wmO) / 2
    O = (wpO - wmO) / 2
    if O < 0:
        O += np.pi; w += np.pi
    inc = np.arccos(v / a0 ** 2)
    return a0, np.rad2deg(inc), np.rad2deg(O) % 180, np.rad2deg(w) % 360


def campbell_to_thiele_innes(a0, inc_deg, O_deg, w_deg):
    i, O, w = np.deg2rad([inc_deg, O_deg, w_deg])
    A = a0 * (np.cos(w) * np.cos(O) - np.sin(w) * np.sin(O) * np.cos(i))
    B = a0 * (np.cos(w) * np.sin(O) + np.sin(w) * np.cos(O) * np.cos(i))
    F = -a0 * (np.sin(w) * np.cos(O) + np.cos(w) * np.sin(O) * np.cos(i))
    G = -a0 * (np.sin(w) * np.sin(O) - np.cos(w) * np.cos(O) * np.cos(i))
    return A, B, F, G


if __name__ == "__main__":
    d, m = read_ccd(sys.argv[1])
    p, cov, r, chi2 = fit5(d, m["excess_noise"])
    names = ["dra*", "ddec", "plx", "pmra", "pmdec"]
    print(m, "n_ccd", len(d))
    for n, v, e in zip(names, p, np.sqrt(np.diag(cov))):
        print(f"{n:6s} {v:12.5f} +- {e:.5f}")
    print("chi2/dof", chi2 / (len(d) - 5))

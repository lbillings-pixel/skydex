"""Rotation pipeline, pass C: period search, false-alarm calibration and checks (docs/04_prereg_rotation.md
sections 4, 5.1, 5.3 and 6), from the photometry tables of rot_phot.py.

Model (relative flux, linear least squares): y = F/F_s = c_s + beta_s (t - t_s) + sum_{k=1,2} a_k cos 2 pi k nu t
+ b_k sin 2 pi k nu t, one (c_s, beta_s) per (block, detector) segment. Statistic: dchi2(nu) = chi2(null) -
chi2(full), on nu in [1/T_max, 1/0.4 h], step 1/(10 T_tot).

Error scale per object: errors multiplied by sqrt(median reduced chi2 of the null model over the object's null
trails). FAP: the pooled null maxima are fitted with P(max > x) = 1 - (1 - Q4(x))^K, Q4 the chi2_4 survival
function and K = kappa * T_tot * (nu_max - nu_min) (kappa fitted by maximum likelihood).

Usage: python -I rot_period.py <phot dir> <out dir> <jitter_exposures.csv> <k_exposures.csv> [oid,...|all]
                               [--params injection_params.csv] [--floor f] [--empirical-fap]
--empirical-fap (2026-12-11): every FAP is recalibrated against the pooled null maxima (see fap_K).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

P_MIN_H = 0.4
EXPT_H = 294.10974 / 3600
NBOOT = 1000
RNG = np.random.default_rng(7)


FLOOR = 0.0   # fractional systematic error floor (set with --floor; measured on the development set)
SCALE = {}    # current object's statistical error scale (from its null trails, computed WITHOUT the floor)


def prep(P, ap=2, floor=True):
    P = P[P.usable].copy()
    P["Fs"] = P.groupby("seg")[f"F{ap}"].transform("median")
    P["y"] = P[f"F{ap}"] / P.Fs
    P["e_stat"] = P[f"e{ap}"] / P.Fs.abs()
    # the systematic floor models flat-field / intra-pixel errors that injected trails do not feel: it is added
    # for real objects and variable injections, not for the constant null trails that calibrate the FAP
    P["e"] = np.sqrt((P.e_stat * SCALE.get("cur", 1.0)) ** 2 + (FLOOR ** 2 if floor else 0.0))
    P = P[np.isfinite(P.y) & np.isfinite(P.e) & (P.e > 0)]
    return P.sort_values("t_h")


def basis_null(P):
    segs = sorted(P.seg.unique())
    cols = []
    for s in segs:
        m = (P.seg == s).to_numpy().astype(float)
        ts = P.t_h[P.seg == s].mean()
        cols += [m, m * (P.t_h.to_numpy() - ts)]
    return np.vstack(cols).T


def chi2_fit(X, y, w):
    Xw, yw = X * w[:, None], y * w
    beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    r = yw - Xw @ beta
    return float(r @ r), beta


def fourier(t, nu, nh=2):
    return np.vstack([f(2 * np.pi * k * nu * t) for k in range(1, nh + 1) for f in (np.cos, np.sin)]).T


def grid(P):
    spans = P.groupby("seg").t_h.agg(lambda v: v.max() - v.min())
    Tmax, Ttot = float(spans.max()), float(P.t_h.max() - P.t_h.min())
    nu = np.arange(1.0 / Tmax, 1.0 / P_MIN_H, 1.0 / (10 * Ttot))
    return nu, Tmax, Ttot


def periodogram(P, nu, scale=1.0, nh=2, X0=None):
    t, y, w = P.t_h.to_numpy(), P.y.to_numpy(), 1.0 / (P.e.to_numpy() * scale)
    X0 = basis_null(P) if X0 is None else X0
    c0, _ = chi2_fit(X0, y, w)
    d = np.empty(len(nu))
    for j, v in enumerate(nu):
        c1, _ = chi2_fit(np.hstack([X0, fourier(t, v, nh)]), y, w)
        d[j] = c0 - c1
    return d, c0, len(y) - X0.shape[1]


def seg_trends(P, scale):
    """Within-segment linear trend: |beta| T_seg and its significance, per segment (section 6 lower limits)."""
    out = {}
    for sg, g in P.groupby("seg"):
        if len(g) < 6:
            continue
        t = g.t_h.to_numpy() - g.t_h.mean()
        X = np.vstack([np.ones_like(t), t]).T
        w = 1 / (g.e.to_numpy() * scale)
        Xw = X * w[:, None]
        beta, *_ = np.linalg.lstsq(Xw, g.y.to_numpy() * w, rcond=None)
        cov = np.linalg.inv(Xw.T @ Xw)
        T = float(t.max() - t.min())
        out[sg] = {"dm_trend": float(abs(beta[1]) * T), "z": float(abs(beta[1]) / np.sqrt(cov[1, 1]))}
    return out


def classify(r):
    """Section 6."""
    fap_ok = r.get("FAP", 1) <= 1e-3
    v_r4 = r["FAP_r4_local"] <= 1e-2
    v_pix = not (r["pixphase_p"] < 0.01 and r["FAP_after_pixphase"] > 1e-2)
    v_null = r["n_null_same_freq"] < 5
    v_jit = not (np.nanmax([abs(r.get("corr_jitter_major", 0) or 0), abs(r.get("corr_sky", 0) or 0)]) > 0.5
                 and r["FAP_after_jitter_sky"] > 1e-2)
    v_hub = r["huber_ok"]
    v_loo = not (r.get("FAP_drop_worst_epoch", 0) > 1e-2)
    all5 = fap_ok and v_r4 and v_pix and v_null and v_jit and v_hub and v_loo
    ambiguous = r["P_or_halfP"] or r.get("peaks_ambiguous", False) or len(r["alias_peaks_h"]) > 0
    if all5 and r["cycles_total"] >= 2 and r["n_seg_sig"] >= 2 and not ambiguous and not r.get("P_rot_exceeds_Tmax"):
        U = "3"
    elif all5 and r["cycles_in_best_segment"] >= 1 and r["n_seg_sig"] >= 1:
        U = "2"
    elif fap_ok and v_r4 and v_pix and v_null and v_loo:
        U = "1"
    else:
        U = None
    return U, {"v_r4": v_r4, "v_pixphase": v_pix, "v_nullfreq": v_null, "v_jitter_sky": v_jit, "v_huber": v_hub,
               "v_drop_worst_epoch": v_loo}


EMP = {"null_raw": None}   # sorted parametric FAPs of the pooled null maxima, set with --empirical-fap


def fap_K(x, K):
    q = stats.chi2.sf(x, 4)
    p = -np.expm1(K * np.log1p(-q)) if q < 1 else 1.0
    # empirical recalibration (deviation 2026-12-11, chosen by the user after the section 5.1 check failed, logged):
    # every FAP is replaced by its rank among the pooled null maxima, (1 + #{null raw FAP <= p}) / (N + 1), so that
    # every cut (1e-3 global, 1e-2 local and veto) holds its nominal rate on the nulls
    ref = EMP["null_raw"]
    if ref is not None:
        p = (np.searchsorted(ref, p, side="right") + 1) / (len(ref) + 1)
    return p


def fit_kappa(nulls):
    """nulls: list of (dchi2_max, T_tot, dnu). ML fit of kappa for the max-of-K chi2_4 model."""
    x = np.array([n[0] for n in nulls])
    TD = np.array([n[1] * n[2] for n in nulls])

    def nll(lk):
        K = np.exp(lk) * TD
        q = stats.chi2.sf(x, 4)
        # density of the maximum: K (1-F)^(K-1) f
        f = stats.chi2.pdf(x, 4)
        return -np.sum(np.log(K) + (K - 1) * np.log1p(-np.clip(q, 0, 1 - 1e-15)) + np.log(np.clip(f, 1e-300, None)))

    r = optimize.minimize_scalar(nll, bounds=(-5, 5), method="bounded")
    return float(np.exp(r.x))


def window_gain(f):
    """Amplitude transfer of the in-exposure time weighting at frequency f (cycles/h). L2 slopes weight light at
    time tau by tau (T - tau) (parabolic window), whose transfer function is 3 (sin u - u cos u) / u^3, u = pi f T."""
    u = np.pi * f * EXPT_H
    return 1.0 if u < 1e-6 else float(3 * (np.sin(u) - u * np.cos(u)) / u ** 3)


def amplitude_mag(beta_f, nu, nh=2):
    t = np.linspace(0, 1 / nu, 400)
    a = beta_f.reshape(nh, 2)
    sm = [1.0 / max(window_gain(k * nu), 0.2) for k in range(1, nh + 1)]   # exposure smearing correction
    curve = 1 + sum(sm[k - 1] * (a[k - 1, 0] * np.cos(2 * np.pi * k * nu * t) + a[k - 1, 1] * np.sin(2 * np.pi * k * nu * t))
                    for k in range(1, nh + 1))
    if curve.min() <= 0:
        return np.nan
    return float(2.5 * np.log10(curve.max() / curve.min()))


def analyse(P, scale, kappa=None, nulls_peaks=None):
    nu, Tmax, Ttot = grid(P)
    d, c0, dof = periodogram(P, nu, scale)
    j = int(np.argmax(d))
    out = {"n": int(len(P)), "n_seg": int(P.seg.nunique()), "Tmax_h": Tmax, "Ttot_h": Ttot, "dnu": float(nu[-1] - nu[0]),
           "chi2nu_null": c0 / max(dof, 1), "dchi2_max": float(d[j]), "nu_best": float(nu[j]), "P_best_h": float(1 / nu[j])}
    if kappa is not None:
        out["FAP"] = fap_K(d[j], kappa * Ttot * out["dnu"])
    out["_d"] = d
    out["_nu"] = nu
    return out


def fast_claim(r):
    """Section 7 fast rotator: U >= 2, P_rot < 2.2 h and amplitude >= 0.1 mag; when one versus two peaks is
    undecided, the longer reading (2 P_best) must be fast too."""
    longest = 2 * r["P_best_h"] if r.get("peaks_ambiguous") else r["P_rot_h"]
    return bool(r["label"] in ("U=2", "U=3") and r["P_rot_h"] < 2.2 and longest < 2.2 and r["amp_mag"] >= 0.1)


def full_analysis(P, Araw, o, kappa, nboot):
    """Sections 4-6 for one light curve (object or injection). P: prepared rows; Araw: raw rows (for r = 4)."""
    scale = 1.0
    r = analyse(P, scale, kappa)
    nu0, Ttot = r["nu_best"], r["Ttot_h"]
    # refine the grid peak to the continuous least-squares optimum (grid step 1/(10 T_tot))
    t, y, w = P.t_h.to_numpy(), P.y.to_numpy(), 1 / P.e.to_numpy()
    X0 = basis_null(P)
    _, beta0 = chi2_fit(np.hstack([X0, fourier(t, nu0)]), y, w)

    def lsq(p):
        return (np.hstack([X0, fourier(t, p[0])]) @ p[1:] - y) * w
    ls = optimize.least_squares(lsq, np.r_[nu0, beta0])
    if abs(ls.x[0] - nu0) < 1 / (10 * Ttot):
        nu0 = float(ls.x[0])
    r["nu_best"], r["P_best_h"] = nu0, 1 / nu0
    # best-fit model, amplitude
    t, y, w = P.t_h.to_numpy(), P.y.to_numpy(), 1 / (P.e.to_numpy() * scale)
    X0 = basis_null(P)
    _, beta = chi2_fit(np.hstack([X0, fourier(t, nu0)]), y, w)
    r["amp_mag"] = amplitude_mag(beta[X0.shape[1]:], nu0)
    rr = (np.hstack([X0, fourier(t, nu0)]) @ beta - y)
    r["excess_frac_scatter"] = float(np.sqrt(max(0.0, np.mean(rr ** 2) - np.mean((P.e.to_numpy() * scale) ** 2))))
    r["chi2nu_full"] = float(np.sum(((np.hstack([X0, fourier(t, nu0)]) @ beta - y) * w) ** 2) / max(1, len(y) - X0.shape[1] - 4))
    # bootstrap of the period (residuals resampled within segments), local window
    loc = np.linspace(nu0 - 3 / Ttot, nu0 + 3 / Ttot, 121)
    loc = loc[loc > 0]
    fit = np.hstack([X0, fourier(t, nu0)]) @ beta
    resid = y - fit
    bs = []
    # moving-block bootstrap (blocks of 6 consecutive epochs, ~30 min) within each segment: keeps the
    # correlated misfit of bright objects (deviation 2026-12-11 from iid resampling, logged)
    segidx = [np.where((P.seg == s).to_numpy())[0] for s in P.seg.unique()]
    for _ in range(nboot):
        yb = fit.copy()
        for ix in segidx:
            n = len(ix)
            bl = min(6, n)
            starts = RNG.integers(0, n - bl + 1, int(np.ceil(n / bl)))
            take = np.concatenate([np.arange(s0, s0 + bl) for s0 in starts])[:n]
            yb[ix] += resid[ix][take]
        Pb = P.assign(y=yb)
        db, _, _ = periodogram(Pb, loc, scale, X0=X0)
        jb = int(np.argmax(db))
        if 0 < jb < len(loc) - 1:          # parabolic interpolation between grid points
            den = db[jb - 1] - 2 * db[jb] + db[jb + 1]
            off = 0.5 * (db[jb - 1] - db[jb + 1]) / den if den < 0 else 0.0
            bs.append(loc[jb] + off * (loc[1] - loc[0]))
        else:
            bs.append(loc[jb])
    r["sig_nu"] = float(max(np.std(bs), 0.1 * (loc[1] - loc[0])))
    r["sig_P_h"] = float(r["sig_nu"] / nu0 ** 2)
    # single-segment significance at nu0 +- 3 sigma
    segsig = {}
    for s, g in P.groupby("seg"):
        if len(g) < 10:
            continue
        win = np.linspace(max(nu0 - 3 * r["sig_nu"], 1e-3), nu0 + 3 * r["sig_nu"], 15)
        ds, _, _ = periodogram(g, win, scale)
        Kl = max(1.0, (kappa or 1.0) * (g.t_h.max() - g.t_h.min()) * (win[-1] - win[0]))
        segsig[s] = {"dchi2": float(ds.max()), "FAP_local": fap_K(ds.max(), Kl), "span_h": float(g.t_h.max() - g.t_h.min())}
    r["segments"] = segsig
    r["n_seg_sig"] = int(sum(v["FAP_local"] <= 1e-2 for v in segsig.values()))
    r["cycles_in_best_segment"] = float(max([v["span_h"] for v in segsig.values()] or [0]) * nu0)
    r["cycles_total"] = float(Ttot * nu0)
    # 5.3.1: r = 4 aperture
    P4 = prep(Araw, ap=4)
    win = np.linspace(max(nu0 - 3 * r["sig_nu"], 1e-3), nu0 + 3 * r["sig_nu"], 15)
    d4, _, _ = periodogram(P4, win, scale)
    r["FAP_r4_local"] = fap_K(d4.max(), max(1.0, (kappa or 1.0) * Ttot * (win[-1] - win[0])))
    # 5.3.2: sub-pixel phase regression
    ph = np.vstack([f(2 * np.pi * (P[c].to_numpy() % 1)) for c in ("xmid", "ymid") for f in (np.cos, np.sin)]).T
    c0, _ = chi2_fit(X0, y, w)
    cph, _ = chi2_fit(np.hstack([X0, ph]), y, w)
    Fp = ((c0 - cph) / 4) / (cph / max(1, len(y) - X0.shape[1] - 4))
    r["pixphase_p"] = float(stats.f.sf(Fp, 4, max(1, len(y) - X0.shape[1] - 4)))
    cph_f, _ = chi2_fit(np.hstack([X0, ph, fourier(t, nu0)]), y, w)
    r["dchi2_after_pixphase"] = float(cph - cph_f)
    r["FAP_after_pixphase"] = fap_K(r["dchi2_after_pixphase"], (kappa or 1.0) * Ttot * r["dnu"])
    # 5.3.4: jitter and background
    for c in ("jitter_major", "sky"):
        v = P[c].to_numpy()
        ok = np.isfinite(v)
        r[f"corr_{c}"] = float(np.corrcoef(resid[ok], v[ok])[0, 1]) if ok.sum() > 10 and np.std(v[ok]) > 0 else np.nan
    reg = np.vstack([np.nan_to_num(P[c].to_numpy() - np.nanmean(P[c])) for c in ("jitter_major", "sky")]).T
    cj, _ = chi2_fit(np.hstack([X0, reg]), y, w)
    cjf, _ = chi2_fit(np.hstack([X0, reg, fourier(t, nu0)]), y, w)
    r["FAP_after_jitter_sky"] = fap_K(cj - cjf, (kappa or 1.0) * Ttot * r["dnu"])
    # 5.3.3: null trails peaking at the same frequency
    r["n_null_same_freq"] = int(sum(abs(n["nu_best"] - nu0) < 1 / Ttot for n in o["nulls"]))
    # 5.3.5: Huber robustness
    def hub(p):
        return (np.hstack([X0, fourier(t, p[0])]) @ p[1:] - y) * w
    # Huber scale follows the actual residual scatter (deviation 2026-12-11, logged): with a fixed scale of 2
    # error bars every point of a bright, imperfectly modelled light curve is an "outlier"
    h = optimize.least_squares(hub, np.r_[nu0, beta], loss="huber", f_scale=2.0 * np.sqrt(max(1.0, r["chi2nu_full"])))
    nu_ls = optimize.least_squares(hub, np.r_[nu0, beta]).x[0]
    r["nu_huber"] = float(h.x[0])
    r["huber_ok"] = bool(abs(h.x[0] - nu_ls) < 3 * max(r["sig_nu"], 1e-6))
    # 4.4 (deviation 2026-12-11, logged): double-peaked convention (Harris et al. 2014). Two harmonics at nu0 fit
    # either harmonics 1-2 or 2-4 of the rotation, so nu0 can be the rotation frequency or twice it. The rotation
    # frequency is taken as half the frequency of the dominant harmonic: if harmonic 1 at nu0 outweighs harmonic 2,
    # the light curve is single-peaked at P_best and the rotation period is 2 P_best.
    nb = X0.shape[1]
    A1 = float(np.hypot(*beta[nb:nb + 2])) / max(window_gain(nu0), 0.2)        # corrected for exposure smearing
    A2 = float(np.hypot(*beta[nb + 2:nb + 4])) / max(window_gain(2 * nu0), 0.2)
    r["harm_amp_1"], r["harm_amp_2"] = A1, A2
    r["single_peaked"] = bool(A1 > A2)
    # dchi2 thresholds are inflated by the fit's own chi2_nu (deviation 2026-12-11, logged): bright objects are
    # not fitted to the noise, so a fixed dchi2 < 9 would be too easy to pass
    infl = max(1.0, r["chi2nu_full"])
    r["dchi2_inflation"] = infl
    # margin of the one-peak / two-peak decision: D = A1 - A2 (smear-corrected) and its 1-sigma error
    Xf = np.hstack([X0, fourier(t, nu0)]) * w[:, None]
    C = np.linalg.pinv(Xf.T @ Xf)[nb:nb + 4, nb:nb + 4] * infl
    c1, s1, c2, s2 = beta[nb:nb + 4]
    g1, g2 = max(window_gain(nu0), 0.2), max(window_gain(2 * nu0), 0.2)
    grad = np.array([c1, s1, 0, 0]) / max(np.hypot(c1, s1), 1e-12) / g1 - np.array([0, 0, c2, s2]) / max(np.hypot(c2, s2), 1e-12) / g2
    r["peak_margin_sigma"] = float(abs(A1 - A2) / max(np.sqrt(grad @ C @ grad), 1e-12))
    r["peaks_ambiguous"] = bool(r["peak_margin_sigma"] < 3)
    nr = nu0 / 2 if r["single_peaked"] else nu0
    r["nu_rot"], r["P_rot_h"] = float(nr), float(1 / nr)
    r["sig_P_rot_h"] = float(r["sig_nu"] * (nr / nu0) / nr ** 2)
    r["cycles_total"] = float(Ttot * nr)
    r["cycles_in_best_segment"] = float(max([v["span_h"] for v in segsig.values()] or [0]) * nr)
    r["P_rot_exceeds_Tmax"] = bool(r["P_rot_h"] > r["Tmax_h"])
    # P or P/2 at the rotation frequency: is the difference between the two halves of the rotation detected?
    d2r, _, _ = periodogram(P, np.array([nr]), scale, nh=2)
    d1, _, _ = periodogram(P, np.array([2 * nr]), scale, nh=1)
    r["dchi2_rot_vs_half"] = float(d2r[0] - d1[0])
    r["P_or_halfP"] = bool(r["dchi2_rot_vs_half"] < 9 * infl)
    # leave-one-epoch-out (deviation 2026-12-11, logged): drop the epoch most deviant from the null model; a
    # detection that one epoch makes is vetoed (all 8 null exceedances at FAP 1e-3 in R1 were of this kind)
    X0n = basis_null(P)
    yv, wv = P.y.to_numpy(), 1 / P.e.to_numpy()
    _, b0 = chi2_fit(X0n, yv, wv)
    keep = np.ones(len(P), bool)
    keep[int(np.argmax(np.abs((X0n @ b0 - yv) * wv)))] = False
    r["FAP_drop_worst_epoch"] = float(analyse(P[keep], scale, kappa)["FAP"]) if kappa is not None else np.nan
    dd, nuu = r["_d"], r["_nu"]
    peaks = [(nuu[i], dd[i]) for i in range(1, len(dd) - 1) if dd[i] >= dd[i - 1] and dd[i] >= dd[i + 1]
             and abs(nuu[i] - nu0) > 1.5 / Ttot and r["dchi2_max"] - dd[i] < 9 * infl]
    r["alias_peaks_h"] = [float(1 / v) for v, _ in peaks]
    U, vet = classify(r)
    r["U"], r["vetoes_passed"] = U, vet
    tr = seg_trends(P, scale)
    r["trends"] = tr
    # lower limit (deviation 2026-12-11, logged): significance threshold from the POOLED null trails of all objects
    # (z, which is comparable across brightness), not the 99.9th percentile of the object's own ~90 values, which
    # is about their maximum; and a 0.02 mag floor above any geometric (distance, phase) change within a block
    lim = [v["dm_trend"] for v in tr.values() if v["z"] > max(3.0, o["trend_z_thr"]) and v["dm_trend"] >= 0.02]
    r["label"] = (f"U={U}" if U else ("lower limit" if lim else "flat"))
    r["lower_limit_dm"] = float(max(lim)) if lim else None
    return r


def main():
    pdir, out, jit, kexp = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]
    global FLOOR
    if "--floor" in sys.argv:
        FLOOR = float(sys.argv[sys.argv.index("--floor") + 1])
    only = sys.argv[5].split(",") if len(sys.argv) > 5 and not sys.argv[5].startswith("--") and sys.argv[5] != "all" else None
    out.mkdir(parents=True, exist_ok=True)
    E = pd.read_csv(kexp)
    J = pd.read_csv(jit)
    J = J[J.jitter_major > 0].groupby(["visit", "exp"]).jitter_major.median().reset_index()
    E = E.merge(J, on=["visit", "exp"], how="left")[["iexp", "jitter_major"]]
    files = sorted(pdir.glob("phot_*.parquet"))
    if only:
        files = [f for f in files if f.stem.split("_")[1] in only]
    objs = {}
    nulls = []
    for f in files:
        A = pd.read_parquet(f).merge(E, on="iexp", how="left")
        oid = f.stem.split("_")[1]
        N = A[A.kind == "null"]
        sc = []
        SCALE["cur"] = 1.0
        for k, g in N.groupby("trail_id"):
            Pk = prep(g)
            if len(Pk) < 20:
                continue
            X0 = basis_null(Pk)
            c0, _ = chi2_fit(X0, Pk.y.to_numpy(), 1 / Pk.e_stat.to_numpy())
            sc.append(c0 / max(1, len(Pk) - X0.shape[1]))
        scale = float(np.sqrt(np.median(sc))) if sc else 1.0
        SCALE["cur"] = scale      # applied inside prep(); the floor is added after scaling
        print(oid, "null chi2nu (null model): median %.3f, 16-84%% %.3f-%.3f, n %d" % (np.median(sc), *np.percentile(sc, [16, 84]), len(sc)) if sc else "")
        res_n = []
        null_tr = []
        for k, g in N.groupby("trail_id"):
            Pk = prep(g, floor=False)
            if len(Pk) < 20:
                continue
            null_tr += [v["z"] for v in seg_trends(Pk, 1.0).values()]
            r = analyse(Pk, 1.0)
            res_n.append(r)
            nulls.append((r["dchi2_max"], r["Ttot_h"], r["dnu"], oid, int(k), r["nu_best"]))
        objs[oid] = {"A": A, "scale": scale, "nulls": res_n, "null_trend_z": null_tr}
    pool = np.concatenate([o["null_trend_z"] for o in objs.values()]) if objs else np.array([])
    z_thr_all = float(np.percentile(pool, 99.9)) if len(pool) else np.inf
    for o in objs.values():
        o["trend_z_thr"] = z_thr_all
    print("pooled null trend z: n %d, 99.9%% %.2f" % (len(pool), z_thr_all))
    kappa = fit_kappa(nulls) if len(nulls) >= 20 else None
    if "--empirical-fap" in sys.argv and kappa is not None:
        raw = np.sort([fap_K(x, kappa * T * dn) for x, T, dn, *_ in nulls])
        print("parametric null FAP <= 1e-3: %d of %d" % (int(np.sum(raw <= 1e-3)), len(raw)))
        EMP["null_raw"] = raw
    rows = []
    for oid, o in objs.items():
        A, err_scale = o["A"], o["scale"]
        SCALE["cur"] = err_scale     # prep() applies it; everything below uses scale = 1
        scale = 1.0
        P = prep(A[A.kind == "object"])
        if len(P) < 20:
            rows.append({"oid": oid, "status": "too few usable epochs", "n": int(len(P))})
            continue
        r = full_analysis(P, A[A.kind == "object"], o, kappa, NBOOT)
        rows.append({"oid": oid, "scale": err_scale, "floor": FLOOR, **{k: v for k, v in r.items() if not k.startswith("_")}})
        np.savez(out / f"pgram_{oid}.npz", nu=r["_nu"], dchi2=r["_d"])
    # null trails through the full classification: U >= 2 labels here are false positives
    null_rows = []
    for oid, o in objs.items():
        SCALE["cur"] = o["scale"]
        others = [z for k2, o2 in objs.items() if k2 != oid for z in o2["null_trend_z"]]
        o = {**o, "trend_z_thr": float(np.percentile(others, 99.9)) if others else z_thr_all}
        N = o["A"][o["A"].kind == "null"]
        for k, g in N.groupby("trail_id"):
            Pk = prep(g, floor=False)
            if len(Pk) < 20:
                continue
            r = full_analysis(Pk, g, o, kappa, 200)
            X0 = basis_null(Pk)
            yv, wv = Pk.y.to_numpy(), 1 / Pk.e.to_numpy()
            _, b0 = chi2_fit(X0, yv, wv)
            z = (X0 @ b0 - yv) * wv
            iw = int(np.argmax(np.abs(z)))
            keep = np.ones(len(Pk), bool)
            keep[iw] = False
            r_loo = analyse(Pk[keep], 1.0, kappa)
            null_rows.append({"oid": oid, "trail_id": int(k), "label": r["label"], "FAP": r["FAP"], "P_rot_h": r["P_rot_h"],
                              "FAP_drop_worst_epoch_fa": r["FAP_drop_worst_epoch"],
                              **{k: bool(v) for k, v in r["vetoes_passed"].items()},
                              "max_abs_pull": float(np.abs(z[iw])), "FAP_drop_worst_epoch": r_loo["FAP"]})
    pd.DataFrame(null_rows).to_csv(out / "null_labels.csv", index=False)
    # completeness: variable-trail injections (section 5.2), analysed with the host's error scale and kappa
    inj_rows = []
    for f in sorted(pdir.glob("inj_*.parquet")):
        host = f.stem.split("_")[1]
        if host not in objs or kappa is None:
            continue
        B = pd.read_parquet(f).merge(E, on="iexp", how="left")
        SCALE["cur"] = objs[host]["scale"]
        prm = pd.read_csv(sys.argv[sys.argv.index("--params") + 1]).set_index("inj_id") if "--params" in sys.argv else None
        done = set()
        for iid, g in B.groupby("inj_id"):
            Pk = prep(g)
            if len(Pk) < 20:
                continue
            done.add(int(iid))
            r = full_analysis(Pk, g, objs[host], kappa, 200)
            row = {"inj_id": int(iid), "host": host, "n": r["n"], "Tmax_h": r["Tmax_h"], "Ttot_h": r["Ttot_h"],
                   "FAP": r["FAP"], "P_best_h": r["P_best_h"], "label": r["label"], "n_seg_sig": r["n_seg_sig"],
                   "cycles_in_best_segment": r["cycles_in_best_segment"], "cycles_total": r["cycles_total"],
                   "P_or_halfP": r["P_or_halfP"], "n_alias": len(r["alias_peaks_h"]), "amp_fit": r["amp_mag"],
                   "single_peaked": r["single_peaked"], "P_rot_h": r["P_rot_h"], "dchi2_rot_vs_half": r["dchi2_rot_vs_half"],
                   "peaks_ambiguous": r["peaks_ambiguous"], "peak_margin_sigma": r["peak_margin_sigma"],
                   "fast_claim": fast_claim(r),
                   **{k: bool(v) for k, v in r["vetoes_passed"].items()}}
            if prm is not None:
                q = prm.loc[iid]
                row.update({"P_true_h": q.P_h, "amp_true": q.amp_mag, "mag_true": q.mag_ab})
                nt, nb, tol = 1 / q.P_h, 1 / r["P_rot_h"], 1 / (4 * r["Ttot_h"])
                row["match"] = ("exact" if abs(nb - nt) <= tol else "half_period" if abs(nb - 2 * nt) <= tol
                                else "double_period" if abs(nb - nt / 2) <= tol else "other")
                # recovered: the quoted rotation period is the true one (a factor-2 error is a failure)
                row["recovered"] = bool(r["label"] in ("U=2", "U=3") and row["match"] == "exact")
                row["recovered_U3"] = bool(r["label"] == "U=3" and row["match"] == "exact")
            inj_rows.append(row)
        # injections without a usable light curve are failures (epsilon counts every injection, as N_sel counts
        # every selected object whether or not it has a period)
        if prm is not None:
            for iid, q in prm[prm.host == host].iterrows():
                if int(iid) not in done:
                    inj_rows.append({"inj_id": int(iid), "host": host, "label": "too few epochs", "match": "none",
                                     "P_true_h": q.P_h, "amp_true": q.amp_mag, "mag_true": q.mag_ab,
                                     "recovered": False, "recovered_U3": False, "fast_claim": False})
    if inj_rows:
        pd.DataFrame(inj_rows).to_csv(out / "injections_recovery.csv", index=False)
        print("injections analysed:", len(inj_rows))
    res = {"kappa": kappa, "n_null": len(nulls),
           "null_exceed_1e-3": int(sum(fap_K(x, kappa * T * dn) <= 1e-3 for x, T, dn, *_ in nulls)) if kappa else None,
           "objects": rows}
    pd.DataFrame(nulls, columns=["dchi2_max", "Ttot_h", "dnu", "oid", "trail_id", "nu_best"]).to_csv(out / "null_maxima.csv", index=False)
    json.dump(res, open(out / "periods.json", "w"), indent=1, default=float)
    print(json.dumps({"kappa": kappa, "n_null": len(nulls), "null_exceed_1e-3": res["null_exceed_1e-3"]}))
    for r in rows:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k not in ("segments", "alias_peaks_h")})


if __name__ == "__main__":
    main()

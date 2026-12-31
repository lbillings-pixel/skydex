"""Class rules of amendment A2: cloud outline, infrared excess (Spitzer, WISE), regular period, long change in WISE.
Every rule is a function of plain columns; thresholds are read from RULES_A2.json.
usage: classes.py test <RULES_A2.json> <data dir> <class test dir>     (listed young stars against ordinary field stars; no Roman value is read)"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
C0 = np.cos(np.radians(44.3))
xy = lambda a, d: np.c_[np.asarray(a, float) * C0 * 3600, np.asarray(d, float) * 3600]


def in_cloud(ra, dec, young, A):
    """at least n listed young stars (not counting the source itself, 1 arcsec) within the radius"""
    T = cKDTree(xy(young.ra, young.dec)); P = xy(ra, dec); n = np.array([len(j) for j in T.query_ball_point(P, A["cloud"]["radius_arcmin"] * 60)]); own = np.array([len(j) for j in T.query_ball_point(P, 1.0)])
    return n - own >= A["cloud"]["min_young"]


def redden(j, h, k, m1, m2, A):
    """E(H-K) from foreground dust, as in Gutermuth et al. 2009 (A.2): with J from the T Tauri line, without J from H-K against [3.6]-[4.5]. Never negative."""
    r = A["reddening"]; jh_hk, hk_k36, hk_k45 = r["jh_over_hk"], r["hk_over_k36"], r["hk_over_k45"]; c = 1 / hk_k45 - 1 / hk_k36  # E([3.6]-[4.5]) / E(H-K)
    jh, hk, i12 = j - h, h - k, m1 - m2
    a = (jh - jh_hk * hk - .52) / (.58 - jh_hk); a = np.where(a > .14, a, hk - (jh - .6) / jh_hk)
    b = (1.33 * (c * hk - i12) - .133) / (1.33 * c - 1); i0 = (b - .133) / 1.33; b = np.where(i0 > .06, b, .2)
    return np.maximum(hk - np.where(np.isfinite(jh), a, b), 0), c


def spitzer_excess(j, h, k, ek, m1, e1, m2, e2, A):
    """K, [3.6], [4.5] excess of Gutermuth et al. 2009 (A.2), errors at least 0.03 mag; k may be the fainter-excess epoch"""
    e, c = redden(j, h, k, m1, m2, A); s1 = np.maximum(np.hypot(e1, e2), .03); s2 = np.maximum(np.hypot(ek, e1), .03); i12 = m1 - m2 - e * c - s1; k36 = k - m1 - e / A["reddening"]["hk_over_k36"] - s2
    return (i12 > .101) & (k36 > 0) & (k36 > -2.85714 * (i12 - .101) + .5) & (m1 < A["spitzer_max_36"])


def spitzer(d, n):
    """[3.6], [4.5] with errors for targets 0..n-1 from the raw replies: GLIMPSE360, else SEIP 3.8 arcsec aperture (not soft-saturated); nearest row"""
    o = pd.DataFrame(np.nan, index=range(n), columns=["m1", "e1", "m2", "e2"]); src = pd.Series("", index=range(n)); num = lambda c: pd.to_numeric(c, errors="coerce")
    for f, tag in (("g360", "GLIMPSE360"), ("seip", "SEIP")):
        r = pd.read_csv(Path(d) / f"{f}.csv"); T = pd.read_csv(Path(d) / "targets.csv"); r["d"] = np.hypot((r.ra - T.ra.values[r.tid]) * C0, r.dec - T.dec.values[r.tid])
        if f == "g360":
            q = pd.DataFrame(dict(tid=r.tid, d=r.d, m1=num(r.mag3_6), e1=num(r.d3_6m), m2=num(r.mag4_5), e2=num(r.d4_5m)))
        else:
            f1, f2 = num(r.i1_f_ap1).where(num(r.i1_softsatflag).fillna(0) == 0), num(r.i2_f_ap1).where(num(r.i2_softsatflag).fillna(0) == 0)
            q = pd.DataFrame(dict(tid=r.tid, d=r.d, m1=-2.5 * np.log10(f1.where(f1 > 0) / 280.9e6), e1=1.0857 * num(r.i1_df_ap1) / f1, m2=-2.5 * np.log10(f2.where(f2 > 0) / 179.7e6), e2=1.0857 * num(r.i2_df_ap1) / f2))
        q = q[np.isfinite(q.m1 + q.m2)].sort_values("d").drop_duplicates("tid").set_index("tid"); new = q.index[src[q.index] == ""]; o.loc[new] = q.loc[new, o.columns]; src[new] = tag
    return o, src


def wise_excess(j, h, k, w1, w2, A):
    """W1-W2 > 0.5 and dereddened K-W2 > limit ([4.5] law used for W2)"""
    e, _ = redden(j, h, k, w1, w2, A); return (w1 - w2 > A["wise"]["w1w2_min"]) & (k - w2 - e / A["reddening"]["hk_over_k45"] > A["wise"]["kw2_min"])


def period(t, m, e, A, lo=80., hi=1000., shuffles=None):
    """best sinusoid with a period of lo to hi days on top of a straight line; returns period, share of the scatter it removes, half amplitude, false-alarm share from shuffles"""
    t, m = np.asarray(t, float), np.asarray(m, float); w = 1 / np.maximum(np.asarray(e, float), A["period"]["min_err"]); f = np.arange(1 / hi, 1 / lo, .1 / max(np.ptp(t), 1)); x = (t - t.mean()) / max(np.ptp(t), 1)
    B = np.c_[np.ones(len(t)), x] * w[:, None]; q, _ = np.linalg.qr(B); S = []
    for g in f:
        D = np.c_[np.cos(2 * np.pi * g * t), np.sin(2 * np.pi * g * t)] * w[:, None]; D = D - q @ (q.T @ D); u, s, _ = np.linalg.svd(D, full_matrices=False); S.append(u[:, s > 1e-6 * s[0]] if s[0] > 0 else u[:, :0])

    def best(y):
        y = y * w; y = y - q @ (q.T @ y); tot = (y ** 2).sum(); r = np.array([((u.T @ y) ** 2).sum() for u in S]); return int(np.argmax(r)), r.max() / tot if tot > 0 else 0.

    i, p = best(m); rng = np.random.default_rng(7); fap = np.mean([best(rng.permutation(m))[1] >= p for _ in range(A["period"]["shuffles"] if shuffles is None else shuffles)]) if shuffles != 0 else np.nan
    D = np.c_[np.ones(len(t)), x, np.cos(2 * np.pi * f[i] * t), np.sin(2 * np.pi * f[i] * t)]; b = np.linalg.lstsq(D * w[:, None], m * w, rcond=None)[0]; return 1 / f[i], p, float(np.hypot(*b[2:])), float(fap)


def step_share(t, m, e, A, season=False):
    """share of the scatter (after a straight line) that one jump at the best date removes; season: together with an offset between the two half years (WISE scan directions)"""
    t, m = np.asarray(t, float), np.asarray(m, float); w = 1 / np.maximum(np.asarray(e, float), A["period"]["min_err"]); x = (t - t.mean()) / max(np.ptp(t), 1); q, _ = np.linalg.qr(np.c_[np.ones(len(t)), x] * w[:, None]); y = m * w; y = y - q @ (q.T @ y); tot = (y ** 2).sum(); first = 0.
    if season:
        h = (((t - t[0] + 91.3) % 365.25) < 182.6) * w; h = h - q @ (q.T @ h); n = (h ** 2).sum()
        if n > 1e-9:
            q = np.c_[q, h / np.sqrt(n)]; y = y - q @ (q.T @ y); first = tot - (y ** 2).sum()
    best = 0.
    for d in np.sort(t)[1:]:
        s = (t >= d) * w; s = s - q @ (q.T @ s); n = (s ** 2).sum(); best = max(best, (s @ y) ** 2 / n if n > 1e-9 else 0.)
    return (first + best) / tot if tot > 0 else 0.


def regular(t, m, e, A, season=False):
    """True when the light curve has a regular period in the giants' range by the rule of A2, and (A3) the sinusoid beats the best slow one (slow_days) and the best single jump by slow_margin:
    visits half a year apart cannot tell a slow change, or one jump in the gap of 2011 to 2013, from a period near 180 days. season (WISE only): the light of a blend is split differently in spring and autumn scans"""
    P = A["period"]
    if len(t) < P["min_points"]:
        return False, None
    r = period(t, m, e, A); slow = max(period(t, m, e, A, *P["slow_days"], shuffles=0)[1], step_share(t, m, e, A, season))
    return bool(r[1] >= P["share_min"] and r[2] >= P["half_amplitude_min"] and r[3] <= P["false_alarm_max"] and r[1] - slow >= P["slow_margin"]), (*r, slow)


def long_change(t, m, A, faint_min=-99.):
    """WISE visits: +1 / -1 if every visit of the last >= min_years (to the last visit) is brighter / fainter than the median of all earlier visits by wise_mag (at least 3 earlier); start date and size of the change.
    A3: the fainter of the two levels must be fainter than faint_min, because saturated stars jump by up to 1 mag between the visits of 2010 and those from 2013 on"""
    t, m = np.asarray(t, float), np.asarray(m, float); o = np.argsort(t); t, m = t[o], m[o]; E = A["long_change"]
    for sg in (1, -1):
        for i in range(E["min_before"], len(t)):
            if t[-1] - t[i] < E["min_years"] * 365.25:
                break
            b = np.median(m[:i]); d = sg * (b - m[i:])
            if np.median(d) >= E["wise_mag"] and np.mean(d >= E["wise_mag"]) >= E["share_of_visits"] and max(b, np.median(m[i:])) >= faint_min:
                return sg, t[i], float(np.median(b - m[i:]))
    return 0, None, None


if __name__ == "__main__" and sys.argv[1] == "test":
    A = json.load(open(sys.argv[2])); D, O = Path(sys.argv[3]), Path(sys.argv[4]); T = pd.read_csv(O / "targets.csv"); young = pd.read_parquet(D / "young.parquet"); T["yng"] = T.name.str[0] == "Y"; T["cloud"] = in_cloud(T.ra, T.dec, young, A)
    S, src = spitzer(O, len(T)); T = T.join(S.add_prefix("s_")); print(src.value_counts().to_dict())
    for f, tag in (("awise", "w"),):
        r = pd.read_csv(O / f"{f}.csv"); r["d"] = np.hypot((r.ra - T.ra.values[r.tid]) * C0, r.dec - T.dec.values[r.tid]); r = r.sort_values("d").drop_duplicates("tid").set_index("tid"); T = T.join(r.drop(columns=["ra", "dec"]).add_prefix(tag + "_"))
    n = lambda c: pd.to_numeric(T[c], errors="coerce").values.astype(float)
    j, h, k = n("j_m"), n("h_m"), n("k_m"); s = spitzer_excess(j, h, k, n("k_cmsig"), n("s_m1"), n("s_e1"), n("s_m2"), n("s_e2"), A); w = wise_excess(j, h, k, n("w_w1mpro"), n("w_w2mpro"), A) & T.w_cc_flags.astype(str).str.zfill(4).str[:2].eq("00").values & (n("w_nb") <= 1)
    hs, hw = np.isfinite(n("s_m1") + n("s_m2") + h + k), np.isfinite(n("w_w1mpro") + n("w_w2mpro") + h + k)
    e, _ = redden(j, h, k, n("s_m1"), n("s_m2"), A)
    for nm, q in (("listed young stars", T.yng.values), ("ordinary field stars", ~T.yng.values), ("field stars inside the outline", (~T.yng & T.cloud).values)):
        print(f"{nm}: {q.sum()}, inside the outline {T.cloud[q].mean():.3f}; Spitzer usable {(q & hs).sum()}, excess {s[q & hs].mean():.4f}; WISE usable {(q & hw).sum()}, excess {w[q & hw].mean():.4f}; median E(H-K) {np.nanmedian(e[q]):.2f}")


def wise_state(v, A):
    """rules on the WISE visits of one source (rows of wise.py): regular period in W1 or W2, long change in W1 or W2"""
    out = dict(visits=len(v), blend=bool(v.nb.max() > 1), period=None, regular=False, long=0, since=None, size=None, band="")
    for w in ("w1", "w2"):
        g = v[np.isfinite(v[w]) & np.isfinite(v["e" + w])].sort_values("mjd")
        if len(g) < A["long_change"]["min_before"] + 1:
            continue
        ok, r = regular(g.mjd, g[w], g["e" + w], A, season=True)
        if ok and not out["regular"]:
            out.update(regular=True, period=round(r[0], 1), share=round(r[1], 3), half=round(r[2], 3))
        sg, t0, d = long_change(g.mjd, g[w], A, A["long_change"]["faint_level_min"][w])
        if sg and not out["long"]:
            out.update(long=sg, since=round(t0, 1), size=round(d, 2), band=w)
    return out


if __name__ == "__main__" and sys.argv[1] == "wisetest":  # classes.py wisetest <RULES_A2.json> <visits.csv>
    A = json.load(open(sys.argv[2])); V = pd.read_csv(sys.argv[3]); r = pd.DataFrame([dict(name=n, **wise_state(g, A)) for n, g in V.groupby("name")]); r["set"] = r.name.str.split(" ").str[0].where(~r.name.str.match(r"F\d"), "FIELD")
    print(r.groupby("set").agg(n=("name", "size"), visits=("visits", "median"), blends=("blend", "sum"), regular=("regular", "sum"), longer=("long", lambda s: (s > 0).sum()), fainter=("long", lambda s: (s < 0).sum())).to_string()); print(r[(r.long != 0) | (r.regular & ~r.set.isin(["MIRA", "LPV"]))].drop(columns=["set"]).to_string())

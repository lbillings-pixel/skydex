"""Star leak and planted T dwarfs through the colour cuts (RULES2.json) and the frozen motion test. No candidate is listed or counted.
Published inputs: thick disc 12%, 900 pc, halo 0.51% (Juric+2008 Table 10, bias-corrected); velocity dispersions of thick disc (Soubiran+2003) and halo
(Chiba & Beers 2000) as quoted by Faherty+2009; M8 and M9 densities 2.34 and 1.58e-3 pc^-3 (Bardalez Gagliuffi+2019 Table 17) and M_J = 0.37 SpT + 4.29 (their eq. 1);
L and T densities Kirkpatrick+2021. Bardalez Gagliuffi+2019 have 5.4e-3 for L0-L5 where Kirkpatrick+2021 sum to 3.0e-3: the ratio enters the upper bound.
Assumed, not looked up: mean lags of 46 (thick disc) and 220 km/s (halo); H zero point 1.605 (measured, zpcol.json); J error in dim(); H completeness line in pop().
usage: leak.py <point phot.npz> <galaxy phot.npz> <lists.npz> <sigma2.json> <depth.json> <synth.json> <sanghi.csv> <out.json> [f106=0.1,scale=1.5]   (last: sensitivity run, colour error by band in mag and factor on the scatter)"""
import csv, json, sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
H = Path(__file__).resolve().parent; sys.path.insert(0, str(H))
from motion import ZP, xy
from motion2 import lag
R = json.load(open(H / "RULES2.json")); BD = ("f087", "f106", "f129", "f146", "f213"); BIN = R["bins_j_eso"]; rng = np.random.default_rng(1402)
pp, gp, lp, sp, dp, yp, sa, out = sys.argv[1:9]; SENS = {k: float(v) for k, v in (z.split("=") for z in sys.argv[9].split(","))} if len(sys.argv) > 9 else {}; S = json.load(open(sp)); D = json.load(open(dp)); L = dict(np.load(lp)); L["videoJ"] = L["videoJ"][np.isfinite(L["videoJ"]).all(1)]
T146, TV, T129 = cKDTree(L["f146"][:, :2]), cKDTree(L["video"]), cKDTree(L["f129"][:, :2]); mag = lambda f: 31.4 - 2.5 * np.log10(np.where(f > 0, f, np.nan)); sg = lambda b, m: np.maximum(np.interp(m, S[b]["m"], S[b]["s"]), .035)

def moved(A):
    """the frozen motion test (motion2.py, A2) for rows of the pairs table"""
    mJ, mH, mY = A[:, 4], A[:, 5], A[:, 6]; o = {"J": A[:, 8:10], "H": A[:, 10:12], "Y": A[:, 12:14]}; m = {"J": mJ, "H": mH, "Y": mY}; r = {b: np.hypot(*o[b].T) for b in o}; s = {b: sg(b, m[b]) for b in o}
    ok = np.isfinite(r["J"]) & np.isfinite(mJ) & (A[:, 15] == 0) & (mJ < 24.2) & (r["J"] >= 5 * s["J"]) & (r["J"] >= .30) & (A[:, 14] <= .06); any_ = np.zeros(len(A), bool)
    for b in ("H", "Y"):
        h = np.isfinite(r[b]) & np.isfinite(m[b]); any_ |= h; ok &= ~h | ((r[b] >= 3 * s[b]) & (np.hypot(*(np.nan_to_num(o[b]) - np.nan_to_num(o["J"])).T) <= 3 * np.hypot(s[b], s["J"])))
    ok &= any_; old = xy(A[:, 16], A[:, 17]); i = np.where(ok)[0]; ok[i] = empty(old[i] + o["J"][i], old[i]); return ok
def empty(new, old):
    q = np.ones(len(new), bool); r = np.hypot(*(new - old).T)
    for n in np.where(r > .45)[0]:
        q[n] = not any(np.hypot(*(L["f146"][z, :2] - new[n])) > .15 for z in T146.query_ball_point(old[n], .35)) and all(np.hypot(*(L["video"][z] - old[n])) < .3 for z in TV.query_ball_point(new[n], .5))
    return q

P = dict(np.load(pp)); G = dict(np.load(gp)); A = P["pairs"]; res = {}
M = {b: mag(P[b + "f"]) for b in BD}; mJv, mYv, mKv, mHv = A[:, 4] - ZP["J"], A[:, 6] - ZP["Y"], A[:, 7] - ZP["KS"], A[:, 5] - 1.605
# zero points: real bright M0-M3 stars picked with VIDEO colours against SpeX field stars with the same VIDEO colours
Y = json.load(open(yp)); vg = lambda r, a, b, za, zb: (r[a] - za) - (r[b] - zb); fld = [r for r in Y if not r["poor"] and all(r[k] is not None for k in ("F087", "F106", "F146", "F213", "Y", "J", "Ks"))]
box = [r for r in fld if .4 < vg(r, "Y", "J", .600, .916) < .6 and .7 < vg(r, "J", "Ks", .916, 1.827) < 1.]; bright = (mJv > 18.8) & (mJv < 20.3) & (abs(mYv - mJv - .5) < .1) & (abs(mJv - mKv - .85) < .15)
Z = {"f129": 0.}
for b in BD:
    if b == "f129": continue
    c = (M[b] - M["f129"])[bright]; Z[b] = float(np.nanmedian(c) - np.median([r[b.upper()] for r in box])); M[b] = M[b] - Z[b]
res["zero_point_shift"] = {b: round(v, 3) for b, v in Z.items()}; res["zero_point_stars"] = [int(bright.sum()), len(box)]
Mg = {b: mag(G[b + "f"]) - Z[b] for b in BD}; SIG = 1.0857
err = {b: SIG * P[b + "e"] / P[b + "f"] for b in BD}; fr = .02   # 0.02 mag floor added to catalogue errors in the 2 sigma rules
# measured scatter: half-differences of repeats by band and magnitude; catalogue error and missing-detection rate the same way
gd = np.arange(18, 27.6, .5); pool = {b: [] for b in BD}; med = {b: [] for b in BD}
for b in BD:
    for x in gd:
        k = np.isfinite(P[b + "hd"]) & (abs(M[b] - x) < .35) & (P[b + "pt"] > .4); pool[b].append(P[b + "hd"][k]); e = err[b][np.isfinite(M[b]) & (abs(M[b] - x) < .35)]; med[b].append(np.median(e) if len(e) > 20 else np.nan)
    med[b] = np.interp(gd, gd[np.isfinite(med[b])], np.array(med[b])[np.isfinite(med[b])])
    good = [i for i, q in enumerate(pool[b]) if len(q) >= 100]; last = max(good)
    for i in range(len(gd)):
        if i not in good: j = min(good, key=lambda z: abs(z - i)); pool[b][i] = pool[b][j] * max(1., med[b][i] / med[b][j])
res["scatter_vs_catalogue_error"] = {b: {f"{x:.1f}": [round(float(1.4826 * np.median(np.abs(q))), 3), round(float(np.percentile(np.abs(q), 99)), 3), round(float(e), 3)] for x, q, e in zip(gd, pool[b], med[b]) if 20 <= x <= 25} for b in BD}
ordn = np.isfinite(M["f106"]) & (M["f106"] - M["f129"] < .45); miss = {}
for b in ("f087", "f106", "f146", "f213"):
    k = ordn & (M["f129"] > 20) & (M["f129"] < 22) & np.isfinite(P[b + "lim"]) if b != "f106" else np.isfinite(M["f146"]) & (M["f129"] > 20) & (M["f129"] < 22) & np.isfinite(P["f106lim"]); miss[b] = float((~np.isfinite(M[b][k])).mean())
res["missing_though_bright"] = {b: round(v, 4) for b, v in miss.items()}
lim87 = float(np.nanmedian(31.4 - 2.5 * np.log10(3 * P["f087lim"]))) - Z["f087"]; res["f087_3sigma"] = round(lim87, 2)

def cuts(m, s, jh=None, sjh=None):
    """K1-K5 on dictionaries of magnitudes (nan = not detected) and errors"""
    t = lambda a, b: np.sqrt(s[a] ** 2 + s[b] ** 2 + fr ** 2); c1 = m["f129"] - m["f146"]; c2 = m["f106"] - m["f129"]; c4 = m["f129"] - m["f213"]
    k = (c1 < R["k1_f129_f146_max"]) & (c1 + 2 * t("f129", "f146") < R["k1_plus_2sigma_max"]) & (c2 > R["k2_f106_f129_min"]) & (c2 - 2 * t("f106", "f129") > R["k2_minus_2sigma_min"])
    k &= (s["f129"] < SIG / 8) & (s["f146"] < SIG / 8) & (s["f106"] < SIG / 5)
    k &= np.where(np.isfinite(m["f087"]), m["f087"] - m["f129"] > R["k3_f087_f129_min"], lim87 - m["f129"] > R["k3_f087_f129_min"]); k &= ~(np.isfinite(m["f213"]) & (s["f213"] < SIG / 3)) | (c4 < R["k4_f129_f213_max"])
    if jh is not None: k &= ~np.isfinite(jh) | (jh - 2 * sjh < R["k5_video_j_h_vega_minus_2sigma_max"])
    return k
def dim(F129, col, jh=None):
    """observed magnitudes of stars of true F129 and true colours col[b] = b - F129"""
    m, s = {}, {}; n = len(F129)
    for b in BD:
        t = F129 + (col[b] if b != "f129" else 0) + SENS.get(b, 0); i = np.clip(np.round((t - gd[0]) / .5).astype(int), 0, len(gd) - 1); r = np.empty(n)
        for q in np.unique(i): z = i == q; r[z] = rng.choice(pool[b][q], z.sum()) * rng.choice([-1, 1], z.sum())
        m[b] = t + r * SENS.get("scale", 1); s[b] = np.interp(m[b], gd, med[b]); u = rng.random(n) < miss.get(b, 0); lost = (s[b] > SIG / (3 if b == "f213" else 5)) | u; m[b] = np.where(lost, np.nan, m[b])
    j = F129 - .0; sj = .02 + .1 * 10 ** (.4 * (j - 23.6)); return m, s, sj * 1.6
covered = float((np.isfinite(P["f087lim"]) & np.isfinite(P["f106lim"]) & np.isfinite(P["f146lim"]))[np.isfinite(P["f129f"])].mean()); res["covered_in_all_needed_bands"] = round(covered, 3); res["sensitivity_run"] = SENS
redside = lambda m: (m["f106"] - m["f129"] >= .45) & (m["f129"] - m["f146"] > R["k1_plus_2sigma_max"])   # cannot pass K1: safe to count in the real data
jbin = lambda j: np.digitize(j, BIN) - 1
# --- a. ordinary stars of the field
mv = moved(A); res["check_red_star_passes"] = int((mv & (abs(mYv - mJv - .5) < .1) & (abs(mJv - mKv - .85) < .15) & (mJv > 20.5)).sum())
br = ordn & np.isfinite(M["f087"]) & np.isfinite(M["f146"]) & np.isfinite(M["f213"]) & (M["f129"] > 20) & (M["f129"] < 21.5); src = {"moving": br & mv, "all": br}; dJ = float(np.nanmedian(A[bright, 4] - M["f129"][bright])); res["J_eso_minus_F129_M_stars"] = round(dJ, 3)
res["a_ordinary"] = {}; tot = {"moving": np.zeros(4), "all": np.zeros(4)}; boot = {}; Nm = np.array([(ordn & mv & (jbin(A[:, 4]) == i)).sum() for i in range(4)]); Nt = np.array([(ordn & (A[:, 15] == 0) & (jbin(A[:, 4]) == i)).sum() for i in range(4)])
for kind, k in src.items():
    c = {b: (M[b] - M["f129"])[k] for b in BD}; jh = (mJv - mHv)[k]; pr = []; fp = []
    for i in range(4):
        n = 2000000; q = rng.integers(0, k.sum(), n); J = rng.uniform(BIN[i], BIN[i + 1], n); m, s, sj = dim(J - dJ, {b: c[b][q] for b in BD}); z = cuts(m, s, jh[q] + rng.normal(0, sj), sj)
        o_ = float((~(m["f106"] - m["f129"] >= .45)).mean())   # stars whose noise makes them redder than 0.45 are missing from the counted stars
        nt = int(k.sum()); fp.append(np.bincount(q[z], minlength=nt) / np.maximum(np.bincount(q, minlength=nt), 1) / o_); pr.append(z.mean() / o_)
    tot[kind] = np.array(pr) * Nm; w_ = rng.multinomial(nt, np.full(nt, 1 / nt), 2000) / nt; boot[kind] = (w_ @ np.array(fp).T) * rng.poisson(Nm, (2000, 4))   # templates resampled
    res["a_ordinary"][kind] = dict(templates=int(k.sum()), colour_pass_fraction=[float(f"{x:.2e}") for x in pr], stars=Nt.tolist(), stars_that_move=Nm.tolist(), leak=[round(float(x), 4) for x in tot[kind]])
leak_a = np.maximum(tot["moving"], tot["all"])
# --- population model for L, M9 and T dwarfs
gsrc = (H / "gate1.py").read_text().split("def total")[0]; av, sys.argv = sys.argv, ["", dp, "-"]; ns = {}; exec(gsrc, ns); sys.argv = av
SA = [r for r in csv.DictReader(open(sa, encoding="utf8")) if r["Age Category"] == "Field"]; f87 = lambda n: (lambda v: v if len(v) else [2.3])([r["F087"] for r in fld if abs(r["num"] - n) < 1.01]); vj = lambda n, b: float(np.median([r[b] for r in fld if abs(r["num"] - n) < 1.6]))
sdl = [r for r in Y if r["poor"] and r["num"] >= 10 and r["F087"] is not None]
# VIDEO J detection (J < 24.2, unblended or not) against Roman F129, and H or Y position against predicted magnitude
f129m = mag(L["f129"][:, 2]); inb = (L["f129"][:, 0] > -5300) & (L["f129"][:, 0] < 5300) & (L["f129"][:, 1] > -2300) & (L["f129"][:, 1] < 2300); idx = rng.choice(np.where(inb)[0], 150000); dd = cKDTree(L["videoJ"]).query(L["f129"][idx, :2])[0] < .5
cj = lambda m: np.interp(m, CX, CY); CX = np.arange(20, 24.6, .25); CY = np.array([dd[abs(f129m[idx] - x) < .125].mean() for x in CX]); CY = CY / CY[:8].max(); res["video_J_found"] = {f"{x:.2f}": round(float(y), 2) for x, y in zip(CX, CY)}
kY = float(np.nanmedian((A[:, 6] - M["f106"])[bright])); yx = np.arange(21, 26.1, .25); yy = np.array([np.isfinite(A[:, 12])[abs(M["f106"] + kY - x) < .125].mean() for x in yx]); res["video_Y_position"] = {f"{x:.1f}": round(float(y), 2) for x, y in zip(yx, yy)}
c146 = [float((A[:, 14] <= .06)[(abs(M["f129"] - x) < .4) & (A[:, 15] == 0)].mean()) for x in (21, 22, 23, 24)]; res["f146_agrees"] = [round(x, 3) for x in c146]
Gm = np.array([[-.0548755604, -.8734370902, -.4838350155], [.4941094279, -.4448296300, .7469822445], [-.8676661490, -.1980763734, .4559837762]]); a0, d0 = np.radians([35.5, -4.85]); E_ = Gm @ [-np.sin(a0), np.cos(a0), 0]; N_ = Gm @ [-np.sin(d0) * np.cos(a0), -np.sin(d0) * np.sin(a0), np.cos(d0)]
def pop(num, MJ, rms, rho, hz, vel, cols, n=60000, dmax=2500, h87=None):
    """expected number per J bin: [on the sky within J < 24.2, passing motion, passing both]; vel = (lag, sU, sV, sW) or None for the thin disc"""
    d = dmax * rng.random(n) ** (1 / 3); w = np.exp(-d * ns["sinb"] / hz) if hz else np.ones(n); w = w * rho * 1e-3 * ns["A_J"] * ns["SR"] / 3 * dmax ** 3 / n
    Jv = MJ + rms * rng.normal(size=n) + 5 * np.log10(d / 10); J = Jv + ZP["J"]; k = (J < 24.2) & (J > 18); d, w, Jv, J = d[k], w[k], Jv[k], J[k]; n = len(d)
    if n == 0: return np.zeros((4, 4))
    q = rng.integers(0, len(cols), n); col = {b: np.array([c[b] for c in cols])[q] for b in BD}; F = Jv + .916 - np.array([c["J"] for c in cols])[q]; Yb = Jv + .916 + np.array([c["Y"] - c["J"] for c in cols])[q] + .347; Hj = np.array([c["H"] - c["J"] for c in cols])[q]
    if vel is None: pm = rng.normal(0, ns["S1"], (n, 2))
    else: U = np.c_[rng.normal(0, vel[1], n), rng.normal(-vel[0], vel[2], n), rng.normal(0, vel[3], n)] - [11, 12, 7]; pm = np.c_[U @ E_, U @ N_]
    off = pm / 4.74 / d[:, None] * SENS.get("base", 15.4); ob = {b: off + rng.normal(size=(n, 2)) * sg(b, mm)[:, None] for b, mm in (("J", J), ("Y", Yb))}; hasY = rng.random(n) < np.interp(Yb, yx, yy)
    hb = Jv + .916 + Hj + .24; hasH = rng.random(n) < np.interp(hb, [23.2, 24.6], [1, 0]); ob["H"] = off + rng.normal(size=(n, 2)) * sg("H", hb)[:, None]; r = np.hypot(*ob["J"].T); t = (r >= 5 * sg("J", J)) & (r >= .30) & (r < 2.5) & (hasY | hasH)
    for b, h, mm in (("Y", hasY, Yb), ("H", hasH, hb)): t &= ~h | ((np.hypot(*ob[b].T) >= 3 * sg(b, mm)) & (np.hypot(*(ob[b] - ob["J"]).T) <= 3 * np.hypot(sg(b, mm), sg("J", J))))
    t &= rng.random(n) < cj(F); t &= rng.random(n) < np.interp(F, [21, 22, 23, 24], c146); i = np.where(t)[0]
    if len(i):    # random real place: blending with real Roman sources (10% flux, 1.5 arcsec) and rule e
        new = np.c_[rng.uniform(-5300, 5300, len(i)), rng.uniform(-2000, 2300, len(i))]; old = new - ob["J"][i]; fl = 10 ** (-.4 * (F[i] - 31.4)); g = np.array([not any(L["f129"][z, 2] > .1 * f for z in a_ + b_) for a_, b_, f in zip(T129.query_ball_point(new, 1.5), T129.query_ball_point(old, 1.5), fl)]); g[g] = empty(new[g], old[g]); t[i] = g
    m, s, sj = dim(F, col); jh = -Hj - .916 + 1.366; c = cuts(m, s, np.where(hasH, jh + rng.normal(0, sj), np.nan), sj); b_ = jbin(J); return np.array([[w[x & (b_ == i)].sum() for i in range(4)] for x in (np.ones(n, bool), t, t & c, t & redside(m))]) * np.array([1, 1, covered, covered])[:, None]
def templ(lo, hi):
    o = []
    for r in SA:
        t = float(r["Spectral Type"] or -1)
        if lo <= t < hi:
            g = lambda k: float(r["Roman_" + k] or "nan"); v = {b: g(b.upper()) - g("F129") for b in BD if b != "f087"}; v["f129"] = 0.; v["f087"] = float(rng.choice(f87(t))); v.update({b: vj(t, b) for b in ("J", "Y", "H")})
            if np.isfinite(list(v.values())).all(): o.append(v)
    return o
from_sp = lambda r: {**{b: r[b.upper()] for b in BD}, "J": r["J"], "Y": r["Y"], "H": r["H"]}
K21L = {0: .31, 1: .63, 2: .47, 3: .28, 4: .66, 5: .66, 6: .81, 7: .60, 8: .31, 9: .63}; b_ = {"L thin disc": np.zeros((4, 4)), "L thick disc": np.zeros((4, 4)), "M8 and M9 thin and thick": np.zeros((4, 4)), "metal-poor L, halo": np.zeros((4, 4))}
for t, rho in K21L.items():
    MJ = ns["poly"](ns["CJ"], t + .25); c = templ(10 + t, 11 + t); b_["L thin disc"] += pop(t, MJ, .6, rho, 290, None, c, 400000); b_["L thick disc"] += pop(t, MJ, .6, .12 * rho, 900, (46, 63, 39, 39), c, 200000)
    b_["metal-poor L, halo"] += pop(t, MJ, .6, .0051 * rho, None, (220, 141, 106, 94), [from_sp(r) for r in sdl], 300000)
for x, rho in ((8, 2.34), (9, 1.58)):
    c = templ(x, x + 1); MJ = .37 * (x + 10.25) + 4.29; b_["M8 and M9 thin and thick"] += pop(0, MJ, .35, rho, 290, None, c, 400000) + pop(0, MJ, .35, .12 * rho, 900, (46, 63, 39, 39), c, 200000)
res["b_model"] = {k: dict(in_field=v[0].round(1).tolist(), moving=v[1].round(2).tolist(), leak=v[2].round(4).tolist()) for k, v in b_.items()}; leak_b = sum(v[2] for v in b_.values())
res["check_red_side_movers"] = dict(real=[int((mv & redside(M) & (jbin(A[:, 4]) == i)).sum()) for i in range(4)], model=[round(float(x), 1) for x in sum(v[3] for v in b_.values())], model_by_group={k: v[3].round(1).tolist() for k, v in b_.items()})
T = {}
for t in range(10): c = templ(20 + t, 21 + t); T[t] = pop(10 + t, ns["poly"](ns["CJ"], 10 + t + .25), .6, ns["K21"][f"T{t}"][0], 290, None, c if len(c) > 3 else templ(28, 30), 400000, 1200)
res["T_planted"] = {f"T{t}": dict(in_field=round(float(v[0].sum()), 2), moving=round(float(v[1].sum()), 2), both=round(float(v[2].sum()), 2), survive=round(float(v[2].sum() / max(v[0].sum(), 1e-9)), 3), colour_only=round(float(v[2].sum() / max(v[1].sum(), 1e-9)), 3)) for t, v in T.items()}
T4 = sum(T[t][2] for t in range(4, 10)); T4f = sum(T[t][0] for t in range(4, 10)); T4m = sum(T[t][1] for t in range(4, 10)); early = sum(T[t][2] for t in range(4))
# compact galaxies: cannot be T dwarfs; how many pass the colour cuts, and both
Ag = G["pairs"]; eg = {b: SIG * G[b + "e"] / G[b + "f"] for b in BD}; cov = np.isfinite(G["f087lim"]) & np.isfinite(G["f106lim"]) & np.isfinite(G["f146lim"]); jhg = (Ag[:, 4] - ZP["J"]) - (Ag[:, 5] - 1.605); sjg = 1.6 * (.02 + .1 * 10 ** (.4 * (Ag[:, 4] - ZP["J"] + .916 - 23.6)))
cg = cuts(Mg, eg, jhg, sjg) & cov; mg = moved(Ag); gb = jbin(Ag[:, 4]); npt = np.array([((A[:, 15] == 0) & ~ordn & (jbin(A[:, 4]) == i)).sum() for i in range(4)]); ng, ncg, nmg = (np.array([(x & (gb == i)).sum() for i in range(4)]) for x in (np.ones(len(Ag), bool), cg, mg))
leak_g = npt * (ncg / np.maximum(ng, 1)) * (nmg / np.maximum(ng, 1)); res["galaxies"] = dict(compact_galaxies=ng.tolist(), pass_colour=ncg.tolist(), pass_motion=nmg.tolist(), pass_both=int((cg & mg).sum()), point_sources_not_ordinary=npt.tolist(), expected_false=[round(float(x), 4) for x in leak_g])
star = leak_a + leak_b; r3 = lambda v: [round(float(x), 3) for x in v] + [round(float(sum(v)), 3)]
res["SUMMARY"] = dict(bins_J_eso=BIN, T4plus_in_field=r3(T4f), T4plus_moving=r3(T4m), T4plus_expected=r3(T4), T0_T3_expected=r3(early), star_leak=r3(star), star_leak_ordinary=r3(leak_a), star_leak_L_M9_halo=r3(leak_b), galaxy_false=r3(leak_g), leak_fraction=[round(float(a / b), 4) for a, b in zip(list(star) + [star.sum()], list(T4) + [T4.sum()])])
# 95% upper bound of the leak fraction: field stars by bootstrap, L and M density x 1.8 (the two published censuses), T density down by 1.645 sigma (types independent)
relT = float(np.sqrt(sum((T[t][2].sum() * ns["K21"][f"T{t}"][1] / ns["K21"][f"T{t}"][0]) ** 2 for t in range(4, 10))) / T4.sum()); up = max(float(np.percentile(b.sum(1), 95)) for b in boot.values()) + 1.8 * float(leak_b.sum())
lo = T4.sum() * (1 - 1.645 * relT); LL = R["leak_limit"]; fb = star / np.maximum(T4, 1e-9); f_ = float(star.sum() / T4.sum())
res["LIMIT"] = dict(leak_total=round(float(star.sum()), 3), leak_95pct_upper=round(up, 3), T4plus_low=round(float(lo), 2), fraction=round(f_, 4), fraction_95pct_upper=round(up / lo, 4), worst_bin=round(float(fb.max()), 4),
    met=bool(star.sum() <= LL["total_objects"] and f_ <= LL["fraction_of_surviving_T4plus"] and up / lo <= LL["fraction_95pct_upper"] and fb.max() <= LL["fraction_any_bin"]))
json.dump(res, open(out, "w"), indent=1); [print(k, json.dumps(v)) for k, v in res.items()]

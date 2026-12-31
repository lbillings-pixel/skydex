"""Pre-registered selection of K changes, and the three gates. Prints counts only, unless 'open' is given (after the gates).
usage: select_k.py gate|open <RULES.json> <ukidss.parquet> <match dir> <2MASS dir> <young.parquet> <Lucas csv> <halo.json> <out dir>"""
import sys, json, glob
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

FAINT = 25.0
C0 = np.cos(np.radians(44.3))
xy = lambda a, d: np.c_[np.asarray(a, float) * C0 * 3600, np.asarray(d, float) * 3600]  # good to 3% over the field: used for radii only


def load(U, ufile, mdir):
    u = pd.read_parquet(ufile)
    for c, v in (("prim", 0), ("fs", 0)):
        if c not in u:
            u[c] = v
    m = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(str(Path(mdir) / "r01*.parquet")))], ignore_index=True)
    f = lambda z: np.where(z > 0, 31.4 - 2.5 * np.log10(np.maximum(z, 1e-9)), np.nan)
    m["s"] = np.where(m.f1 > 0, f(m.f1) - m.zp, FAINT); m["y"] = np.minimum(np.where(m.fsum > 0, f(m.fsum) - m.zp, FAINT), FAINT); m["bad"] = (m.f1 > 0) & ((~m.psf) | (m.gof > 1000))
    allbad = m.groupby("uid").bad.all(); g = m[~m.bad | m.uid.map(allbad)].groupby("uid"); r = pd.DataFrame(dict(n=g.size(), s=g.s.median(), y=g.y.median(), ds=g.s.max() - g.s.min(), dy=g.y.max() - g.y.min(), bad=allbad, ext=g.ext.mean(), w1=g.w1.median(), rra=g.rra.median(), rdec=g.rdec.median(), gof=g.gof.median(), nnear=g.nnear.max()))
    return u, m, u.join(r, how="inner")


def scatter(x, e, U):
    """sigma of sum - K for tier A stars by UKIDSS K, half-magnitude bins"""
    k = x[f"k{e}"]; ok = x[f"b{e}"].isin([0, *U["tierA_bits"]]) & (x.y < FAINT); b = np.arange(11.25, 19.3, .5); s = []
    for lo in b:
        z = (x.y - k)[ok & k.between(lo, lo + .5)]; s.append(1.4826 * np.median(np.abs(z - z.median())) if len(z) > 20 else np.nan)
    s = pd.Series(s).ffill().bfill().fillna(.2).values
    return lambda kk: np.interp(kk, b + .25, s)


def halo_mask(ra, dec, tm, halo):
    """True where the place is clear of every bright 2MASS star, for the frozen radii {K upper limit: arcsec}"""
    ok = np.ones(len(ra), bool); P = xy(ra, dec); lo = -10.0
    for hi, rad in halo:
        q = tm[(tm.k_m >= lo) & (tm.k_m < hi)]; lo = hi
        if len(q) and rad > 0:
            d, _ = cKDTree(xy(q.ra, q.dec)).query(P, distance_upper_bound=rad + 1); own = d < 1.0  # a star is not in its own halo
            ok &= ~((d < rad) & ~own)
    return ok


def change(x, e, sig, U, single=None, summ=None):
    """state of each source against epoch e: +1 brightened, -1 faded, 0 no change; and tier (A, B or '')"""
    k, b, err = x[f"k{e}"], x[f"b{e}"], x[f"e{e}"].fillna(.1); s = x.s if single is None else single; y = x.y if summ is None else summ
    tot = np.hypot(sig(k.clip(11.5, 19)), err); up = (s <= k - U["change_mag"]) & (s <= U["bright_side_max_k"]) & (s >= U["roman_bright_limit_k"]) & (k - s >= U["nsigma"] * tot)
    dn = (y >= k + U["change_mag"]) & k.between(U["ukidss_bright_limit_k"], U["bright_side_max_k"]) & (y - k >= U["nsigma"] * tot)
    st = np.where(up, 1, np.where(dn, -1, 0)); agree = np.where(up, x.ds, x.dy) <= U["exposure_agree_mag"]
    A = b.isin([0, *U["tierA_bits"]]); B = b.isin(U["tierB_bits"]); tier = np.where(~(A | B) | k.isna() | x.bad, "", np.where(A & (x.n >= 2) & agree, "A", "B"))
    return st, tier


def drop_disagreeing(x, st, tier, e, P=None):
    """a changed source is dropped if a tier A detection of the same star at the same epoch (within 0.5 arcsec) shows no change"""
    P = xy(x.ra, x.dec); st = st.copy(); q = np.flatnonzero((st != 0) & (tier != ""))
    if len(q):
        A = x[f"b{e}"].isin([0, 64]).values & x[f"k{e}"].notna().values; quiet = np.flatnonzero(A & (st == 0) & ((x.y - x[f"k{e}"]).abs() < .5).values)
        if len(quiet):
            d, _ = cKDTree(P[quiet]).query(P[q], distance_upper_bound=.5); st[q[d < .5]] = 0
    return st


def run(U, x, tm, halo, sig):
    """all sources with their state for both epochs"""
    x = x.copy(); x["clear"] = halo_mask(x.ra, x.dec, tm, halo)
    for e in (1, 2):
        st, tier = change(x, e, sig[e], U); st = drop_disagreeing(x, st, tier, e); x[f"st{e}"] = np.where((tier != "") & x.clear, st, 0); x[f"t{e}"] = tier
    return x


if __name__ == "__main__":
    mode = sys.argv[1]; U = json.load(open(sys.argv[2])); u, m, x = load(U, sys.argv[3], sys.argv[4])
    tm = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(sys.argv[5] + "/s*.csv"))], ignore_index=True); young = pd.read_parquet(sys.argv[6]); L = pd.read_csv(sys.argv[7]); hf = Path(sys.argv[8]); O = Path(sys.argv[9])
    sig = {e: scatter(x, e, U) for e in (1, 2)}; dy, _ = cKDTree(xy(young.ra, young.dec)).query(xy(x.ra, x.dec)); x["dyoung"] = dy
    if mode == "halo":  # radii from ordinary-looking stars far from listed young ones; counts only
        res = []; q = x[(x.dyoung > 60) & (x.b1.isin([0, 16, 64, 80]) & x.k1.between(12, 16.5) | x.b2.isin([0, 16, 64, 80]) & x.k2.between(12, 16.5))]; e1 = (q.y - q.k1).abs().ge(1) & q.k1.between(12, 16.5) & q.b1.isin([0, 16, 64, 80]); e2 = (q.y - q.k2).abs().ge(1) & q.k2.between(12, 16.5) & q.b2.isin([0, 16, 64, 80]); o = (e1 | e2).values
        P = xy(q.ra, q.dec); edges = [4, 5, 6, 7, 8, 9, 10, 11]; lo = -10.; far = np.ones(len(q), bool); D = {}
        for hi in edges:
            s = tm[(tm.k_m >= lo) & (tm.k_m < hi)]; lo = hi; d = cKDTree(xy(s.ra, s.dec)).query(P)[0] if len(s) else np.full(len(q), 1e9); D[hi] = np.where(d < 1, 1e9, d); far &= D[hi] > (150 if hi <= 8 else 40)
        base = o[far].mean(); print("stars", len(q), "far from all bright stars", far.sum(), "rate there %.2e" % base); rad = np.r_[0:40:4, 40:160:10]
        for hi in edges:
            r = 0
            for a, b in zip(rad[:-1], rad[1:]):
                s = (D[hi] >= a) & (D[hi] < b)
                if s.sum() >= 20 and o[s].mean() > max(3 * base, 2e-3) and o[s].sum() >= 3:
                    r = int(b)
            res.append((hi, r)); print("2MASS K <", hi, "radius", r, "stars inside", int((D[hi] < r).sum()), "changed", int(o[D[hi] < r].sum()))
        json.dump(res, open(hf, "w")); inside = np.zeros(len(q), bool)
        for hi, r in res:
            inside |= D[hi] < r
        print("left outside halos:", (~inside).sum(), "changed", o[~inside].sum()); sys.exit()
    halo = json.load(open(hf)); X = run(U, x, tm, halo, sig); X["prime"] = (X.prim == 0) | (X.prim == X.fs)
    pos = xy(X.ra, X.dec); ch = ((X.st1 != 0) | (X.st2 != 0)).values
    # G1
    T = cKDTree(pos); G1 = []
    for _, r in L[L.Type == "YSO"].iterrows():
        J = T.query_ball_point(xy([r._RAJ2000], [r._DEJ2000])[0], 1.0); s = X.iloc[J]
        val = bool(((s.t1 != "") | (s.t2 != "")).any()); both = s[(s.t1 != "") & (s.t2 != "")]; c12 = bool(((both.k1 - both.k2).abs() >= U["change_mag"]).any()); G1.append((r.UGPS, len(J), val, c12, bool(ch[J].any()), bool(s.clear.any())))
    G1 = pd.DataFrame(G1, columns=["name", "rows", "valid", "change12", "roman", "clear"]); g1 = min(G1.valid.sum(), G1.change12.sum())
    print("G1 known 15: valid", G1.valid.sum(), "| epoch 1 to 2 change found", G1.change12.sum(), "| also changed against Roman", G1.roman.sum(), "| clear of halos", G1.clear.sum(), "->", "PASS" if g1 >= U["gate"]["known_min"] else "FAIL"); print(G1.to_string())
    # G2
    od = U["ordinary"]; tot = 0; bad = 0; near = [0, 0]
    for e in (1, 2):
        k = X[f"k{e}"]; hk = X.h - k; q = (X[f"t{e}"] == "A") & X.clear & X.prime & k.between(*od["k"]) & (X.j - X.h < od["jh_max"]) & (hk < od["hk_max"]); o = q & (X.dyoung > od["min_sep_young_arcsec"]); n = q & (X.dyoung <= od["min_sep_young_arcsec"])
        print(f"G2 epoch {e}: ordinary {o.sum()} changed {(X[f'st{e}'][o] != 0).sum()} (up {(X[f'st{e}'][o] > 0).sum()}, down {(X[f'st{e}'][o] < 0).sum()}); within 60 arcsec of listed young stars {n.sum()} changed {(X[f'st{e}'][n] != 0).sum()}"); tot += o.sum(); bad += (X[f"st{e}"][o] != 0).sum()
    print("G2 rate %.2e of %d ->" % (bad / max(tot, 1), tot), "FAIL (too few stars)" if tot < 20000 else "PASS" if bad / tot <= U["gate"]["ordinary_false_max"] else "FAIL")
    # G3: plant at listed young stars
    lo, hi = U["gate"]["planted_k"]; d, i = T.query(xy(young.ra, young.dec), distance_upper_bound=1.0); rng = np.random.default_rng(3); found = {}; near_all = T.query_ball_point(xy(young.ra, young.dec), 1.0); N = 0; F = {1: 0, -1: 0}; why = {}
    for J in near_all:
        s = X.iloc[J]; s = s[s.k1.between(lo, hi)]
        if not len(s):
            continue
        N += 1; s = s.iloc[[int(np.argmin(s.k1.values))]]
        for sg in (1, -1):
            fk = 10 ** (-.4 * s.k1.values); fn = fk * 10 ** (.4 * sg * U["gate"]["planted_mag"]); other = np.maximum(10 ** (-.4 * s.y.values) - 10 ** (-.4 * s.s.values) * s.w1.fillna(1).values, 0)
            ss = pd.Series(-2.5 * np.log10(fn), s.index); yy = pd.Series(-2.5 * np.log10(fn * s.w1.fillna(1).values + other), s.index); st, tier = change(s, 1, sig[1], U, ss, yy); ok = bool(st[0] == sg and tier[0] != "" and s.clear.iloc[0] and s.s.iloc[0] < FAINT); F[sg] += ok
            if not ok:
                c = "UKIDSS flag" if tier[0] == "" else "halo" if not s.clear.iloc[0] else "no Roman source" if s.s.iloc[0] >= FAINT else "blend" if sg < 0 else "other (too bright, scatter)"; why[(sg, c)] = why.get((sg, c), 0) + 1
    fr = (F[1] + F[-1]) / max(2 * N, 1); print("G3 planted at", N, "young stars: brighter found %.2f, fainter found %.2f, mean %.2f ->" % (F[1] / max(N, 1), F[-1] / max(N, 1), fr), "PASS" if fr >= U["gate"]["planted_found_min"] else "FAIL", why)
    print("counts only: sources", len(X), "changed: tier A", int((((X.st1 != 0) & (X.t1 == "A")) | ((X.st2 != 0) & (X.t2 == "A"))).sum()), "any tier", int(ch.sum()))
    X.to_parquet(O / "states.parquet")

"""Pre-registered selection of K changes, and the three gates. Prints counts only, unless 'open' is given (after the gates).
usage: select_k.py halo|xtalk|gate <RULES.json> <ukidss.parquet> <match dir> <2MASS dir> <young.parquet> <Lucas csv> <halo.json> <out dir> <Gaia proper motion csv>"""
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
    m["s"] = np.where(m.f1 > 0, f(m.f1) - m.zp, FAINT); m["y"] = np.minimum(np.where(m.fsum > 0, f(m.fsum) - m.zp, FAINT), FAINT); m["ya"] = np.minimum(np.where(m.a8 > 0, f(m.a8) - m.zp, FAINT), m.y); m["bad"] = (m.f1 > 0) & ((~m.psf) | (m.gof > 1000))
    m["g"] = m.g3 * 10 ** (-.4 * (31.4 - m.zp))  # Roman flux of everything within 3 arcsec, in units of a K = 0 star
    P = xy(u.ra, u.dec); prs = cKDTree(P).query_pairs(U["group"]["radius_arcsec"], output_type="ndarray"); fs = u.fs.values; prs = prs[fs[prs[:, 0]] == fs[prs[:, 1]]]
    for e in (1, 2):  # the same sum for UKIDSS, within one frame set
        if f"k{e}" in u:
            F = np.where(u[f"k{e}"].notna(), 10 ** (-.4 * u[f"k{e}"].fillna(99).values), 0.); s_ = F.copy(); np.add.at(s_, prs[:, 0], F[prs[:, 1]]); np.add.at(s_, prs[:, 1], F[prs[:, 0]]); u[f"gu{e}"] = s_
    allbad = m.groupby("uid").bad.all(); g = m[~m.bad | m.uid.map(allbad)].groupby("uid"); r = pd.DataFrame(dict(n=g.size(), s=g.s.median(), y=g.y.median(), ya=g.ya.min(), sx=g.s.max(), ds=g.s.max() - g.s.min(), dy=g.y.max() - g.y.min(), bad=allbad, ext=g.ext.mean(), w1=g.w1.median(), rra=g.rra.median(), rdec=g.rdec.median(), gof=g.gof.median(), nnear=g.nnear.max(), mv1=g.mv1.median(), mv2=g.mv2.median(), g=g.g.median()))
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


def xtalk_hits(ra, dec, tm, lo, hi, n, U, half=0.):
    """number of places lying n (+ half) camera steps north, south, east or west of a 2MASS star with lo <= K < hi, within the half width"""
    c = U["crosstalk"]; q = tm[(tm.k_m >= lo) & (tm.k_m < hi)]; P = xy(ra, dec); out = np.zeros(len(P), bool)
    if len(q):
        # true offsets: the declination of the pair sets the cosine, not the fixed one of xy()
        f = np.cos(np.radians(q.dec.values)) / C0; d = (n + half) * c["step_arcsec"]; Q = xy(q.ra, q.dec); w = c["half_width_arcsec"]
        for ox, oy in ((d, 0), (-d, 0), (0, d), (0, -d)):
            out |= cKDTree(np.c_[Q[:, 0] + ox / f, Q[:, 1] + oy]).query(P, distance_upper_bound=w)[0] < w
    return out


def change(x, e, sig, U, single=None, summ=None, group=None, aper=None, once=False):
    """state of each source against epoch e: +1 brightened, -1 faded, 0 no change; and tier (A, B or '').
    A6: the change must hold in the Roman exposure that shows it least (sx, ya); a source UKIDSS saw in K only once and Roman not at all is not a fade (kept with once=True)"""
    k, b, err = x[f"k{e}"], x[f"b{e}"], x[f"e{e}"].fillna(.1); s = x.s if single is None else single; y = x.y if summ is None else summ; ya = x.ya if aper is None else aper
    tot = np.hypot(sig(k.clip(11.5, 19)), err); up = (s <= k - U["change_mag"]) & (s + (x.sx - x.s) <= k - U["change_mag"]) & (s <= U["bright_side_max_k"]) & (s >= U["roman_bright_limit_k"]) & (k - s >= U["nsigma"] * tot)
    dn = (y >= k + U["change_mag"]) & (ya >= k + U["change_mag"]) & k.between(U["ukidss_bright_limit_k"], U["bright_side_max_k"]) & (y - k >= U["nsigma"] * tot)
    fl = lambda z: 10 ** (-.4 * z); dg = (x.g if group is None else group) - x[f"gu{e}"]; a, b_ = U["group"]["ratio"]; ru, rd = dg / (fl(s) - fl(k)).where(up), dg / (fl(y) - fl(k)).where(dn)  # amendment A2: the group as a whole must have changed by the same flux
    second = x.j.notna() | x.h.notna() | x[f"k{3 - e}"].notna(); up &= ru.between(a, b_); dn &= rd.between(a, b_) & second & (once | ~(x[f"k{3 - e}"].isna() & (x.s >= FAINT)))
    st = np.where(up, 1, np.where(dn, -1, 0)); agree = np.where(up, x.ds, x.dy) <= U["exposure_agree_mag"]
    A = b.isin([0, *U["tierA_bits"]]); B = b.isin(U["tierB_bits"]); noise = x[f"c{e}"] == 0 if f"c{e}" in x else False  # A5: UKIDSS calls the detection noise
    tier = np.where(~(A | B) | k.isna() | x.bad | noise, "", np.where(A & (x.n >= 2) & agree, "A", "B"))
    return st, tier


def drop_disagreeing(x, st, tier, e, P=None):
    """a changed source is dropped if a tier A detection of the same star at the same epoch (within 0.5 arcsec) shows no change"""
    P = xy(x.ra, x.dec); st = st.copy(); q = np.flatnonzero((st != 0) & (tier != ""))
    if len(q):
        A = x[f"b{e}"].isin([0, 64]).values & x[f"k{e}"].notna().values; quiet = np.flatnonzero(A & (st == 0) & ((x.y - x[f"k{e}"]).abs() < .5).values)
        if len(quiet):
            d, _ = cKDTree(P[quiet]).query(P[q], distance_upper_bound=.5); st[q[d < .5]] = 0
    return st


def gaia_fast(x, gaia, epoch, U):
    """True where a Gaia star above the proper motion limit lay within 1 arcsec of the source at the date of its K epoch (one year per source, amendment A4)"""
    g = gaia[np.hypot(gaia.pmra, gaia.pmdec) > U["pm_max_mas_yr"]]; epoch = np.broadcast_to(np.asarray(epoch, float), len(x)); P = xy(x.ra, x.dec); out = np.zeros(len(x), bool)
    for y in np.unique(np.round(epoch[np.isfinite(epoch)], 1)):
        s = np.round(epoch, 1) == y; dt = y - g.ref_epoch; a = g.ra + g.pmra * dt / 3.6e6 / np.cos(np.radians(g.dec)); d = g.dec + g.pmdec * dt / 3.6e6; out[s] = cKDTree(xy(a, d)).query(P[s])[0] < 1.0
    return out


def run(U, x, tm, halo, sig, gaia, xt):
    """all sources with their state for both epochs; movers (amendment A2) get state 0 and are counted in 'mover'"""
    x = x.copy(); x["clear"] = halo_mask(x.ra, x.dec, tm, halo); x["xt"] = np.any([xtalk_hits(x.ra, x.dec, tm, lo, hi, n, U) for lo, hi, n in xt] + [np.zeros(len(x), bool)], axis=0); x["clear"] &= ~x.xt; P = xy(x.ra, x.dec); x["mover"] = False; x["once"] = False
    for e, year in ((1, 2006.5), (2, 2011.0)):
        st, tier = change(x, e, sig[e], U); x["once"] |= (change(x, e, sig[e], U, once=True)[0] != 0) & (st == 0) & (tier != "") & x.clear; st = drop_disagreeing(x, st, tier, e); st = np.where((tier != "") & x.clear, st, 0); gone = np.flatnonzero((st < 0) & x[f"mv{e}"].notna().values); mv = np.zeros(len(x), bool); mv[gone] = True; up = np.flatnonzero(st > 0)
        if len(gone) and len(up):  # a mover that arrived on another star makes that one look brighter
            T = cKDTree(P[gone]); kg = x[f"k{e}"].values[gone]
            for a, J in zip(up, T.query_ball_point(P[up], U["partner_radius_arcsec"])):
                mv[a] = any(abs(kg[b] - x.s.values[a]) <= U["partner_mag"] for b in J)
        mv |= (st != 0) & gaia_fast(x, gaia, x[f"y{e}"].fillna(year) if f"y{e}" in x else year, U); x["mover"] |= mv; x[f"st{e}"] = np.where(mv, 0, st); x[f"t{e}"] = tier
    return x


if __name__ == "__main__":
    mode = sys.argv[1]; U = json.load(open(sys.argv[2])); u, m, x = load(U, sys.argv[3], sys.argv[4])
    tm = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(sys.argv[5] + "/s*.csv"))], ignore_index=True); young = pd.read_parquet(sys.argv[6]); L = pd.read_csv(sys.argv[7]); hf = Path(sys.argv[8]); O = Path(sys.argv[9])
    sig = {e: scatter(x, e, U) for e in (1, 2)}; dy, _ = cKDTree(xy(young.ra, young.dec)).query(xy(x.ra, x.dec)); x["dyoung"] = dy
    if mode == "halo":  # radii from ordinary-looking stars far from listed young ones; counts only
        res = []; o = np.zeros(len(x), bool); use = o.copy()  # A5: the change of the rules itself (not the bare difference), and not at places where camera crosstalk may fall
        for e in (1, 2):
            k = x[f"k{e}"]; st, tier = change(x, e, sig[e], U); st = drop_disagreeing(x, st, tier, e); ok = k.between(12, 16.5).values & (tier != ""); use |= ok; o |= ok & (st != 0)
        ct = np.any([xtalk_hits(x.ra, x.dec, tm, -10, 11, n, U) for n in range(1, U["crosstalk"]["n_max"] + 1)], axis=0); q = (x.dyoung > 60).values & use & ~ct; o = o[q]; q = x[q]
        P = xy(q.ra, q.dec); edges = [4, 5, 6, 7, 8, 9, 10, 11]; lo = -10.; D = {}
        for hi in edges:
            s = tm[(tm.k_m >= lo) & (tm.k_m < hi)]; lo = hi; d = cKDTree(xy(s.ra, s.dec)).query(P)[0] if len(s) else np.full(len(q), 1e9); D[hi] = np.where(d < 1, 1e9, d)
        far = np.all([D[h] > (150 if h <= 8 else 40) for h in edges], axis=0); base = o[far].mean(); lim = max(3 * base, 2e-3); print("stars", len(q), "far from all bright stars", far.sum(), "rate there %.2e" % base); rad = np.r_[0:40:4, 40:100:10, 100:301:20]
        now = dict(zip(edges, (150, 100, 60, 45, 30, 25, 15, 12)))  # A6: first guess; each class is measured outside the halos of the others, repeated until nothing changes
        for turn in range(10):
            new = {}
            for hi in edges:
                clean = np.all([D[h] >= now[h] for h in edges if h != hi], axis=0); r = 0
                for a, b in zip(rad[:-1], rad[1:]):
                    s = clean & (D[hi] >= a) & (D[hi] < b)
                    if s.sum() >= 20 and o[s].mean() > lim and o[s].sum() >= 3:
                        r = int(b)
                new[hi] = r
            print("turn", turn + 1, new); same = new == now; now = new
            if same:
                break
        for hi in edges:
            r = now[hi]; res.append((hi, r)); print("2MASS K <", hi, "radius", r, "stars inside", int((D[hi] < r).sum()), "changed", int(o[D[hi] < r].sum()))
        json.dump(res, open(hf, "w")); inside = np.zeros(len(q), bool)
        for hi, r in res:
            inside |= D[hi] < r
        print("left outside halos:", (~inside).sum(), "changed", o[~inside].sum()); sys.exit()
    if mode == "xtalk":  # which steps from which stars leave false images: K sources of UKIDSS, clear of halos, far from listed young stars, that Roman does not show; counts only
        halo = json.load(open(hf)); res = []; k = x.k1.fillna(x.k2); q = x[(x.dyoung > 60) & k.between(12, 17) & halo_mask(x.ra, x.dec, tm, halo)]; o = (q.ya > k[q.index] + 1).values; print("sources", len(q), "without their light in Roman", int(o.sum()))
        for lo, hi in ((-10, 6), (6, 7), (7, 8), (8, 9), (9, 10), (10, 11), (11, 12)):
            for n in range(1, U["crosstalk"]["n_max"] + 1):
                h, c = xtalk_hits(q.ra, q.dec, tm, lo, hi, n, U), xtalk_hits(q.ra, q.dec, tm, lo, hi, n, U, .5); a, b = o[h].mean() if h.any() else 0, o[c].mean() if c.any() else 0; use = o[h].sum() >= U["crosstalk"]["min_changed"] and a > U["crosstalk"]["rate_factor"] * max(b, o.mean())
                res += [[lo, hi, n]] if use else []; print(f"K {lo} to {hi} step {n}: {int(o[h].sum())} of {int(h.sum())}, half-way control {int(o[c].sum())} of {int(c.sum())}", "MASK" if use else "")
        json.dump(res, open(hf.parent / "xtalk.json", "w")); sys.exit()
    halo = json.load(open(hf)); xt = json.load(open(hf.parent / "xtalk.json")); gaia = pd.read_csv(sys.argv[10]); X = run(U, x, tm, halo, sig, gaia, xt); X["prime"] = (X.prim == 0) | (X.prim == X.fs)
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
    for e in (1, 2):  # A5: reported, not required
        k = X[f"k{e}"]; q = X.clear & X.prime & k.between(*od["k"]) & (X.h - k >= od["hk_max"]) & (X.dyoung > od["min_sep_young_arcsec"])
        for t in "AB":
            z = X[f"st{e}"][q & (X[f"t{e}"] == t)]; print(f"red sources (H-K 0.6 or more) far from listed young stars, epoch {e}, tier {t}: {len(z)} changed {int((z != 0).sum())} (up {int((z > 0).sum())}, down {int((z < 0).sum())})")
    print("G2 rate %.2e of %d ->" % (bad / max(tot, 1), tot), "FAIL (too few stars)" if tot < 20000 else "PASS" if bad / tot <= U["gate"]["ordinary_false_max"] else "FAIL")
    dt = 2008. - gaia.ref_epoch; pm = np.hypot(gaia.pmra, gaia.pmdec); dg, ig = T.query(xy(gaia.ra + gaia.pmra * dt / 3.6e6 / np.cos(np.radians(gaia.dec)), gaia.dec + gaia.pmdec * dt / 3.6e6)); sg = X.iloc[np.minimum(ig, len(X) - 1)]
    q = (dg < .5) & (pm > 65).values & (pm < 180).values & sg.k1.between(12.5, 16).values & (sg.t1 == "A").values & sg.clear.values; print("movers set aside:", int(X.mover.sum()), "| control: Gaia stars of 65 to 180 mas/yr", int(q.sum()), "recognised", int(sg.mover.values[q].sum()), "left as a change", int((sg.st1.values[q] != 0).sum()))
    # G3: plant at listed young stars; the light around the star stays (A5)
    lo, hi = U["gate"]["planted_k"]; d, i = T.query(xy(young.ra, young.dec), distance_upper_bound=1.0); rng = np.random.default_rng(3); found = {}; near_all = T.query_ball_point(xy(young.ra, young.dec), 1.0); N = 0; F = {1: 0, -1: 0}; why = {}; B = json.load(open(Path(__file__).resolve().parent / "bright_usable.json")); ub = lambda k: next((v for a, b, v in B if a < k <= b), B[-1][2])  # A7: share of real stars of that K with a usable Roman value
    for J in near_all:
        s = X.iloc[J]; s = s[s.k1.between(lo, hi)]
        if not len(s):
            continue
        N += 1; s = s.iloc[[int(np.argmin(s.k1.values))]]
        for sg in (1, -1):
            fk = 10 ** (-.4 * s.k1.values); fn = fk * 10 ** (.4 * sg * U["gate"]["planted_mag"]); other = np.maximum(10 ** (-.4 * s.y.values) - 10 ** (-.4 * s.s.values) * s.w1.fillna(1).values, 0)
            ss = pd.Series(-2.5 * np.log10(fn), s.index); yy = pd.Series(-2.5 * np.log10(fn * s.w1.fillna(1).values + other), s.index); f0 = 10 ** (-.4 * s.s) * (s.s < FAINT); gg = s.g - f0 + fn; ap = np.minimum(-2.5 * np.log10(np.maximum(10 ** (-.4 * s.ya) - f0, 0) + fn), yy); st, tier = change(s, 1, sig[1], U, ss, yy, gg, ap); ok = bool(st[0] == sg and tier[0] != "" and s.clear.iloc[0] and s.s.iloc[0] < FAINT); F[sg] += ok * min(1., ub(ss.iloc[0]) / ub(s.k1.iloc[0]))
            if not ok:
                c = "UKIDSS flag" if tier[0] == "" else "halo" if not s.clear.iloc[0] else "no Roman source" if s.s.iloc[0] >= FAINT else "too bright" if sg > 0 and ss.iloc[0] < U["roman_bright_limit_k"] else "blend" if sg < 0 else "other (group, scatter)"; why[(sg, c)] = why.get((sg, c), 0) + 1
    fr = (F[1] + F[-1]) / max(2 * N, 1); print("G3 planted at", N, "young stars: brighter found %.2f, fainter found %.2f, mean %.2f ->" % (F[1] / max(N, 1), F[-1] / max(N, 1), fr), "PASS" if fr >= U["gate"]["planted_found_min"] else "FAIL", why)
    print("seen in K once and not at all by Roman (listed apart):", int(X.once.sum())); print("counts only: sources", len(X), "changed: tier A", int((((X.st1 != 0) & (X.t1 == "A")) | ((X.st2 != 0) & (X.t2 == "A"))).sum()), "any tier", int(ch.sum()))
    X.to_parquet(O / "states.parquet")

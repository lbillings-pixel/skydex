"""Roman F213 values for every UKIDSS K source, exposure by exposure. No selection here, only measurements.
usage: match.py <RULES.json> <roman dir> <ukidss.parquet> <out dir> [one file name part]"""
import sys, json, re
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq
from scipy.spatial import cKDTree
U = json.load(open(sys.argv[1])); ROM = Path(sys.argv[2]); O = Path(sys.argv[4]); O.mkdir(parents=True, exist_ok=True)
u = pd.read_parquet(sys.argv[3]); part = sys.argv[5] if len(sys.argv) > 5 else ""
OK = {0, *U["tierA_bits"]}
rs, ap, see = U["sum_radius_arcsec"], U["ukidss_aperture_radius_arcsec"], U["ukidss_seeing_arcsec"]
q = np.random.default_rng(1).normal(0, see / 2.355, (400000, 2)); og = np.arange(0, rs + .11, .1)
wg = np.array([(np.hypot(q[:, 0] - o, q[:, 1]) < ap).mean() for o in og]); wg /= wg[0]


def roman(f):
    """sources of one exposure: position, magnitude (PSF, else 0.4 arcsec aperture shifted to PSF scale), quality"""
    t = pq.read_table(f); m = t.schema.metadata; r = t.to_pandas()
    a = r.ra_psf.where(np.isfinite(r.ra_psf) & np.isfinite(r.dec_psf), r.ra); d = r.dec_psf.where(np.isfinite(r.ra_psf) & np.isfinite(r.dec_psf), r.dec)
    psf = r.psf_flux.where(np.isfinite(r.ra_psf) & (r.psf_flux > 0)); br = (r.aper04_flux > 5e3) & np.isfinite(psf) & (r.aper08_flux > 0); g = (psf / r.aper04_flux)[br].median(); g8 = (psf / r.aper08_flux)[br].median()
    fl = psf.where(psf.notna(), r.aper04_flux * g); k = np.isfinite(a) & np.isfinite(d) & (fl > 0)
    s = m[b"roman.meta.wcsinfo.s_region"].decode(); v = np.array(list(map(float, s.split("ICRS")[1].split()))).reshape(-1, 2)
    return pd.DataFrame(dict(ra=a, dec=d, a8=(r.aper08_flux * g8).fillna(0), fl=fl, psf=psf.notna(), gof=r.psf_gof, ext=r.is_extended, pf=r.psf_flags, imf=r.image_flags, wf=r.warning_flags, label=r.label))[k].reset_index(drop=True), v


def edge(P, V):
    """distance inside a convex polygon (negative outside)"""
    c = V.mean(0); best = np.full(len(P), np.inf)
    for i in range(len(V)):
        a, b = V[i], V[(i + 1) % len(V)]; n = np.array([-(b - a)[1], (b - a)[0]]); n /= np.hypot(*n); s = np.sign((c - a) @ n); best = np.minimum(best, s * ((P - a) @ n))
    return best


uo = np.argsort(u.dec.values); ud = u.dec.values[uo]; log = []
for f in sorted(ROM.glob(f"*{part}*.parquet")):
    out = O / f.name
    if out.exists():
        continue
    r, V = roman(f); a0, d0 = V.mean(0); c = np.cos(np.radians(d0)); P = lambda a, d: np.c_[(np.asarray(a) - a0) * c * 3600, (np.asarray(d) - d0) * 3600]
    ix = uo[np.searchsorted(ud, V[:, 1].min()):np.searchsorted(ud, V[:, 1].max())]; x = u.iloc[ix]; pu = P(x.ra, x.dec); e = edge(pu, P(V[:, 0], V[:, 1])); s = e > 3
    x, pu, ix = x[s], pu[s], ix[s]; pr = P(r.ra, r.dec); T = cKDTree(pr); fl = r.fl.values
    if len(x) < 30:
        log.append((f.name, len(x), "too few UKIDSS sources")); continue
    zpr = U["zp_k_range"]; g = ((x.k1.between(*zpr) & x.b1.isin(OK)) | (x.k2.between(*zpr) & x.b2.isin(OK))).values; off = np.zeros(2)
    bright = np.flatnonzero(fl > 10 ** (.4 * (31.4 - 1.94 - zpr[1] - .7))); TB = cKDTree(pr[bright])
    for lim in (1.0, .4, .3):
        d, i = TB.query(pu[g] + off); m = d < lim; off = off + np.median(pr[bright[i[m]]] - (pu[g][m] + off), 0)
    ps = pu + off; near = T.query_ball_point(ps, rs); n = len(x); one = np.full(n, -1); syn = np.zeros(n); wone = np.zeros(n); a8 = np.zeros(n); ra8 = r.a8.values
    for a, J in enumerate(near):
        if not J:
            continue
        J = np.asarray(J); dd = np.hypot(*(pr[J] - ps[a]).T); w = np.interp(dd, og, wg); syn[a] = (fl[J] * w).sum(); h = dd < ap; a8[a] = (ra8[J[h]] * w[h]).max() if h.any() else 0  # light in 0.8 arcsec, on the PSF scale of stars (A5)
        h = dd < U["single_radius_arcsec"]
        if h.any():
            b = J[h][np.argmax(fl[J[h]])]; one[a] = b; wone[a] = w[J == b][0]
    mag = lambda z: np.where(z > 0, 31.4 - 2.5 * np.log10(np.maximum(z, 1e-9)), np.nan); has = one >= 0; f1 = np.where(has, fl[one], 0)
    M = pd.DataFrame(dict(uid=ix, f1=f1, fsum=syn, a8=a8, w1=wone, gof=np.where(has, r.gof.values[one], np.nan), ext=has & r.ext.values[one], psf=has & r.psf.values[one], pf=np.where(has, r.pf.values[one], 0),
                          sep=np.where(has, np.hypot(*(pr[one] - ps).T), np.nan), rra=np.where(has, r.ra.values[one], np.nan), rdec=np.where(has, r.dec.values[one], np.nan), edge=e[s], nnear=[len(J) for J in near], g3=[fl[J].sum() for J in T.query_ball_point(ps, U["group"]["radius_arcsec"])]))
    zp = []
    for kk, bb in (("k1", "b1"), ("k2", "b2")):
        z = (mag(syn) - x[kk].values)[(x[kk].between(*zpr) & x[bb].isin(OK)).values & has]; z = z[np.isfinite(z)]
        md = np.median(z) if len(z) >= 15 else np.nan; zp += [md, 1.4826 * np.median(np.abs(z - md)) if len(z) >= 15 else np.nan, len(z)]
    zz = np.nanmean([zp[0], zp[3]]) if np.isfinite([zp[0], zp[3]]).any() else 1.94
    # movers (amendment A2): for a source whose sum is fainter by 0.9 mag or more, the nearest Roman source within the partner radius, within partner_mag of the UKIDSS value,
    # that has no UKIDSS K source of that epoch within the "single" radius of its own place: the same star, moved
    allu = u.iloc[uo[np.searchsorted(ud, V[:, 1].min() - .01):np.searchsorted(ud, V[:, 1].max() + .01)]]; pa = P(allu.ra, allu.dec); near_b = (np.abs(pa) < 420).all(1); allu, pa = allu[near_b], pa[near_b] + off
    for e_, kk in ((1, "k1"), (2, "k2")):
        k_ = x[kk].values; M[f"mv{e_}"] = np.nan; h = allu[kk].notna().values; c_ = np.flatnonzero((np.where(syn > 0, mag(syn) - zz, 99) >= k_ + .9) & (k_ < U["bright_side_max_k"] + .5))
        if len(c_) and h.any():
            TT = cKDTree(pa[h]); mr = mag(fl) - zz; mv = np.full(n, np.nan)
            for a in c_:
                J = np.array(T.query_ball_point(ps[a], U["partner_radius_arcsec"]), int); J = J[np.abs(mr[J] - k_[a]) <= U["partner_mag"]] if len(J) else J
                if len(J):
                    J = J[TT.query(pr[J])[0] > U["single_radius_arcsec"]]
                if len(J):
                    mv[a] = np.hypot(*(pr[J] - ps[a]).T).min()
            M[f"mv{e_}"] = mv
    # Roman sources bright enough to be "appeared", with their distance to the nearest UKIDSS K source of each epoch and the UKIDSS coverage around them
    B = np.flatnonzero((mag(fl) - zz < U["appeared_max_k"] + .3) & (edge(pr, P(V[:, 0], V[:, 1])) > 3)); A = r.iloc[B][["ra", "dec", "fl", "gof", "ext", "psf", "pf", "label"]].copy()
    for e_, kk in ((1, "k1"), (2, "k2")):
        h = allu[kk].notna().values; A[f"d{e_}"] = np.nan; A[f"cov{e_}"] = 0; A[f"kb{e_}"] = np.nan
        if h.sum() > 10 and len(B):
            TT = cKDTree(pa[h]); A[f"d{e_}"] = TT.query(pr[B])[0]; q4 = []
            for b, J in zip(B, TT.query_ball_point(pr[B], 25)):
                v = pa[h][J] - pr[b]; q4.append(min(np.bincount((v[:, 0] > 0) * 2 + (v[:, 1] > 0), minlength=4)) if len(J) else 0)
            A[f"cov{e_}"] = q4; ka = allu[kk].values[h]; A[f"kb{e_}"] = [ka[J].min() if len(J) else np.nan for J in TT.query_ball_point(pr[B], 2.5)]
    A.to_parquet(O / ("app_" + f.name)); M["file"] = f.stem; M["zp"] = zz; M.to_parquet(out)
    log.append((f.name, n, *np.round([*off, *zp, zz], 4)))
pd.DataFrame(log).to_csv(O / f"log_{part or 'all'}.csv", index=False, header=False, mode="a"); print("DONE", len(log)); print(log[:3])

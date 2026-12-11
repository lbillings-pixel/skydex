"""Relative proper motions of the final PFAC T-dwarf candidates (exploratory, 2026-12-11; NOT part of the frozen plan).

Per sky cell and filter, each visit's catalogue positions (x_psf, y_psf on the common skycell grid, 0.055"/px) are
tied to a frame of galaxies by an affine fit (3-sigma clipped): reference = sources with F158 S/N >= 30 and median
F158 r50 0.16-0.60" (resolved, so no measurable motion). After correction, every source's positions are fitted with
x = x0_band + mu_x (t - t0), same for y (one zero point per band, common motion), weighted by S/N^2.
The noise is calibrated EMPIRICALLY: the same fit on the reference galaxies themselves (mu should be 0) at matched
S/N gives the null distribution; a candidate's motion is quoted with its percentile among those galaxies.
Compact sources (r50 0.11-0.14", S/N >= 30) are fitted too, as a sanity check (Galactic stars should move).

Usage: python -I pf_pm.py pf/candidates_final.csv pf/merged12 pf/sources.parquet pf/footers.csv <out.csv>
"""
import os, sys
import numpy as np, pandas as pd

candf, mdir, srcf, footf, outf = sys.argv[1:6]
C = pd.read_csv(candf)
C["cell"] = C.name.str.rsplit("_", n=1).str[0]
C["sid"] = C.name.str.rsplit("_", n=1).str[1].astype(int)
F = pd.read_csv(footf, dtype={"visit": str})
F["visit"] = F.visit.astype("int64")
F["mjd"] = pd.to_datetime(F.time_mean).map(lambda t: t.to_julian_date() - 2400000.5)
S = pd.read_parquet(srcf, columns=["cell", "sid", "m_f158", "r50_158", "f_f158", "e2_f158", "n_f158"])
PIX_MAS = 55.0
BANDS = ("f106", "f129", "f158", "f184")


def fit_motion(g):
    """g: rows of one source (band, mjd, x, y, w). Returns mu_x, mu_y (px/day) and covariance from the weights."""
    bands = sorted(g["filter"].unique())
    t0 = g.mjd.mean()
    A = np.zeros((len(g), len(bands) + 1))
    for i, b in enumerate(bands):
        A[:, i] = (g["filter"] == b).values
    A[:, -1] = g.mjd.values - t0
    if np.linalg.matrix_rank(A) < A.shape[1]:
        return None
    W = g.w.values
    out = []
    for c in ("xc", "yc"):
        Aw = A * np.sqrt(W)[:, None]
        bw = g[c].values * np.sqrt(W)
        p, *_ = np.linalg.lstsq(Aw, bw, rcond=None)
        r = g[c].values - A @ p
        chi = np.sum(W * r ** 2) / max(len(g) - A.shape[1], 1)
        cov = np.linalg.inv(Aw.T @ Aw) * max(chi, 1.0)
        out += [p[-1], np.sqrt(cov[-1, -1])]
    return out


rows, ALL = [], []
for cell, cc in C.groupby("cell"):
    D = pd.read_parquet(os.path.join(mdir, cell + "_det.parquet"))
    D = D[D["filter"].isin(BANDS)]
    D = D.merge(F[F.skycell == cell][["visit", "filter", "mjd"]], on=["visit", "filter"], how="left")
    Sc = S[S.cell == cell].copy()
    Sc["snr"] = Sc.f_f158 / Sc.e2_f158
    gal = set(Sc.sid[(Sc.snr >= 30) & Sc.r50_158.between(0.16, 0.60) & (Sc.n_f158 >= 2)])
    star = set(Sc.sid[(Sc.snr >= 30) & Sc.r50_158.between(0.11, 0.14) & (Sc.n_f158 >= 2)])
    D["snr"] = D.fc / D.ec
    D = D[(D.snr >= 5) & np.isfinite(D.x_psf) & np.isfinite(D.y_psf) & np.isfinite(D.mjd)]
    # each source's mean position per band (reference point for the per-visit frame fit)
    m = D.groupby(["sid", "filter"])[["x_psf", "y_psf"]].transform("median")
    D["dx"], D["dy"] = D.x_psf - m.x_psf, D.y_psf - m.y_psf
    D["xc"], D["yc"] = np.nan, np.nan
    for (v, b), g in D.groupby(["visit", "filter"]):
        ref = g[g.sid.isin(gal)]
        if len(ref) < 20:
            continue
        keep = np.ones(len(ref), bool)
        for _ in range(5):
            A = np.c_[np.ones(keep.sum()), ref.x_psf.values[keep] / 5000, ref.y_psf.values[keep] / 5000]
            px, *_ = np.linalg.lstsq(A, ref.dx.values[keep], rcond=None)
            py, *_ = np.linalg.lstsq(A, ref.dy.values[keep], rcond=None)
            Aall = np.c_[np.ones(len(ref)), ref.x_psf.values / 5000, ref.y_psf.values / 5000]
            rx, ry = ref.dx.values - Aall @ px, ref.dy.values - Aall @ py
            s = 1.4826 * np.median(np.abs(np.r_[rx[keep], ry[keep]]))
            keep = (np.abs(rx) < 3 * s) & (np.abs(ry) < 3 * s)
        Ag = np.c_[np.ones(len(g)), g.x_psf.values / 5000, g.y_psf.values / 5000]
        D.loc[g.index, "xc"] = g.x_psf.values - Ag @ px
        D.loc[g.index, "yc"] = g.y_psf.values - Ag @ py
    D = D[np.isfinite(D.xc)]
    D["w"] = D.snr ** 2
    res = {}
    for sid, g in D[D.sid.isin(gal | star | set(cc.sid))].groupby("sid"):
        if g.mjd.max() - g.mjd.min() < 20 or len(g) < 6:
            continue
        f = fit_motion(g)
        if f is None:
            continue
        res[sid] = dict(mux=f[0], emux=f[2], muy=f[1], emuy=f[3], n=len(g), span=g.mjd.max() - g.mjd.min(),
                        snr_med=float(np.median(g.snr)))
    R = pd.DataFrame.from_dict(res, orient="index")
    R.index.name = "sid"
    R = R.reset_index()
    R["mu_mas_yr"] = np.hypot(R.mux, R.muy) * PIX_MAS * 365.25
    R["kind"] = np.where(R.sid.isin(gal), "galaxy", np.where(R.sid.isin(star), "compact", "other"))
    R.loc[R.sid.isin(set(cc.sid)), "kind"] = "candidate"
    ALL.append(R.assign(cell=cell, mux_my=R.mux * PIX_MAS * 365.25, muy_my=R.muy * PIX_MAS * 365.25))
    for c in cc.itertuples():
        x = R[R.sid == c.sid]
        if not len(x):
            rows.append(dict(name=c.name, tier=c.tier, note="too few epochs"))
            continue
        x = x.iloc[0]
        gl = R[(R.kind == "galaxy") & (R.sid != c.sid)]
        # galaxies of comparable S/N (within a factor 2) give the null distribution of |mu|
        gm = gl[(gl.snr_med > x.snr_med / 2) & (gl.snr_med < x.snr_med * 2)]
        if len(gm) < 30:
            gm = gl
        st = R[(R.kind == "compact") & (R.sid != c.sid)]
        rows.append(dict(name=c.name, tier=c.tier, n=int(x.n), span_d=round(x.span, 1), snr_med=round(x.snr_med, 1),
                         mu_mas_yr=round(x.mu_mas_yr, 1),
                         mux_mas_yr=round(x.mux * PIX_MAS * 365.25, 1), muy_mas_yr=round(x.muy * PIX_MAS * 365.25, 1),
                         err_formal=round(np.hypot(x.emux, x.emuy) / np.sqrt(2) * PIX_MAS * 365.25, 1),
                         n_null=len(gm), null_p50=round(gm.mu_mas_yr.median(), 1), null_p95=round(gm.mu_mas_yr.quantile(0.95), 1),
                         null_p99=round(gm.mu_mas_yr.quantile(0.99), 1),
                         frac_null_above=round(float((gm.mu_mas_yr >= x.mu_mas_yr).mean()), 4),
                         compact_p50=round(st.mu_mas_yr.median(), 1) if len(st) else np.nan, n_compact=len(st)))
    print(cell, "galaxies fitted", int((R.kind == "galaxy").sum()), "compact", int((R.kind == "compact").sum()), flush=True)
O = pd.DataFrame(rows).sort_values(["tier", "name"])
O.to_csv(outf, index=False)
pd.set_option("display.width", 250)
print(O.to_string(index=False))

A = pd.concat(ALL)
A.to_csv(outf.replace(".csv", "_all.csv"), index=False)
print("\nsigned medians (mas/yr; x, y on the skycell grid), with bootstrap s.e.:")
rng = np.random.default_rng(1)
for k, g in A.groupby("kind"):
    bx = [np.median(rng.choice(g.mux_my.values, len(g))) for _ in range(500)]
    by = [np.median(rng.choice(g.muy_my.values, len(g))) for _ in range(500)]
    print(f"  {k:9s} n={len(g):6d}  mux {g.mux_my.median():+7.1f} +- {np.std(bx):4.1f}   muy {g.muy_my.median():+7.1f} +- {np.std(by):4.1f}")

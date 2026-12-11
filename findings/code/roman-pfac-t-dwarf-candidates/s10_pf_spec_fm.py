"""Local forward model of a prism tile around a target (pf/PLAN.md "SPECTRA FULL EXTRACTION" step 2, as revised by the
PILOT ADDENDUM and amendments S1/S2). One detector-exposure per call of `process`; the CLI loops over a target's exposures.

Tile: +-300 px across (x) around the target's predicted trace column, +-350 rows along (y) around its undispersed row.
Sources: pf/sources.parquet, F129 <= 26.5 (if F129 is missing: brightest measured band <= 26.5), whose trace can reach
the tile, and (amendment S2) not a per-visit artefact: ndet >= 10 if brighter than 25, else ndet >= 3 in >= 2 bands. SED: log-log interpolation of f_nu through the measured pivot fluxes F087-F184 (flat beyond the outermost
measured band). Count rate per row (5 sub-rows): f_nu * Aeff(Prism, SCA) * (dlam/dt) / (h lam); dlam/dt = k D(lam),
lam(t) = P^-1(P(lam50_blue) + k (t - t_blue)), D the field-centre dispersion table. Geometry (a, b, t_blue, k) per source
from the per-detector field model at its own undispersed position with the pointing group's offset, plus the tile's
global (dx, dt, dk). Cross-dispersion profile: pixel-integrated Gaussian, sigma^2 = sigma_PSF^2 + sigma_src^2,
sigma_src = sqrt(max(r50^2 - 0.12^2, 0)) / 1.18 / 0.11 px (amendment S2); the same Gaussian smooths the row rates
along the dispersion.
Fit: (1) sigma_PSF, dx, dt, dk by coordinate descent on grids (two passes, parabolic refinement), on pixels within 6 px
of the traces of sources F129 <= 23, with a global count-rate scale s and a background plane solved linearly at every
grid point (weights 1/err^2); (2) sources F129 <= 24 refitted individually (joint weighted linear least squares on all
unmasked pixels of their traces, fainter sources fixed at s x model, background plane free). The target's trace
(+-10 px across, all its rows) is masked in every fit. BLIND positions: their traces (+-10 px) are set to NaN when the
frame is read, so no step can use or show those pixels.
Tile check (frozen + addendum): |dx| <= 1 px, |dt| <= 1.5 rows, |dk| <= 0.005, no value at a grid boundary; stars
F129 <= 20 (<= 21 if fewer than 3) with the whole trace in the tile: per-row 7-px centroid of (data - other sources)
minus model centre, median |.| <= 1 px; blue 50% edge (data - others) minus model edge, median |.| <= 1.5 rows.
Usage (CLI): python -I pf_spec_fm.py <target name | sid:NNN> <outdir> <npz:wcs:fieldmodel.json> [...] [--blind=<name>,...]"""
import os, sys, json, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, asdf
from scipy.special import erf
from scipy.ndimage import gaussian_filter1d
import scipy.sparse as sp

BANDS = ["f087", "f106", "f129", "f158", "f184"]
PIX = 0.11  # arcsec per L2 pixel
R50_STAR = 0.12
HC = 1e-35 / 6.62607015e-34  # nJy -> W m-2 Hz-1, divided by h
TILE_X, TILE_Y = 300, 350
mad = lambda v: 1.4826 * np.nanmedian(np.abs(np.asarray(v) - np.nanmedian(v)))
_DISP = pd.read_csv("pf/rti/Spectroscopy_Dispersion_WFI_prism_dispersion.ecsv", comment="#")
LAM_F = np.arange(700.0, 2001.0, 0.05)
D_F = np.interp(LAM_F, _DISP.iloc[:, 0].values, _DISP.iloc[:, 1].values)
P_F = np.concatenate([[0], np.cumsum(0.05 / D_F[:-1])])
P = lambda lam: np.interp(lam, LAM_F, P_F)
Pinv = lambda p: np.interp(p, P_F, LAM_F, left=np.nan, right=np.nan)
Dlam = lambda lam: np.interp(lam, LAM_F, D_F)


class Detector:
    def __init__(self, sca):
        T = pd.read_csv(f"pf/rti/Roman_effarea_v8_SCA{sca:02d}_20240301.ecsv", comment="#", skipinitialspace=True)
        self.wl = T.Wave.values * 1000.0
        self.A = T.Prism.values
        self.piv = {}
        for b in BANDS:
            a = T[b.upper()].values
            self.piv[b] = np.sqrt(np.trapezoid(a * self.wl, self.wl) / np.trapezoid(a / self.wl, self.wl))
        self.bandA = {b: T[b.upper()].values for b in BANDS}

    def aeff(self, lam):
        return np.interp(lam, self.wl, self.A, left=0.0, right=0.0)


class FieldModel:
    def __init__(self, path):
        self.j = json.load(open(path))
        self.grp = {e: g for g, es in self.j["groups"].items() for e in es}
        self.lb, self.lr = self.j["lam50_blue"], self.j["lam50_red"]

    def __call__(self, q, x, y, exp):
        mm = self.j["models"][f"{q}_deg{self.j['selected'][q]}"]
        c = np.array(mm["coef"]); u, v = (np.asarray(x) - 2044) / 2044, (np.asarray(y) - 2044) / 2044
        val = {"u": u, "v": v, "uu": u * u, "uv": u * v, "vv": v * v}
        out = sum(c[i] * val[t] for i, t in enumerate(mm["terms"]) if not t.startswith("off_"))
        return out + c[mm["terms"].index("off_" + self.grp[exp])]


def load_sources(ra_c, de_c, half=0.08):
    S = pd.read_parquet("pf/sources.parquet", columns=["sid", "ra", "dec", "r50_158", "cell", "ndet"] + [f"f_{b}" for b in BANDS])
    cd = np.cos(np.radians(de_c))
    S = S[(np.abs(S.dec - de_c) < half) & (np.abs((S.ra - ra_c) * cd) < half)].reset_index(drop=True)
    F = S[[f"f_{b}" for b in BANDS]].values.astype(float)
    F[~(F > 0)] = np.nan
    S["m129"] = -2.5 * np.log10(F[:, 2] * 1e-9 / 3631)
    S["mbest"] = -2.5 * np.log10(np.nanmax(F, 1) * 1e-9 / 3631)
    S["msel"] = np.where(np.isfinite(S.m129), S.m129, S.mbest)
    S["nb"] = np.isfinite(F).sum(1)
    # amendment S2: per-visit artefacts (1-5 detections, often one band, sub-PSF sizes) are not contaminants
    real = np.where(S.msel <= 25, S.ndet >= 10, (S.ndet >= 3) & (S.nb >= 2))
    S = S[(S.msel <= 26.5) & real].reset_index(drop=True)
    S["sig_src"] = np.sqrt(np.clip(np.nan_to_num(S.r50_158.values, nan=0.0) ** 2 - R50_STAR ** 2, 0, None)) / 1.18 / PIX
    return S


def sed_fnu(row_fluxes, piv, lam):
    """f_nu (nJy) at lam (nm) from the measured pivot fluxes: log-log interpolation, flat beyond the measured bands."""
    pl = np.array([piv[b] for b in BANDS]); f = np.asarray(row_fluxes, float)
    ok = np.isfinite(f) & (f > 0)
    if ok.sum() == 0: return np.zeros_like(lam)
    if ok.sum() == 1: return np.full_like(lam, f[ok][0])
    ll = np.log(np.clip(lam, pl[ok].min(), pl[ok].max()))
    return np.exp(np.interp(ll, np.log(pl[ok]), np.log(f[ok])))


class Tile:
    def __init__(self, npz, wcsf, fmf, ra_t, de_t, target_sid=None, blind=(), sources=None, sca=None, extra=None):
        self.exp = os.path.basename(npz)[:-4]
        self.sca = sca or int(self.exp.split("_wfi")[1][:2])
        self.det = Detector(self.sca)
        self.fm = FieldModel(fmf)
        with asdf.open(wcsf) as af: self.w = af.tree["roman"]["wcs_l2"]
        self.x0, self.y0 = [float(v) for v in self.w.invert(ra_t, de_t, with_bounding_box=False)]
        g = self.geom(self.x0, self.y0)
        self.xt = self.x0 + g["a"]
        X0, X1 = int(round(self.xt)) - TILE_X, int(round(self.xt)) + TILE_X + 1
        Y0, Y1 = int(round(self.y0)) - TILE_Y, int(round(self.y0)) + TILE_Y + 1
        self.X0, self.Y0 = max(X0, 0), max(Y0, 0)
        self.X1, self.Y1 = min(X1, 4088), min(Y1, 4088)
        D = np.load(npz)
        sl = (slice(self.Y0, self.Y1), slice(self.X0, self.X1))
        self.data = D["data"][sl].astype(np.float64)
        self.err = D["err"][sl].astype(np.float64)
        self.good = ((D["dq"][sl] & 1) == 0) & np.isfinite(self.data) & np.isfinite(self.err) & (self.err > 0)
        del D
        self.ny, self.nx = self.data.shape
        self.yy = np.arange(self.Y0, self.Y1)
        S = sources if sources is not None else load_sources(ra_t, de_t)
        S = S.copy()
        if extra is not None:  # an injected (or blank) target with a catalogue-like entry
            S = pd.concat([S, pd.DataFrame([extra])], ignore_index=True)
        S["x0"], S["y0"] = self.w.invert(S.ra.values, S.dec.values, with_bounding_box=False)
        S = S[(S.x0 > self.X0 - 400) & (S.x0 < self.X1 + 400) & (S.y0 > self.Y0 - 450) & (S.y0 < self.Y1 + 450)].reset_index(drop=True)
        for q in ("a", "b", "t_blue", "k"):
            S[q] = self.fm(q, S.x0.values, S.y0.values, self.exp)
        S["L"] = (P(self.fm.lr) - P(self.fm.lb)) / S.k
        xtr = S.x0 + S.a
        ylo, yhi = S.y0 - (S.t_blue + S.L + 40), S.y0 - (S.t_blue - 40)
        S = S[(xtr > self.X0 - 15) & (xtr < self.X1 + 15) & (yhi > self.Y0) & (ylo < self.Y1)].reset_index(drop=True)
        d = np.hypot((S.ra - ra_t) * np.cos(np.radians(de_t)), S.dec - de_t) * 3600
        it = int(np.argmin(d))
        assert d[it] < 0.2, "target not in sources.parquet"
        self.it = it
        self.S = S
        self.Fl = S[[f"f_{b}" for b in BANDS]].values.astype(float)
        self.Fl[~(self.Fl > 0)] = np.nan
        # target mask (+-10 px) and blinding
        self.tmask = self.trace_mask(self.x0, self.y0, 10)
        self.blinded = np.zeros_like(self.good)
        for ra_b, de_b in blind:
            xb, yb = self.w.invert(ra_b, de_b, with_bounding_box=False)
            self.blinded |= self.trace_mask(float(xb), float(yb), 10)
        self.data[self.blinded] = np.nan
        self.good &= ~self.blinded
        self.par = dict(dx=0.0, dt=0.0, dk=0.0, sig=0.9, s=1.0)

    def geom(self, x, y):
        return {q: float(self.fm(q, x, y, self.exp)) for q in ("a", "b", "t_blue", "k")}

    def trace_mask(self, x, y, half):
        g = self.geom(x, y); L = (P(self.fm.lr) - P(self.fm.lb)) / g["k"]
        m = np.zeros((self.ny, self.nx), bool)
        rows = np.where((self.yy >= y - (g["t_blue"] + L + 40)) & (self.yy <= y - (g["t_blue"] - 40)))[0]
        xc = x + g["a"] + g["b"] * (self.yy[rows] - y) - self.X0
        cols = np.arange(self.nx)
        m[rows] = np.abs(cols[None, :] - xc[:, None]) <= half
        return m

    def rows_of(self, i, dx, dt, dk, sig, fl=None):
        """Rows (absolute y), x centres, rates (photons/s; unit = catalogue SED) and lambda for source i."""
        r = self.S.iloc[i]
        k = r.k + dk; tb = r.t_blue + dt
        t = np.arange(np.floor(tb - 40), np.ceil(tb + r.L * r.k / k + 40))
        ys = np.round(r.y0 - t).astype(int)
        t = -(ys - r.y0)  # exact t of each integer row
        sub = (np.arange(5) - 2) / 5.0
        ts = t[:, None] + sub[None, :]
        lam = Pinv(P(self.fm.lb) + k * (ts - tb))
        f = self.Fl[i] if fl is None else fl
        fn = sed_fnu(f, self.det.piv, np.nan_to_num(lam, nan=1000.0)) if fl is None or not callable(fl) else fl(np.nan_to_num(lam, nan=1000.0))
        rate = np.nan_to_num(fn * HC * self.det.aeff(lam) * k * Dlam(lam) / lam) * 0.2
        rate = rate.sum(1)
        sg = np.sqrt(sig ** 2 + r.sig_src ** 2)
        rate = gaussian_filter1d(rate, sg, mode="constant")
        xc = r.x0 + r.a + dx + r.b * (ys - r.y0)
        return ys, xc, rate, Pinv(P(self.fm.lb) + k * (t - tb)), sg

    def render_one(self, i, dx, dt, dk, sig, fl=None, half=None):
        ys, xc, rate, lam, sg = self.rows_of(i, dx, dt, dk, sig, fl)
        inr = (ys >= self.Y0) & (ys < self.Y1) & (rate != 0)
        ys, xc, rate = ys[inr], xc[inr], rate[inr]
        if len(ys) == 0: return None
        h = int(np.ceil(5 * sg + 2)) if half is None else half
        c0 = np.round(xc).astype(int)
        cols = c0[:, None] + np.arange(-h, h + 1)[None, :]
        z = (cols - xc[:, None]) / (np.sqrt(2) * sg)
        prof = 0.5 * (erf(z + 0.5 / (np.sqrt(2) * sg)) - erf(z - 0.5 / (np.sqrt(2) * sg)))
        val = prof * rate[:, None]
        rr = np.repeat(ys - self.Y0, cols.shape[1]); cc = cols.ravel() - self.X0
        ok = (cc >= 0) & (cc < self.nx)
        return rr[ok], cc[ok], val.ravel()[ok]

    def render(self, idx, dx, dt, dk, sig, coef=None):
        img = np.zeros((self.ny, self.nx))
        for n, i in enumerate(idx):
            o = self.render_one(i, dx, dt, dk, sig)
            if o is None: continue
            np.add.at(img, (o[0], o[1]), o[2] * (1.0 if coef is None else coef[n]))
        return img

    # ---------------- fitting ----------------
    def fit_geometry(self, log=print):
        S = self.S
        bright = [i for i in range(len(S)) if i != self.it and 19 < S.msel[i] <= 23 and np.nan_to_num(S.r50_158[i], nan=1) <= 0.2]
        ext = [i for i in range(len(S)) if i != self.it and S.msel[i] <= 23 and i not in bright]  # extended, or brighter than 19 (halo)
        allb = bright + ext  # the model of the fit pixels includes the extended sources; their own pixels are excluded
        self.bright = bright
        excl = np.zeros_like(self.good)
        for i in ext:
            ys, xc, rate, lam, sg = self.rows_of(i, 0, 0, 0, 0.9)
            inr = (ys >= self.Y0) & (ys < self.Y1) & (rate > 0.01 * rate.max())
            h = 40 if S.msel[i] <= 19 else int(np.ceil(4 * sg + 4))
            for y_, x_ in zip(ys[inr], xc[inr]):
                c = int(round(x_)) - self.X0
                excl[y_ - self.Y0, max(c - h, 0):max(c + h + 1, 0)] = True
        near = np.zeros_like(self.good)
        for i in bright:
            ys, xc, rate, lam, sg = self.rows_of(i, 0, 0, 0, 0.9)
            inr = (ys >= self.Y0) & (ys < self.Y1) & (rate > 0.02 * rate.max())
            for y_, x_ in zip(ys[inr], xc[inr]):
                c = int(round(x_)) - self.X0
                near[y_ - self.Y0, max(c - 6, 0):max(c + 7, 0)] = True
        fitpix = near & self.good & ~self.tmask & ~excl
        self.fitpix = fitpix
        yy, xx = np.nonzero(fitpix)
        d = self.data[fitpix]; wgt = 1.0 / self.err[fitpix] ** 2
        u, v = (xx - self.nx / 2) / self.nx, (yy - self.ny / 2) / self.ny

        hub = np.ones_like(d)

        def chi2(p, w_=None):
            M = self.render(allb, p["dx"], p["dt"], p["dk"], p["sig"])[fitpix]
            A = np.c_[M, np.ones_like(M), u, v]
            ww = wgt * (hub if w_ is None else w_)
            Aw = A * ww[:, None]
            try:
                c = np.linalg.solve(A.T @ Aw, Aw.T @ d)
            except np.linalg.LinAlgError:  # e.g. no fit source pixels left: least squares; the tile then fails on its fit flags
                c = np.linalg.lstsq(A.T @ Aw, Aw.T @ d, rcond=None)[0]
            r = d - A @ c
            return float((r ** 2 * ww).sum()), c

        grids = dict(sig=np.arange(0.4, 1.61, 0.1), dx=np.arange(-2.0, 2.01, 0.2), dt=np.arange(-3.0, 3.01, 0.25), dk=np.arange(-0.010, 0.0101, 0.001))
        p = dict(dx=0.0, dt=0.0, dk=0.0, sig=0.9)
        if getattr(self, "sig_fixed", None) is not None:  # amendment S3: sigma_PSF from the exposure's field-model stars
            grids["sig"] = np.array([self.sig_fixed]); p["sig"] = self.sig_fixed
        at_edge = {}
        for it_ in range(2):
            # Huber-like weights from the current solution: pixels beyond 3 sigma of the residual scatter count as 3 sigma
            _, c_ = chi2(p, np.ones_like(d))
            M_ = self.render(allb, p["dx"], p["dt"], p["dk"], p["sig"])[fitpix]
            z = np.abs(d - (c_[0] * M_ + c_[1] + c_[2] * u + c_[3] * v)) * np.sqrt(wgt)
            zs = 3 * max(mad(z), 1.0)
            hub[:] = np.where(z > zs, zs / np.maximum(z, 1e-9), 1.0)
            for q in ("sig", "dx", "dt", "dk", "sig"):
                vals = grids[q]; cs = []
                for vq in vals:
                    pp = dict(p); pp[q] = vq; cs.append(chi2(pp)[0])
                cs = np.array(cs); j = int(np.argmin(cs))
                at_edge[q] = len(vals) > 1 and j in (0, len(vals) - 1)
                if len(vals) == 1:
                    p[q] = vals[0]
                elif 0 < j < len(vals) - 1:
                    y1, y2, y3 = cs[j - 1], cs[j], cs[j + 1]
                    den = y1 - 2 * y2 + y3
                    step = vals[1] - vals[0]
                    p[q] = vals[j] + (0.5 * (y1 - y3) / den * step if den > 0 else 0.0)
                else:
                    p[q] = vals[j]
            log(f"  pass {it_ + 1}: sig {p['sig']:.3f} dx {p['dx']:+.3f} dt {p['dt']:+.3f} dk {p['dk']:+.4f}")
        c2, c = chi2(p)
        p["s"], p["bg"] = float(c[0]), [float(x) for x in c[1:]]
        p["chi2_red"] = c2 / max(fitpix.sum() - 8, 1)
        p["at_edge"] = at_edge
        p["n_fitpix"] = int(fitpix.sum()); p["n_bright"] = len(bright); p["n_ext_excluded"] = len(ext)
        p["frac_downweighted"] = float((hub < 1).mean())
        self.par = p
        return p

    def bgplane(self):
        b = self.par["bg"]; Y, X = np.mgrid[0:self.ny, 0:self.nx]
        return b[0] + b[1] * (X - self.nx / 2) / self.nx + b[2] * (Y - self.ny / 2) / self.ny

    def refit_contaminants(self, log=print):
        p = self.par; S = self.S
        others = [i for i in range(len(S)) if i != self.it]
        mref = S.msel.values
        if os.environ.get("PF_REFIT158"):  # amendment S10: also refit sources with F158 <= 24 (red neighbours faint in F129, e.g. 764's sid 400)
            f158 = S.f_f158.values.astype(float)
            mref = np.fmin(mref, np.where(f158 > 0, -2.5 * np.log10(np.where(f158 > 0, f158, 1.0) * 1e-9 / 3631), np.nan))
        refit = [i for i in others if mref[i] <= 24]
        fixed = [i for i in others if not mref[i] <= 24]
        Mfix = self.render(fixed, p["dx"], p["dt"], p["dk"], p["sig"]) * p["s"]
        cols, rows_, vals = [], [], []
        foot = np.zeros_like(self.good)
        comps = []
        for n, i in enumerate(refit):
            o = self.render_one(i, p["dx"], p["dt"], p["dk"], p["sig"])
            if o is None or len(o[2]) == 0: comps.append(None); continue
            rr, cc, vv = o
            comps.append(o)
            foot[rr, cc] |= vv > 1e-4 * max(vv.max(), 1e-30)
        use = foot & self.good & ~self.tmask
        pix_id = -np.ones((self.ny, self.nx), int); pix_id[use] = np.arange(use.sum())
        keep_src = []
        for n, o in enumerate(comps):
            if o is None: continue
            rr, cc, vv = o
            pid = pix_id[rr, cc]; ok = pid >= 0
            if ok.sum() < 5 or vv[ok].sum() < 0.05 * vv.sum():  # (almost) all of it masked: cannot be refitted, keep at s x SED
                np.add.at(Mfix, (rr, cc), vv * p["s"]); self.n_fixed_masked = getattr(self, "n_fixed_masked", 0) + 1; continue
            snr = np.sqrt(((vv[ok] * p["s"]) ** 2 / self.err[rr[ok], cc[ok]] ** 2).sum())
            if snr < 10:  # too faint to refit: keep at s x catalogue SED
                np.add.at(Mfix, (rr, cc), vv * p["s"]); continue
            j = len(keep_src); keep_src.append(refit[n])
            rows_.append(pid[ok]); cols.append(np.full(ok.sum(), j)); vals.append(vv[ok])
        npix = int(use.sum()); ns = len(keep_src)
        yy, xx = np.nonzero(use)
        A = sp.csr_matrix((np.concatenate(vals) if vals else np.zeros(0), (np.concatenate(rows_) if rows_ else np.zeros(0, int), np.concatenate(cols) if cols else np.zeros(0, int))), shape=(npix, ns))
        Bg = np.c_[np.ones(npix), (xx - self.nx / 2) / self.nx, (yy - self.ny / 2) / self.ny]
        A = sp.hstack([A, sp.csr_matrix(Bg)]).tocsr()
        wv = 1.0 / self.err[use] ** 2
        dvec = self.data[use] - Mfix[use]
        from scipy.optimize import lsq_linear
        sw = np.sqrt(wv)
        Aw = sp.diags(sw) @ A
        lb = np.r_[np.zeros(ns), -np.inf * np.ones(3)]
        c = lsq_linear(Aw, dvec * sw, bounds=(lb, np.inf * np.ones(ns + 3)), method="trf", lsmr_tol="auto", max_iter=500).x
        coef = c[:ns]; bg = c[ns:]
        Mref = np.zeros((self.ny, self.nx))
        for j, i in enumerate(keep_src):
            o = self.render_one(i, p["dx"], p["dt"], p["dk"], p["sig"])
            np.add.at(Mref, (o[0], o[1]), o[2] * coef[j])
        Y, X = np.mgrid[0:self.ny, 0:self.nx]
        self.bg_img = bg[0] + bg[1] * (X - self.nx / 2) / self.nx + bg[2] * (Y - self.ny / 2) / self.ny
        self.model_others = Mfix + Mref + self.bg_img
        self.refit = pd.DataFrame(dict(i=keep_src, sid=S.sid.values[keep_src], cell=S.cell.values[keep_src], msel=S.msel.values[keep_src], coef=coef, ratio=coef / p["s"]))
        r = self.refit.ratio if ns else pd.Series([np.nan])
        log(f"  {getattr(self, 'n_fixed_masked', 0)} sources F<=24 mostly masked -> kept at s x SED; refit {ns} sources F<=24 (trace S/N >= 10) on {npix} px: flux ratio to s x catalogue SED median {np.median(r):.3f}, "
            f"5-95% {np.percentile(r, 5):.2f}-{np.percentile(r, 95):.2f}; {int((r <= 0).sum())} at zero; bg {np.round(bg, 4)}")
        return self.refit

    def edge_centroid(self, i, p):
        return _edge_centroid(self, i, p)

    def star_check(self, log=print):
        p = self.par; S = self.S
        res = []
        for lim in (20.0, 21.0):
            # amendment S2: check stars compact, unsaturated (F129 >= 16), all five bands measured, detected in >= 40 visits
            cand = [i for i in range(len(S)) if i != self.it and 16 <= S.msel[i] <= lim and np.nan_to_num(S.r50_158[i], nan=1) <= 0.17
                    and S.nb[i] == 5 and S.ndet[i] >= 40]
            full = []
            for i in cand:
                ys, xc, rate, lam, sg = self.rows_of(i, p["dx"], p["dt"], p["dk"], p["sig"])
                # blue edge (largest y with signal) and the 80 rows redward of it inside the tile, 45 px from the tile sides
                pos = ys[rate > 0.02 * rate.max()]
                yb = pos.max()
                if yb < self.Y1 - 30 and yb - 80 >= self.Y0 and xc.min() > self.X0 + 45 and xc.max() < self.X1 - 45:
                    full.append(i)
            if len(full) >= 3 or lim == 21.0: break
        for i in full:
            o = self.render_one(i, p["dx"], p["dt"], p["dk"], p["sig"])
            Mi = np.zeros((self.ny, self.nx)); np.add.at(Mi, (o[0], o[1]), o[2])
            ci = float(self.refit.coef[self.refit.i == i].iloc[0]) if (self.refit.i == i).any() else p["s"]
            Mi *= ci
            clean = self.data - (self.model_others - Mi)
            ys, xc, rate, lam, sg = self.rows_of(i, p["dx"], p["dt"], p["dk"], p["sig"])
            inr = (ys >= self.Y0) & (ys < self.Y1)
            ys, xc, rate = ys[inr], xc[inr], rate[inr]
            cen, prof_d, prof_m, tt = [], [], [], []
            for y_, x_, rt in zip(ys, xc, rate):
                c = int(round(x_)) - self.X0; row = clean[y_ - self.Y0]; mrow = Mi[y_ - self.Y0]
                if c - 3 < 0 or c + 4 > self.nx: continue
                v = row[c - 3:c + 4]; mv = mrow[c - 3:c + 4]
                tt.append(-(y_ - S.y0[i]))
                prof_d.append(np.nansum(v) if np.isfinite(v).sum() == 7 else np.nan); prof_m.append(mv.sum())
                vp = np.clip(v, 0, None)
                cen.append(((np.arange(-3, 4) + c + self.X0) * vp).sum() / vp.sum() - x_ if (np.isfinite(v).all() and rt > 0.3 * rate.max() and vp.sum() > 0) else np.nan)
            tt = np.array(tt); prof_d = np.array(prof_d); prof_m = np.array(prof_m)
            # amendment S6: both edges are searched near the tile solution's edge (field model + dt); the free search took the
            # first row above 30% of the 95th percentile, which lies ~40 rows redward for spectra that keep rising
            t_sol = S.t_blue[i] + p["dt"]
            tb_m = edge50(tt, prof_m, near=t_sol); tb_d = edge50(tt, prof_d, near=t_sol)
            res.append(dict(sid=int(S.sid[i]), cell=str(S.cell[i]), m=float(S.msel[i]), dx_med=float(np.nanmedian(cen)), dt_edge=float(tb_d - tb_m)))
        self.self_check = self.edge_centroid(self.it, p) if not self.blinded[self.tmask].any() else None
        R = pd.DataFrame(res)
        ok = len(R) > 0
        out = dict(maglim=lim, n=len(R), med_abs_dx=float(np.nanmedian(np.abs(R.dx_med))) if ok else np.nan,
                   med_abs_dt=float(np.nanmedian(np.abs(R.dt_edge))) if ok else np.nan, stars=res)
        log(f"  star check (F129 <= {lim:.0f}): {len(R)} stars; median |dx| {out['med_abs_dx']:.2f} px, median |dt| {out['med_abs_dt']:.2f} rows")
        return out


def _edge_centroid(T, i, p):
    """Blue-edge offset (data - model, rows; both searched near the tile solution) and median centroid offset (px) of
    source i, on the data minus all other sources (amendment S6; used for the pseudo-targets' self-check)."""
    S = T.S
    o = T.render_one(i, p["dx"], p["dt"], p["dk"], p["sig"])
    Mi = np.zeros((T.ny, T.nx)); np.add.at(Mi, (o[0], o[1]), o[2] * p["s"])
    clean = T.data - T.model_others
    ys, xc, rate, lam, sg = T.rows_of(i, p["dx"], p["dt"], p["dk"], p["sig"])
    inr = (ys >= T.Y0) & (ys < T.Y1)
    ys, xc, rate = ys[inr], xc[inr], rate[inr]
    tt, pd_, pm, cen = [], [], [], []
    for y_, x_, rt in zip(ys, xc, rate):
        c = int(round(x_)) - T.X0
        if c - 3 < 0 or c + 4 > T.nx: continue
        v = clean[y_ - T.Y0, c - 3:c + 4]; mv = Mi[y_ - T.Y0, c - 3:c + 4]
        tt.append(-(y_ - S.y0[i])); pd_.append(np.nansum(v) if np.isfinite(v).sum() == 7 else np.nan); pm.append(mv.sum())
        vp = np.clip(v, 0, None)
        cen.append(((np.arange(-3, 4) + c + T.X0) * vp).sum() / vp.sum() - x_ if (np.isfinite(v).all() and rt > 0.3 * rate.max() and vp.sum() > 0) else np.nan)
    tt, pd_, pm = map(np.array, (tt, pd_, pm))
    t_sol = S.t_blue[i] + p["dt"]
    return dict(dt_edge=float(edge50(tt, pd_, near=t_sol) - edge50(tt, pm, near=t_sol)), dx_med=float(np.nanmedian(cen)) if len(cen) else np.nan)


def edge50(t, prof, near=None):
    """Blue 50% edge: plateau = median of the 20 rows from 10 to 30 rows redward of the first row above 30% of the
    profile maximum (or, with near=, of the model edge row); outside level = median 30-10 rows blueward; linear
    interpolation of the half crossing within +-15 rows."""
    o = np.argsort(t); t, prof = t[o], prof[o]
    ok = np.isfinite(prof)
    if ok.sum() < 40: return np.nan
    if near is not None and np.isfinite(near):
        t0 = near
    else:
        mx = np.nanpercentile(prof, 95)
        j = np.where(ok & (prof > 0.3 * mx))[0]
        if len(j) == 0: return np.nan
        t0 = t[j[0]]
    hi = np.nanmedian(prof[(t >= t0 + 10) & (t <= t0 + 30)]); lo = np.nanmedian(prof[(t >= t0 - 30) & (t <= t0 - 10)])
    half = 0.5 * (hi + lo)
    w = np.where((t >= t0 - 15) & (t <= t0 + 15))[0]
    for a_, b_ in zip(w[:-1], w[1:]):
        if np.isfinite(prof[a_]) and np.isfinite(prof[b_]) and prof[a_] < half <= prof[b_]:
            return t[a_] + (half - prof[a_]) / (prof[b_] - prof[a_]) * (t[b_] - t[a_])
    return np.nan


def tile_pass(p, sc):
    reasons = []
    if abs(p["dx"]) > 1: reasons.append("dx")
    if abs(p["dt"]) > 1.5: reasons.append("dt")
    if abs(p["dk"]) > 0.005: reasons.append("dk")
    if any(p["at_edge"].values()): reasons.append("edge:" + ",".join(k for k, v in p["at_edge"].items() if v))
    if sc["n"] > 0:
        if not sc["med_abs_dx"] <= 1: reasons.append("star_dx")
        if not sc["med_abs_dt"] <= 1.5: reasons.append("star_dt")
    return len(reasons) == 0, reasons


def target_coords(name):
    """A final candidate's name, or '<cell>_<sid>' of any pf/sources.parquet source (pseudo-candidates)."""
    C = pd.read_csv("pf/candidates_final.csv").set_index("name")
    if name in C.index:
        return float(C.loc[name].ra), float(C.loc[name].dec), None
    cell, sid = name.rsplit("_", 1)
    S = pd.read_parquet("pf/sources.parquet", columns=["sid", "ra", "dec", "cell"])
    r = S[(S.cell == cell) & (S.sid == int(sid))].iloc[0]
    return float(r.ra), float(r.dec), None


def star_sigma(exp):
    """Median cross-dispersion sigma of the exposure's isolated field-model stars (pf_spec_width.py outputs)."""
    import glob
    pat = os.environ.get("PF_WIDTHS", "pf/spec311/fm_p*_widths.csv")  # 515/764 (amendment S10): pf/spec2/fm_p*_widths.csv
    for f in glob.glob(pat):
        W = pd.read_csv(f)
        if (W.exp == exp).any():
            return float(W[W.exp == exp].sigma.median())
    if "PF_WIDTHS" in os.environ:
        raise RuntimeError(f"no star width for {exp} in {pat} (S10: sigma_PSF must be fixed, never fitted)")
    return None


def process(name, outdir, spec, blind_names=(), log=print, inject=None):
    """inject: dict(ra, dec, fnu=callable(lam_nm)->nJy or None (blank), bands=[5 nJy], base=<tile json of the same exposure>)."""
    if inject is not None:
        return process_inject(name, outdir, spec, blind_names, log, inject)
    ra, de, sid = target_coords(name)
    if blind_names == ("ALL",) or list(blind_names) == ["ALL"]:
        blind_names = list(pd.read_csv("pf/candidates_final.csv").name)
    blind = [target_coords(b)[:2] for b in blind_names]
    npz, wcsf, fmf = spec.split(":")
    os.makedirs(outdir, exist_ok=True)
    T = Tile(npz, wcsf, fmf, ra, de, target_sid=sid, blind=blind)
    T.sig_fixed = star_sigma(T.exp)
    log(f"  sigma_PSF fixed to the stars' median {T.sig_fixed}")
    log(f"{T.exp}: target {name} x0 {T.x0:.1f} y0 {T.y0:.1f}; tile x {T.X0}-{T.X1} y {T.Y0}-{T.Y1}; {len(T.S)} sources reach the tile "
        f"({int((T.S.msel <= 23).sum())} <= 23, {int((T.S.msel <= 24).sum())} <= 24); blinded px {int(T.blinded.sum())}")
    p = T.fit_geometry(log)
    T.refit_contaminants(log)
    sc = T.star_check(log)
    ok, why = tile_pass(p, sc)
    log(f"  TILE {'PASS' if ok else 'FAIL'} {why}; s {p['s']:.4f}; reduced chi2 (fit pixels) {p['chi2_red']:.2f}")
    # target geometry and predicted (catalogue-SED) signal
    ys, xc, rate, lam, sg = T.rows_of(T.it, p["dx"], p["dt"], p["dk"], p["sig"])
    tag = f"{outdir}/{T.exp}"
    np.savez_compressed(tag + "_tile.npz", data=T.data.astype(np.float32), err=T.err.astype(np.float32), good=T.good,
                        model_others=T.model_others.astype(np.float32), bg=T.bg_img.astype(np.float32), tmask=T.tmask, blinded=T.blinded,
                        origin=np.array([T.X0, T.Y0]), t_y=ys, t_xc=xc, t_rate=rate * p["s"], t_lam=lam, t_sig=sg,
                        t_dlamdt=(T.S.k[T.it] + p["dk"]) * Dlam(lam))
    meta = dict(exp=T.exp, sca=T.sca, target=name, x0=T.x0, y0=T.y0, par={k: (v if not isinstance(v, np.generic) else float(v)) for k, v in p.items()},
                star_check=sc, self_check=T.self_check, tile_pass=ok, fail_reasons=why, blind=list(blind_names), n_sources=len(T.S))
    json.dump(meta, open(tag + "_tile.json", "w"), indent=1, default=float)
    T.refit.to_csv(tag + "_refit.csv", index=False)
    diag(T, tag + "_tile.png")
    return T, meta


def process_inject(name, outdir, spec, blind_names, log, inj):
    if list(blind_names) == ["ALL"]:
        blind_names = list(pd.read_csv("pf/candidates_final.csv").name)
    blind = [target_coords(b)[:2] for b in blind_names]
    npz, wcsf, fmf = spec.split(":")
    os.makedirs(outdir, exist_ok=True)
    fl = inj["bands"]
    extra = dict(sid=-1, ra=inj["ra"], dec=inj["dec"], r50_158=0.12, cell="inj", ndet=99, nb=5, sig_src=0.0,
                 **{f"f_{b}": v for b, v in zip(BANDS, fl)})
    extra["m129"] = -2.5 * np.log10(fl[2] * 1e-9 / 3631); extra["mbest"] = extra["m129"]; extra["msel"] = extra["m129"]
    T = Tile(npz, wcsf, fmf, inj["ra"], inj["dec"], blind=blind, extra=extra)
    base = json.load(open(inj["base"]))["par"]
    if inj["fnu"] is not None:
        o = T.render_one(T.it, base["dx"], base["dt"], base["dk"], base["sig"], fl=inj["fnu"])
        img = np.zeros((T.ny, T.nx)); np.add.at(img, (o[0], o[1]), o[2] * base["s"])
        T.data = T.data + img
    T.sig_fixed = star_sigma(T.exp)
    log(f"{T.exp}: injection {name} at {inj['ra']:.6f} {inj['dec']:.6f} -> x0 {T.x0:.1f} y0 {T.y0:.1f}; sigma fixed {T.sig_fixed}")
    p = T.fit_geometry(log); T.refit_contaminants(log); sc = T.star_check(log)
    ok, why = tile_pass(p, sc)
    ys, xc, rate, lam, sg = T.rows_of(T.it, p["dx"], p["dt"], p["dk"], p["sig"])
    tag = f"{outdir}/{T.exp}"
    np.savez_compressed(tag + "_tile.npz", data=T.data.astype(np.float32), err=T.err.astype(np.float32), good=T.good,
                        model_others=T.model_others.astype(np.float32), bg=T.bg_img.astype(np.float32), tmask=T.tmask, blinded=T.blinded,
                        origin=np.array([T.X0, T.Y0]), t_y=ys, t_xc=xc, t_rate=rate * p["s"], t_lam=lam, t_sig=sg,
                        t_dlamdt=(T.S.k[T.it] + p["dk"]) * Dlam(lam))
    json.dump(dict(exp=T.exp, sca=T.sca, target=name, x0=T.x0, y0=T.y0, par=p, star_check=sc, self_check=T.self_check, tile_pass=ok, fail_reasons=why,
                   blind=list(blind_names), injected=inj["fnu"] is not None), open(tag + "_tile.json", "w"), indent=1, default=float)
    return T, ok


def diag(T, png):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    d = np.where(T.good | T.blinded, T.data, np.nan); m = T.model_others; r = d - m
    for a in (d, m, r): a[T.blinded] = np.nan
    s = mad(r[T.good]) if T.good.any() else 1
    fig, ax = plt.subplots(1, 3, figsize=(12, 7), sharey=True)
    for a_, im, ttl in zip(ax, (d - T.bg_img, m - T.bg_img, r), ("data - bg", "model (all but target)", "residual")):
        a_.imshow(im, origin="lower", cmap="gray_r", vmin=-3 * s, vmax=10 * s, aspect="auto", interpolation="nearest")
        a_.set_title(ttl, fontsize=9)
    for i in range(len(T.S)):
        if i == T.it or T.S.msel[i] > 24: continue
        ys, xc, rate, lam, sg = T.rows_of(i, T.par["dx"], T.par["dt"], T.par["dk"], T.par["sig"])
        yb = ys[rate > 0.02 * rate.max()].max()
        if T.Y0 <= yb < T.Y1:
            ax[2].plot(xc[ys == yb] - T.X0, yb - T.Y0, "r+" if T.S.msel[i] <= 23 else "c+", ms=5, mew=0.6)
    fig.suptitle(f"{T.exp} target {T.x0:.0f},{T.y0:.0f} (blinded trace shown blank); + = blue end of catalogue sources (red <= 23, cyan 23-24)", fontsize=9)
    plt.tight_layout(); plt.savefig(png, dpi=70); plt.close(fig)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    blind = []
    for a in sys.argv[1:]:
        if a.startswith("--blind="): blind = [b for b in a[8:].split(",") if b]
    name, outdir = args[0], args[1]
    for spec in args[2:]:
        process(name, outdir, spec, blind)

"""Injection controls (ii), (iii), (v) of pf/PLAN.md amendment S5.
  select <out.csv> <specs file>: candidate positions on a 0.25" grid 4-10" from the target (311) such that, in every listed
      exposure, the injected trace +-60 px and its rows t_blue-40 .. t_red+40 are on the array (>= 4 px from the edges), the
      trace centre is >= 25 px across from every candidate's trace where rows overlap, and no pf/sources.parquet source lies
      within 1"; score = sum over exposures of |profile-weighted subtracted model (others, without background)| along the
      rows 750-1850 nm, read from the target's own tiles; the 3 lowest-score positions >= 2" apart are kept.
  one <kind> <k> <npz:wcs:fm> <positions.csv>: one tile fit with injection (kind T5, M5, L5 = SpeX standard; flat = flat
      f_nu; blank = nothing injected), template scaled so its synthetic F129 equals the target's catalogue F129; the
      injected position gets a catalogue entry with the template's synthetic five-band fluxes; the tile solution of the
      target's own tile of the same exposure (dx, dt, dk, sigma, s) renders the injection.
  analyse <positions.csv> <out prefix>: extraction (pf_spec_extract, tiles that pass), classification (pf_spec_classify),
      and the zero-flux chi^2 of the blank extractions (iii).
Templates: f_nu = f_lambda lambda^2 from pf/spex, 0 outside the SpeX range; synthetic band fluxes photon-weighted
(int f_nu A / lam / int A / lam) with the SCA's Roman effective-area curves."""
import sys, os, glob, json, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from astropy.io import fits
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pf_spec_fm as F

TARGET = os.environ.get("PF_TARGET", "261p72x41y66_311")  # amendment S10: set per candidate
TILEDIR = os.environ.get("PF_TILEDIR", "pf/spec311/tiles")
OUT = os.environ.get("PF_INJOUT", "pf/spec311/inject")
DIM_SNR = {k: float(v) for k, v in (x.split(":") for x in os.environ.get("PF_DIM_SNR", "1084:13.2,1088:7.0").split(","))}


def template(kind):
    if kind == "flat":
        return lambda lam: np.ones_like(np.asarray(lam, float))
    if kind == "blank":
        kind = "T5"
    STD = pd.read_csv("pf/spex/standards.csv").set_index("SPT")
    d = fits.open(f"pf/spex/{STD.loc[kind + '.0'].FILENAME}.gz")[0].data
    w, f = d[0] * 1000.0, d[1]; ok = np.isfinite(w) & np.isfinite(f); w, f = w[ok], f[ok]
    fn = f * w ** 2
    return lambda lam: np.interp(lam, w, fn, left=0.0, right=0.0)


def bands_of(fun, sca):
    det = F.Detector(sca)
    return np.array([np.trapezoid(fun(det.wl) * det.bandA[b] / det.wl, det.wl) / np.trapezoid(det.bandA[b] / det.wl, det.wl) for b in F.BANDS])


def scaled(kind, sca):
    fun = template(kind)
    S = pd.read_parquet("pf/sources.parquet", columns=["cell", "sid", "f_f129"])
    cell, sid = TARGET.rsplit("_", 1)
    f129 = float(S[(S.cell == cell) & (S.sid == int(sid))].f_f129.iloc[0])
    b = bands_of(fun, sca)
    a = f129 / b[2]
    return (lambda lam, fun=fun, a=a: a * fun(lam)), a * b


def select(out, specfile):
    import asdf
    specs = [l.strip() for l in open(specfile) if l.strip()]
    ra0, de0, _ = F.target_coords(TARGET)
    cd = np.cos(np.radians(de0))
    g = np.arange(-10, 10.001, 0.25)
    GX, GY = np.meshgrid(g, g); R = np.hypot(GX, GY); m = (R >= 4) & (R <= 10)
    ra = ra0 + GX[m] / 3600 / cd; de = de0 + GY[m] / 3600
    S = pd.read_parquet("pf/sources.parquet", columns=["ra", "dec"])
    S = S[(np.abs(S.dec - de0) < 0.004) & (np.abs(S.ra - ra0) * cd < 0.004)]
    dmin = np.array([np.min(np.hypot((S.ra.values - a) * cd, S.dec.values - d)) * 3600 for a, d in zip(ra, de)])
    ok = dmin >= 1.0
    score = np.zeros(len(ra))
    C = pd.read_csv("pf/candidates_final.csv")
    for spec in specs:
        npz, wcsf, fmf = spec.split(":"); exp = os.path.basename(npz)[:-4]
        fm = F.FieldModel(fmf)
        with asdf.open(wcsf) as af: w = af.tree["roman"]["wcs_l2"]
        x0, y0 = w.invert(ra, de, with_bounding_box=False)
        cx, cy = w.invert(C.ra.values, C.dec.values, with_bounding_box=False)
        L = lambda k: (F.P(fm.lr) - F.P(fm.lb)) / k
        a, tb, k = fm("a", x0, y0, exp), fm("t_blue", x0, y0, exp), fm("k", x0, y0, exp)
        xt = x0 + a; ylo, yhi = y0 - (tb + L(k) + 40), y0 - (tb - 40)
        ok &= (xt - 60 >= 4) & (xt + 60 <= 4091) & (ylo >= 4) & (yhi <= 4091)
        ca, ctb, ck = fm("a", cx, cy, exp), fm("t_blue", cx, cy, exp), fm("k", cx, cy, exp)
        cxt = cx + ca; clo, chi = cy - (ctb + L(ck) + 40), cy - (ctb - 40)
        for j in range(len(C)):
            ov = (np.minimum(yhi, chi[j]) > np.maximum(ylo, clo[j]))
            ok &= ~(ov & (np.abs(cxt[j] - xt) < 25))
        Z = np.load(os.path.join(TILEDIR, exp + "_tile.npz"))
        Cm = (Z["model_others"] - Z["bg"]).astype(float); X0, Y0 = Z["origin"]
        b = fm("b", x0, y0, exp)
        for n in np.where(ok)[0]:
            rows = np.arange(int(y0[n] - (tb[n] + L(k[n]))), int(y0[n] - tb[n]) + 1)
            xc = xt[n] + b[n] * (rows - y0[n])
            rr = rows - Y0; cc = np.round(xc).astype(int) - X0
            inn = (rr >= 0) & (rr < Cm.shape[0]) & (cc - 2 >= 0) & (cc + 3 <= Cm.shape[1])
            score[n] += sum(abs(Cm[r_, c_ - 2:c_ + 3].sum()) for r_, c_ in zip(rr[inn], cc[inn]))
            if inn.mean() < 0.9: score[n] += 1e9  # outside the target's tile: cannot be scored
    idx = [i for i in np.argsort(score) if ok[i]]
    keep = []
    for i in idx:
        if all(np.hypot((ra[i] - ra[j]) * cd, de[i] - de[j]) * 3600 >= 2 for j in keep): keep.append(i)
        if len(keep) == 3: break
    # amendment S7: 3 more positions with the target's own contamination score (nearest in score), >= 2" from all kept
    s_t = float(os.environ.get("TARGET_SCORE", "nan"))
    if np.isfinite(s_t):
        for i in [i for i in np.argsort(np.abs(score - s_t)) if ok[i]]:
            if all(np.hypot((ra[i] - ra[j]) * cd, de[i] - de[j]) * 3600 >= 2 for j in keep): keep.append(i)
            if len(keep) == 6: break
    O = pd.DataFrame(dict(k=range(len(keep)), ra=ra[keep], dec=de[keep], dx_arcsec=GX[m][keep], dy_arcsec=GY[m][keep], score=score[keep], nearest_src=dmin[keep]))
    O.to_csv(out, index=False)
    print(f"{int(ok.sum())} admissible grid positions of {len(ra)}; score percentiles 0,5,25,50,75: {np.percentile(score[ok], [0, 5, 25, 50, 75]).round(3)}; n score==0: {int((score[ok] == 0).sum())}; kept:"); print(O.round(3).to_string(index=False))


def target_score(specfile):
    """S7 contamination score at the target itself (same metric as `select`; model of other sources only, no target pixel)."""
    import asdf
    ra0, de0, _ = F.target_coords(TARGET); tot = 0.0
    for spec in [l.strip() for l in open(specfile) if l.strip()]:
        npz, wcsf, fmf = spec.split(":"); exp = os.path.basename(npz)[:-4]
        fm = F.FieldModel(fmf)
        with asdf.open(wcsf) as af: w = af.tree["roman"]["wcs_l2"]
        x0, y0 = w.invert(ra0, de0, with_bounding_box=False)
        L = (F.P(fm.lr) - F.P(fm.lb)) / fm("k", x0, y0, exp)
        a, tb, b = fm("a", x0, y0, exp), fm("t_blue", x0, y0, exp), fm("b", x0, y0, exp)
        Z = np.load(os.path.join(TILEDIR, exp + "_tile.npz"))
        Cm = (Z["model_others"] - Z["bg"]).astype(float); X0, Y0 = Z["origin"]
        rows = np.arange(int(y0 - (tb + L)), int(y0 - tb) + 1)
        xc = x0 + a + b * (rows - y0)
        rr = rows - Y0; cc = np.round(xc).astype(int) - X0
        inn = (rr >= 0) & (rr < Cm.shape[0]) & (cc - 2 >= 0) & (cc + 3 <= Cm.shape[1])
        s = sum(abs(Cm[r_, c_ - 2:c_ + 3].sum()) for r_, c_ in zip(rr[inn], cc[inn])); tot += s
        print(f"  {exp}: {s:.3f} (rows in tile {inn.mean():.2f})")
    print(f"TARGET_SCORE {TARGET} {tot:.3f}")


def one(kind, k, spec, posf):
    P = pd.read_csv(posf).set_index("k").loc[int(k)]
    npz = spec.split(":")[0]; exp = os.path.basename(npz)[:-4]
    sca = int(exp.split("_wfi")[1][:2])
    if kind.endswith("d"):  # amendment S8 (ii-b): dimmed to 311's measured S/N, from the full-brightness run at this position
        Sm = pd.read_csv(os.path.join(OUT, "summary.csv"))
        r = Sm[(Sm.kind == kind[:-1]) & (Sm.k == int(k))].iloc[0]
        sn = dict(x.split(":") for x in r.snr.split(";"))
        fac = min([1.0] + [DIM_SNR[rl] / float(sn[rl]) for rl in DIM_SNR if rl in sn])  # S10: capped at 1 (never brightened; 311's factors were all < 1)
        f0, b0 = scaled(kind[:-1], sca)
        fun, bands = (lambda lam, f0=f0, fac=fac: fac * f0(lam)), fac * b0
        print(f"dimmed {kind[:-1]} at p{k} by {fac:.3f}")
    else:
        fun, bands = scaled(kind, sca)
    inj = dict(ra=float(P.ra), dec=float(P.dec), fnu=None if kind == "blank" else fun, bands=list(bands),
               base=os.path.join(TILEDIR, exp + "_tile.json"))
    outdir = os.path.join(OUT, f"{kind}_p{k}")
    F.process(f"inj_{kind}_p{k}", outdir, spec, ["ALL"], log=print, inject=inj)


def analyse(posf, prefix, only=None):
    import pf_spec_extract as X, pf_spec_classify as K
    rows = []
    for d in sorted(x for x in glob.glob(os.path.join(OUT, "*_p*")) if os.path.isdir(x)):
        kind, k = os.path.basename(d).rsplit("_p", 1)
        if only is not None and kind not in only: continue
        tj = sorted(glob.glob(os.path.join(d, "*_tile.json")))
        use = [json.load(open(f))["exp"] for f in tj if json.load(open(f))["tile_pass"]]
        res, tot = X.run(d, os.path.join(d, "ext"), use=use, log=lambda *a: None)
        snr = {rl: v["snr"] for rl, v in res.items()}
        R = K.fit({rl: v["comb"] for rl, v in res.items()}, 25.0, snr)
        a = R["scopes"]["all"]
        extra = {}
        if kind.endswith("d"):  # (ii-b): also with the injected standard removed from the template set
            Rx = K.fit({rl: v["comb"] for rl, v in res.items()}, 25.0, snr, exclude=(kind[:-1] + ".0",))
            ax = Rx["scopes"]["all"]
            extra = dict(excl_decision=Rx["decision"], excl_best=ax["best"], excl_best_T=ax["best_T"], excl_dchi=round(ax["dchi_nonT_minus_T"], 1))
        chi0 = {}
        for rl, v in res.items():
            C = v["comb"]; C = C[(C.lam >= 950) & (C.lam <= 1750) & np.isfinite(C.f) & (C.sig > 0)]
            chi0[rl] = (float(((C.f / C.sig) ** 2).sum()), len(C))
        rows.append(dict(kind=kind, k=int(k), n_tiles=len(tj), n_pass=len(use), decision=R["decision"], best=a["best"], best_T=a["best_T"],
                         T_range="-".join(a["T_range"]), best_nonT=a["best_nonT"], dchi=round(a["dchi_nonT_minus_T"], 1), red_chi2=round(a["red_chi2"], 2),
                         per_roll_best=";".join(f"{rl}:{R['scopes'][rl]['best']}" for rl in res), snr=";".join(f"{rl}:{s:.1f}" for rl, s in snr.items()),
                         chi2_zero=";".join(f"{rl}:{c:.0f}/{n}" for rl, (c, n) in chi0.items()), **extra))
    O = pd.DataFrame(rows); O.to_csv(prefix + ".csv", index=False)
    pd.set_option("display.width", 250); print(O.to_string(index=False))


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "select": select(sys.argv[2], sys.argv[3])
    elif cmd == "score": target_score(sys.argv[2])
    elif cmd == "one": one(*sys.argv[2:6])
    elif cmd == "analyse": analyse(sys.argv[2], sys.argv[3], sys.argv[4].split(",") if len(sys.argv) > 4 else None)

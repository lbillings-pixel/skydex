"""Template classification of combined prism spectra (pf/PLAN.md "SPECTRA FULL EXTRACTION" step 6, frozen decision rule).
Templates: SpeX prism standards M0-T9 (pf/spex/standards.csv); alternatives: the emission-line galaxy models of
pf/contam_sed_grid.npz that pass C1-C4 of pf/rule.json (spectra regenerated with the same recipe as pf_contam_sed.py:
power-law continuum, 4000 A break, Calzetti dust, the same nine lines with the same EW ratios), and z = 6.5-7.5 quasars
(f_nu ~ lambda^0.5, no flux below 1216 (1 + z) A; step 0.05). Every template is put on the data's bins: f_nu, smoothed by a
Gaussian of 1 row (sigma_lambda = half the 2-row bin width) and averaged over the bin. Lines go into the continuum as
EW_obs x f_lambda(line) spread over one row. Fit range 950-1750 nm; free normalisation per roll; chi^2 rescaled by the
best fit's reduced chi^2 when that exceeds 1.
Decision: "T" if the best of all templates is a T standard in the rolls combined AND in each roll whose own S/N >= 5,
and best non-T minus best T >= DCHI (25 unless raised by the null controls); type = best T, range where rescaled
delta chi^2 <= 4; "not T" if a non-T template is better than every T by >= DCHI; else "inconclusive". Burgasser (2006)
H2O-J, CH4-J, H2O-H, CH4-H (f_lambda) are reported for the combined spectrum (inverse-variance mean of the rolls after
normalising each to the best T fit).
Usage: python -I pf_spec_classify.py <roll csv> [<roll csv> ...] [--snr=<roll>:<S/N>,...] [--dchi=25]"""
import sys, os, json, itertools, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
LO, HI = 950.0, 1750.0
_cache = {}


def spex():
    if "spex" in _cache: return _cache["spex"]
    STD = pd.read_csv("pf/spex/standards.csv"); out = {}
    for r in STD.itertuples():
        d = fits.open(f"pf/spex/{r.FILENAME}.gz")[0].data
        w, f = d[0] * 1000.0, d[1]; ok = np.isfinite(w) & np.isfinite(f)
        w, f = w[ok], f[ok]
        out[r.SPT] = ("std", w, f * w ** 2)  # f_nu up to a constant
    _cache["spex"] = out
    return out


def calz(lam):
    x = 1 / lam
    k = np.where(lam >= 0.63, 2.659 * (-1.857 + 1.040 * x) + 4.05, 2.659 * (-2.156 + 1.509 * x - 0.198 * x ** 2 + 0.011 * x ** 3) + 4.05)
    return np.clip(k, 0, None)


GL = [(0.3727, "e", 0.2), (0.4861, "e", 0.15), (0.4959, "e", 0.33), (0.5007, "e", 1.0), (0.6563, "r", 1.0), (0.9069, "e", 0.03),
      (0.9531, "e", 0.07), (1.0830, "e", 0.05), (1.2818, "r", 0.08)]


def galaxy_params():
    if "gp" in _cache: return _cache["gp"]
    Z = np.load("pf/contam_sed_grid.npz"); R = json.load(open("pf/rule.json"))
    G, GP = Z["G"], Z["GP"]
    ok = (G[:, 0] <= R["c129_158_max"]) & (G[:, 1] <= R["c158_184_max"]) & (G[:, 2] >= R["c106_129_min"]) & (G[:, 3] >= R["c087_129_min"])
    _cache["gp"] = GP[ok]
    return GP[ok]


def galaxy_rows(p, lam_rows, dlam_rows):
    """f_nu per row (arbitrary units) for galaxy parameters p = (z, beta, D, Av, E, r)."""
    z, beta, D, Av, E, r = p
    w = lam_rows / 1000.0; lr = w / (1 + z)
    fnu_c = lr ** (beta + 2) * np.where(lr < 0.4, 1 / D, 1.0) * 10 ** (-0.4 * Av / 4.05 * calz(np.clip(lr, 0.12, 2.2)))
    flam = fnu_c / w ** 2
    for l0, kind, frac in GL:
        lo = l0 * (1 + z)
        j = np.argmin(np.abs(w - lo))
        if abs(w[j] - lo) > dlam_rows[j] / 1000.0: continue
        lrl = l0
        fl_line = (lrl ** (beta + 2) * (1 / D if lrl < 0.4 else 1.0) * 10 ** (-0.4 * Av / 4.05 * calz(np.clip(lrl, 0.12, 2.2)))) / lo ** 2
        ew = E * frac * (r if kind == "r" else 1.0) * 1e-4 * (1 + z)  # micron
        flam[j] += ew * fl_line / (dlam_rows[j] / 1000.0)
    return flam * w ** 2


def binned(lam_b, f_func_rows):
    """Template on the data bins: rows at half-bin spacing, 1-row Gaussian smoothing, 2-row average."""
    lam_b = np.asarray(lam_b)
    dl_bin = np.gradient(lam_b)
    # rows: 2 per bin
    rows = np.sort(np.r_[lam_b - dl_bin / 4, lam_b + dl_bin / 4])
    drow = np.gradient(rows)
    fr = f_func_rows(rows, drow)
    # smoothing in row index space (sigma 1 row)
    k = np.exp(-0.5 * (np.arange(-4, 5) / 1.0) ** 2); k /= k.sum()
    frs = np.convolve(np.pad(fr, 4, mode="edge"), k, mode="same")[4:-4]
    return 0.5 * (frs[0::2] + frs[1::2])


def templates(lam_b):
    T = {}
    for spt, (_, w, fn) in spex().items():
        T[spt] = binned(lam_b, lambda rows, dr, w=w, fn=fn: np.interp(rows, w, fn, left=np.nan, right=np.nan))
    for i, p in enumerate(galaxy_params()):
        T[f"gal{i}:z{p[0]:.2f}"] = binned(lam_b, lambda rows, dr, p=p: galaxy_rows(p, rows, dr))
    for z in np.round(np.arange(6.5, 7.501, 0.05), 2):
        T[f"qso:z{z:.2f}"] = binned(lam_b, lambda rows, dr, z=z: np.where(rows >= 121.6 * (1 + z), (rows / 1000.0) ** 0.5, 0.0))
    return T


def fit(rolls, dchi=25.0, snr=None, log=print, exclude=()):
    """rolls: {roll: DataFrame(lam, f, sig)}. Returns dict with decision and details."""
    D = {}
    for rl, C in rolls.items():
        C = C[(C.lam >= LO) & (C.lam <= HI) & np.isfinite(C.f) & np.isfinite(C.sig) & (C.sig > 0)]
        D[rl] = (C.lam.values, C.f.values, C.sig.values, templates(C.lam.values))
    names = [n for n in next(iter(D.values()))[3].keys() if n not in exclude]

    def chi_one(rl, n):
        lam, f, s, T = D[rl]; t = T[n]
        ok = np.isfinite(t)
        if ok.sum() < 10 or not np.any(t[ok] != 0): return np.inf, 0, 0
        w = 1 / s[ok] ** 2
        a = (w * f[ok] * t[ok]).sum() / (w * t[ok] ** 2).sum()
        return float((w * (f[ok] - a * t[ok]) ** 2).sum()), int(ok.sum()), a

    chi = {}
    for rl in D:
        for n in names:
            chi[(rl, n)] = chi_one(rl, n)
    res = {}
    for scope in ["all"] + list(D):
        rls = list(D) if scope == "all" else [scope]
        tot = {n: sum(chi[(rl, n)][0] for rl in rls) for n in names}
        npts = {n: sum(chi[(rl, n)][1] for rl in rls) for n in names}
        best = min(tot, key=tot.get)
        dof = max(npts[best] - len(rls), 1)
        red = tot[best] / dof; scale = max(red, 1.0)
        resc = {n: tot[n] / scale for n in names}
        isT = lambda n: n.startswith("T")
        bT = min((n for n in names if isT(n)), key=resc.get)
        bN = min((n for n in names if not isT(n)), key=resc.get)
        rng = sorted((n for n in names if isT(n) and resc[n] - resc[bT] <= 4), key=lambda n: float(n[1:]))
        res[scope] = dict(best=best, red_chi2=red, best_T=bT, best_nonT=bN, dchi_nonT_minus_T=resc[bN] - resc[bT],
                          T_range=(rng[0], rng[-1]), chi2_bestT=resc[bT], chi2_bestnonT=resc[bN], npts=npts[best],
                          best_std_nonT=min((n for n in names if n[0] in "ML"), key=resc.get))
    good_rolls = [rl for rl in D if snr is None or snr.get(rl, 0) >= 5]
    a = res["all"]
    if a["best"].startswith("T") and all(res[rl]["best"].startswith("T") for rl in good_rolls) and a["dchi_nonT_minus_T"] >= dchi:
        dec = "T"
    elif a["dchi_nonT_minus_T"] <= -dchi:
        dec = "not T"
    else:
        dec = "inconclusive"
    return dict(decision=dec, scopes=res, rolls_required=good_rolls, dchi=dchi)


def indices(lam, flam):
    def I(a, b):
        m = (lam >= a) & (lam <= b); return np.trapezoid(flam[m], lam[m]) if m.sum() >= 2 else np.nan
    return {"H2O-J": I(1140, 1165) / I(1260, 1285), "CH4-J": I(1315, 1340) / I(1260, 1285),
            "H2O-H": I(1480, 1520) / I(1560, 1600), "CH4-H": I(1635, 1675) / I(1560, 1600)}


if __name__ == "__main__":
    files = [a for a in sys.argv[1:] if not a.startswith("--")]
    snr, dchi = None, 25.0
    for a in sys.argv[1:]:
        if a.startswith("--snr="): snr = {k: float(v) for k, v in (x.split(":") for x in a[6:].split(","))}
        if a.startswith("--dchi="): dchi = float(a[7:])
    rolls = {os.path.basename(f).split("_roll")[1][:4]: pd.read_csv(f) for f in files}
    R = fit(rolls, dchi, snr)
    print(R["decision"])
    for k, v in R["scopes"].items():
        print(f"  {k}: best {v['best']} (red chi2 {v['red_chi2']:.2f}); best T {v['best_T']} range {v['T_range']}; best non-T {v['best_nonT']} "
              f"(best M/L {v['best_std_nonT']}); dchi2(nonT - T) {v['dchi_nonT_minus_T']:+.1f}")

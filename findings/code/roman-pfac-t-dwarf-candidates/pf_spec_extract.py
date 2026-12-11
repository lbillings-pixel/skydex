"""Extraction, blank-aperture noise and per-roll combination for a target's prism tiles (pf/PLAN.md "SPECTRA FULL
EXTRACTION" steps 3-4 with amendments S1-S4). Inputs: pf_spec_fm.py outputs (<exp>_tile.npz/.json) in one folder.

Per exposure and row of the target's trace (lambda 750-1850 nm, row inside the tile): profile-weighted extraction
f = sum(P R / v) / sum(P^2 / v) on R = data - model of all other sources (incl. background plane), P = pixel-integrated
Gaussian (sigma of the tile's target, centre from the tile solution), v = err^2, over |x - xc| <= 3 sigma + 1 (a row is
dropped if any of those pixels is unusable). The same extraction at 32 blank offsets of the trace centre, +-(12, 15, ..., 57)
px across the dispersion (an offset is dropped for a row if its aperture hits an unusable pixel, e.g. a blinded candidate).
Background bias: per row, the median of the blank-aperture values is subtracted from the target and from every blank.
Rows where the profile-weighted subtracted model (other sources, without background) exceeds 3x the target's predicted
signal are masked. Conversion to f_nu (nJy): f / (s HC Aeff(lam) dlam/dt / lam) with the tile's count-rate scale s.
Per roll: bins of 2 rows of the roll's first exposure (by wavelength); each exposure's rows averaged per bin; exposures
combined with inverse-variance weights (variance per exposure and bin = MAD^2 of its blank values), one 3-sigma clip
when >= 3 exposures contribute. Every blank offset is combined the same way; the noise per bin is the MAD over the 32
combined blank spectra (this includes sky-fixed contamination residuals). Predicted signal: the catalogue SED.
S/N rule: predicted f_nu over the 4 rows (2 bins) nearest 1250 nm / MAD of the combined blank spectra averaged over the
same bins; rolls combined in quadrature.
Usage: python -I pf_spec_extract.py <tile dir> <out prefix> [--nomodel]  (--nomodel: R = data - background only)"""
import sys, os, glob, json, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from scipy.special import erf
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pf_spec_fm as F

OFFS = np.r_[-np.arange(12, 58, 3)[::-1], np.arange(12, 58, 3)]
mad = lambda v, ax=None: 1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v, axis=ax, keepdims=True)), axis=ax)
ROLL = lambda exp: exp[2:6]  # program = roll here: "1088" or "1084"


def prof(xc, sg, cols):
    z = (cols - xc) / (np.sqrt(2) * sg)
    return 0.5 * (erf(z + 0.5 / (np.sqrt(2) * sg)) - erf(z - 0.5 / (np.sqrt(2) * sg)))


def extract_exposure(tag, nomodel=False, extra=None):
    """tag = path prefix of <exp>_tile.npz/json. extra: optional image added to the data (not used by default)."""
    Z = np.load(tag + "_tile.npz"); J = json.load(open(tag + "_tile.json"))
    X0, Y0 = Z["origin"]; data = Z["data"].astype(float); good = Z["good"]; err = Z["err"].astype(float)
    if extra is not None: data = data + extra
    mo = Z["model_others"].astype(float); bg = Z["bg"].astype(float)
    R = data - (bg if nomodel else mo)
    C = mo - bg
    det = F.Detector(J["sca"]); s = J["par"]["s"]
    ys, xcs, lams, rate, sg, dld = Z["t_y"], Z["t_xc"], Z["t_lam"], Z["t_rate"], float(Z["t_sig"]), Z["t_dlamdt"]
    ny, nx = R.shape
    h = int(np.ceil(3 * sg + 1))
    out = []
    for y, xc, lam, rt, dl in zip(ys, xcs, lams, rate, dld):
        if not (Y0 <= y < Y0 + ny) or not (750 <= lam <= 1850): continue
        r = y - Y0
        vals, boxes = [], []
        for off in np.r_[0.0, OFFS]:
            c = xc + off - X0
            cols = np.arange(int(round(c)) - h, int(round(c)) + h + 1)
            bc = np.arange(int(round(c)) - 3, int(round(c)) + 4)
            boxes.append(R[r, bc].sum() if (bc.min() >= 0 and bc.max() < nx and good[r, bc].all()) else np.nan)
            if cols.min() < 0 or cols.max() >= nx or not good[r, cols].all():
                vals.append(np.nan); continue
            P = prof(c, sg, cols); v = err[r, cols] ** 2
            vals.append((P * R[r, cols] / v).sum() / (P ** 2 / v).sum())
            if off == 0:
                cm = (P * C[r, cols] / v).sum() / (P ** 2 / v).sum()
                var = 1.0 / (P ** 2 / v).sum()
        vals = np.array(vals)
        conv = s * F.HC * det.aeff(lam) * dl / lam
        if conv <= 0: continue
        bl = vals[1:]
        med = np.nanmedian(bl) if np.isfinite(bl).sum() >= 8 else np.nan
        row = dict(y=int(y), lam=float(lam), conv=float(conv), f=float((vals[0] - med) / conv), var=float(var / conv ** 2) if np.isfinite(vals[0]) else np.nan,
                   pred=float(rt / conv), contam=float(cm / conv) if np.isfinite(vals[0]) else np.nan, bgbias=float(med / conv))
        row["masked"] = bool(np.isfinite(row["contam"]) and row["contam"] > 3 * row["pred"])
        boxes = np.array(boxes); bmed = np.nanmedian(boxes[1:]) if np.isfinite(boxes[1:]).sum() >= 8 else np.nan
        row["fbox"] = float((boxes[0] - bmed) / conv)
        for k, o in enumerate(OFFS):
            row[f"b{k}"] = float((bl[k] - med) / conv)
        out.append(row)
    D = pd.DataFrame(out)
    D["exp"] = J["exp"]
    return D, J


def combine_roll(Ds):
    """Ds: list of per-exposure frames of one roll. Returns a per-bin frame."""
    ref = Ds[0].sort_values("lam")
    lam_r = ref.lam.values
    edges = np.r_[lam_r[0] - (lam_r[1] - lam_r[0]) / 2, 0.5 * (lam_r[1:] + lam_r[:-1]), lam_r[-1] + (lam_r[-1] - lam_r[-2]) / 2][::2]
    nb = len(edges) - 1
    bcols = [f"b{k}" for k in range(len(OFFS))]
    E_f, E_b, E_w = [], [], []
    for D in Ds:
        D = D[~D.masked]
        idx = np.digitize(D.lam.values, edges) - 1
        fb = np.full(nb, np.nan); bb = np.full((nb, len(OFFS)), np.nan)
        for j in range(nb):
            m = idx == j
            if m.any():
                fb[j] = np.nanmean(D.f.values[m]); bb[j] = np.nanmean(D[bcols].values[m], 0)
        sig = mad(bb, ax=1)
        E_f.append(fb); E_b.append(bb); E_w.append(1.0 / sig ** 2)
    E_f, E_b, E_w = np.array(E_f), np.array(E_b), np.array(E_w)  # (nexp, nb), (nexp, nb, noff), (nexp, nb)

    def wmean(x, w, clip):
        ok = np.isfinite(x) & np.isfinite(w)
        w = np.where(ok, w, 0); x = np.where(ok, x, 0)
        m = (w * x).sum(0) / w.sum(0)
        if clip:
            sd = 1 / np.sqrt(np.where(w > 0, w, np.nan))
            keep = (np.abs(x - m) <= 3 * sd) | ~ok
            n_ok = ok.sum(0)
            w2 = np.where(keep & ok & (n_ok >= 3), w, np.where(n_ok >= 3, 0, w))
            m = (w2 * x).sum(0) / w2.sum(0)
            return m, (w2 > 0).sum(0)
        return m, ok.sum(0)

    f, n = wmean(E_f, E_w, True)
    B = np.array([wmean(E_b[:, :, k], E_w, True)[0] for k in range(len(OFFS))]).T  # (nb, noff)
    lam_b = 0.5 * (edges[1:] + edges[:-1])
    predD = pd.concat(Ds)
    pred = np.interp(lam_b, predD.sort_values("lam").lam, predD.sort_values("lam").pred)
    out = pd.DataFrame(dict(lam=lam_b, f=f, sig=mad(B, ax=1), pred=pred, nexp=n))
    for k in range(len(OFFS)): out[f"b{k}"] = B[:, k]
    return out


def snr1250(Cb):
    j = np.argsort(np.abs(Cb.lam.values - 1250))[:2]
    bcols = [c for c in Cb.columns if c.startswith("b") and c[1:].isdigit()]
    noise = mad(Cb[bcols].values[j].mean(0))
    return float(Cb.pred.values[j].mean() / noise), float(noise), float(Cb.pred.values[j].mean())


def run(tdir, prefix, nomodel=False, use=None, log=print):
    tags = sorted(f[:-9] for f in glob.glob(os.path.join(tdir, "*_tile.npz")))
    if use is not None: tags = [t for t in tags if any(u in t for u in use)]
    rolls = {}
    for t in tags:
        D, J = extract_exposure(t, nomodel)
        rolls.setdefault(ROLL(J["exp"]), []).append(D)
    res = {}
    for rl, Ds in sorted(rolls.items()):
        Cb = combine_roll(Ds)
        sn, noise, pr = snr1250(Cb)
        res[rl] = dict(snr=sn, noise=noise, pred=pr, n_exp=len(Ds), comb=Cb, per_exp=Ds)
        log(f"  roll {rl}: {len(Ds)} exposures; 1250-nm bin: predicted {pr:.0f} nJy, blank noise {noise:.0f} nJy -> S/N {sn:.1f}; "
            f"masked rows {sum(int(D.masked.sum()) for D in Ds)}; median |bg bias| {np.nanmedian(np.abs(pd.concat(Ds).bgbias)):.0f} nJy")
        Cb.to_csv(f"{prefix}_roll{rl}{'_nomodel' if nomodel else ''}.csv", index=False)
    tot = np.sqrt(sum(v["snr"] ** 2 for v in res.values()))
    log(f"  both rolls in quadrature: S/N {tot:.1f}")
    return res, tot


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    use = None
    for x in sys.argv[1:]:
        if x.startswith("--use="): use = x[6:].split(",")
    run(a[0], a[1], nomodel="--nomodel" in sys.argv, use=use)

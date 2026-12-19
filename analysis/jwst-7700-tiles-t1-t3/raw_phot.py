"""Forced photometry of the links on the raw _cal pixels, without the resampled grid: every exposure that contains the source counts, also near edges.
Background: mean of the same dither in the other two epochs. Chance level: 100 displaced copies of the path (0.3-1.2 arcsec).

usage: raw_phot.py <cal_dir> <proc_dir> <aperture_corr.json> <out.json>      all links that pass the linking cuts (checks.json), accepted or not
"""
import json
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_tile import TEXP, epoch_scale, phot  # noqa: E402
from orbit import DET, Orbit, observer  # noqa: E402

warnings.filterwarnings("ignore"); B = 75                    # half size of the cut-out, pixels


def cut(f, x0, y0):
    with fits.open(f, memmap=False) as h:
        s, q = h["SCI"], h["DQ"]; out = np.full((2 * B + 1, 2 * B + 1), np.nan); ya, yb, xa, xb = max(0, y0 - B), min(2048, y0 + B + 1), max(0, x0 - B), min(2048, x0 + B + 1)
        c = np.array(s.section[ya:yb, xa:xb], float); c[(np.array(q.section[ya:yb, xa:xb]) & 1) > 0] = np.nan; out[ya - y0 + B:yb - y0 + B, xa - x0 + B:xb - x0 + B] = c
    return out


def work(a):
    cal, proc, r = a; obs = observer(f"{proc}/jwst_ephem.json"); ep = np.repeat([0, 1, 2], 16); M = {d: json.load(open(f"{proc}/{d}_meta.json")) for d in DET}; mj = np.array(M["nrca1"]["mjd"]); o = Orbit(obs, mj, r["tm"], r["ra0"], r["de0"]); ra, de = o.radec(r["a"], r["b"], 1 / r["dist"])
    vr, vd = (np.concatenate([np.gradient(c[16 * j:16 * j + 16], mj[16 * j:16 * j + 16]) for j in range(3)]) * TEXP for c in (ra, de)); rng = np.random.default_rng(3); rr, an = rng.uniform(0.3, 1.2, 100) / 0.031, rng.uniform(0, 2 * np.pi, 100); off = np.r_[[[0, 0]], np.stack([rr * np.cos(an), rr * np.sin(an)], 1)]
    S = np.zeros((101, 48, 2)); where = [None] * 48
    for d in DET:
        e = np.load(f"{proc}/{d}_epsf.npy").astype(float); zs = 10 ** (0.4 * (M["nrca1"]["zp"] - M[d]["zp"]))
        for k in range(48):
            f = [f"{cal}/{M[d]['files'][j]}" for j in (k, (k + 16) % 48, (k + 32) % 48)]; w = WCS(fits.getheader(f[0], "SCI"), naxis=2); x, y = map(float, w.wcs_world2pix(ra[k], de[k], 0))
            if not (-60 < x < 2107 and -60 < y < 2107):
                continue
            x, y = map(float, w.all_world2pix(ra[k], de[k], 0, quiet=True)); x2, y2 = map(float, w.all_world2pix(ra[k] + vr[k], de[k] + vd[k], 0, quiet=True))
            if not (4.5 < x < 2042.5 and 4.5 < y < 2042.5):
                continue
            x0, y0 = int(round(x)), int(round(y)); I = [cut(g, x0, y0) for g in f]; D = I[0] - 0.5 * (I[1] + I[2]); D -= np.nanmedian(D, axis=1)[:, None]; D -= np.nanmedian(D); v = (1.4826 * np.nanmedian(np.abs(D))) ** 2; where[k] = d
            for n, (dx, dy) in enumerate(off):
                p = phot(D, v, x - x0 + B + dx, y - y0 + B + dy, e, trail=(x2 - x, y2 - y)); S[n, k] = p[0] / zs, p[1] / zs ** 2
    sn = np.array([[q[:, 0].sum() / max(q[:, 1].sum(), 1e-9) ** 0.5] + [q[ep == j, 0].sum() / max(q[ep == j, 1].sum(), 1e-9) ** 0.5 for j in range(3)] for q in S]); g = (S[1:, :, 1] > 0).sum(1) >= 0.5 * (S[0, :, 1] > 0).sum(); v = sn[1:][g]; s0 = 1.4826 * np.median(np.abs(v[:, 0] - np.median(v[:, 0]))); cnt = np.stack([(S[:, ep == j, 1] > 0).sum(1) for j in range(3)], 1); sc = np.array([s0] + [epoch_scale(v[:, j + 1], cnt[1:][g][:, j], cnt[0, j], s0) for j in range(3)]); z = sn / sc
    fl = [S[0, ep == j, 0].sum() / max(S[0, ep == j, 1].sum(), 1e-9) for j in range(3)]
    return dict(joint=r["joint"], accepted=r["accepted"], sn=float(z[0, 0]), sn_epoch=z[0, 1:].tolist(), displaced_max=float(z[1:][g][:, 0].max()), displaced_max_epoch=z[1:][g][:, 1:].max(0).tolist(), n_displaced=int(g.sum()), exposures=[int((S[0, ep == j, 1] > 0).sum()) for j in range(3)], detectors=[sorted({where[k] for k in range(16 * j, 16 * j + 16) if where[k]}) for j in range(3)],
                mag_psf=[float(M["nrca1"]["zp"] - 2.5 * np.log10(q)) if q > 0 else None for q in fl], magerr=[float(1.0857 * sc[j + 1] / max(S[0, ep == j, 1].sum(), 1e-9) ** 0.5 / fl[j]) if fl[j] > 0 else None for j in range(3)])


if __name__ == "__main__":
    cal, proc, apf, out = sys.argv[1:5]; ap = json.load(open(apf))["summary"]["median"]; K = [r for r in json.load(open(f"{proc}/checks.json"))]
    with ProcessPoolExecutor(4) as ex:
        R = list(ex.map(work, [(cal, proc, r) for r in K]))
    for r in R:
        r["mag"] = [m - ap if m else None for m in r["mag_psf"]]; print("accepted" if r["accepted"] else "rejected", "filter", round(r["joint"], 1), "raw S/N", round(r["sn"], 1), np.round(r["sn_epoch"], 1).tolist(), "displaced max", round(r["displaced_max"], 1), np.round(r["displaced_max_epoch"], 1).tolist(), "AB", [m and round(m, 2) for m in r["mag"]], "nexp", r["exposures"], r["detectors"])
    json.dump(R, open(out, "w"), indent=1)

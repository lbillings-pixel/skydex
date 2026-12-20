"""Signal positions restated from the star-image centroid, with a systematic floor (A5, after red team r1).
pixels.py/neighbours.py measure the signal position from the median of 40 planted signals; that point differs from the centroid of the star image by a few
arcsec, and the quoted errors (planted scatter only) are too small. Here, per sector: signal offset minus star-image offset (pixels -> arcsec by the cutout
WCS), per-axis error sqrt(e_stat^2 + s^2). The floor s is the value that gives reduced chi^2 = 1 for the known roAp controls of gate 1 (signal on the star
by construction; sectors with p < 1e-3 only). The frozen position and rival rules (rules.py) are then re-applied with s, with 3 arcsec, and with 2 s.
usage: pos2.py <pixels.json> <cut_dir> <stars.json> <neighbours.json> <pixels_ctl.json> <cut_ctl_dir> <ctl_stars.json> <out.json>"""
import json, sys, warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
warnings.filterwarnings("ignore")
P, cut, S, NB, PC, cutc, SC, outp = sys.argv[1:9]; P, S, NB, PC, SC = (json.load(open(x)) for x in (P, S, NB, PC, SC))


def points(Pj, Sj, d, only_detected):
    """per star and frequency index: list of (east, north offset of signal from star image in arcsec, per-axis statistical error, sector)"""
    out = {}
    for t, (ra, de, fs, _) in Sj.items():
        co = np.cos(np.radians(de))
        for n, f in enumerate(fs):
            L = []
            for r in Pj[t]["sectors"]:
                if "freqs" not in r:
                    continue
                v = r["freqs"][n]
                if only_detected and v["p"] >= 1e-3:
                    continue
                with fits.open(Path(d) / f"{t}_s{r['sector']:04d}.fits") as h:
                    w = WCS(h[2].header)
                x0, y0 = map(float, w.all_world2pix(ra, de, 0)); dp = np.array(v["offset_px"]) - v["star_image_offset_px"]; a, b = w.all_pix2world(x0 + dp[0], y0 + dp[1], 0)
                L.append(((float(a) - ra) * 3600 * co, (float(b) - de) * 3600, 21 * float(np.hypot(*v["planted_scatter_px"])) / 2 ** .5, r["sector"]))
            out[(t, n, f)] = L
    return out


CP = points(PC, SC, cutc, True); C = [p for L in CP.values() for p in L]; N = len(C); NS_ = len({k[0] for k, L in CP.items() if L})
chi = lambda s: sum((x * x + y * y) / (e * e + s * s) for x, y, e, _ in C)
lo, hi = 0.0, 60.0
if chi(0) <= 2 * N:
    hi = 0.0
for _ in range(60):
    m = (lo + hi) / 2; lo, hi = (m, hi) if chi(m) > 2 * N else (lo, m)
s_fit = round(hi, 2); res = dict(controls=dict(n_points=N, n_stars=NS_, chi2_no_floor=round(chi(0), 1), dof=2 * N, floor_arcsec=s_fit,
                                                points=[[round(float(x), 4), round(float(y), 4), round(float(e), 4), sec] for x, y, e, sec in C]), stars=[])
print("controls", N, "points; chi2 without floor %.1f for %d dof; floor %.2f arcsec per axis" % (chi(0), 2 * N, s_fit)); print("  ", res["controls"]["points"])
T = points(P, S, cut, False)
for (t, n, f), L in T.items():
    if not L:
        continue
    row = dict(tic=int(t), f=f, per_sector=[[round(x, 1), round(y, 1), round(e, 1), sec] for x, y, e, sec in L], floors={})
    for nm, s in (("fit", s_fit), ("3arcsec", 3.0), ("2fit", 2 * s_fit)):
        w = np.array([1 / (e * e + s * s) for _, _, e, _ in L]); p = np.array([[x, y] for x, y, _, _ in L]); mean = (p * w[:, None]).sum(0) / w.sum(); err = float(w.sum() ** -.5)
        off = float(np.hypot(*mean)); tsig = off / err; nb = next(v for v in NB[t]["freqs"] if abs(v["f"] - f) < .005)["neighbours"]
        rival = [(b["id"], round(float(np.hypot(*(np.array(b["east_north"]) - mean)) / err), 1), b["needed_fraction"]) for b in nb
                 if b["needed_fraction"] < 1 and (b["dG"] < 0 or np.hypot(*(np.array(b["east_north"]) - mean)) / err <= tsig)]
        row["floors"][nm] = dict(floor=s, mean_offset_arcsec=[round(float(z), 1) for z in mean], offset_arcsec=round(off, 1), err_arcsec=round(err, 1), target_sigma=round(tsig, 1),
                                 within_21arcsec=off <= 21, no_rival=not rival, rivals=rival[:4])
    res["stars"].append(row); print(t, f, {k: (v["offset_arcsec"], v["err_arcsec"], v["target_sigma"], v["within_21arcsec"], v["no_rival"]) for k, v in row["floors"].items()})
json.dump(res, open(outp, "w"), indent=0)

"""Cross-match of the 187 rotation tracks with the Hugging Face release rpinho1/roman-1083-ecl-moving-objects (revision
07a344509baf, CC-BY-4.0), and a light-curve check of our U >= 2 objects on that release's per-exposure photometry.
Rules fixed in docs/04_prereg_rotation.md section 11 (2026-12-12) before this was run.

Position match: our track is linear in (RA, Dec) between the published first and last positions (curvature over the
arc <= 0.1"); an HF track matches if >= 5 of its detections fall within our track's time span and their median
separation from our prediction is <= 1.0".

Light-curve check (HF photometry, same exposures, independent extraction from the L4 source catalogues): flux = psf_flux
if the HF track speed < 6"/h else kron_flux (HF's own rule); rows with d_stat < 1" (blended), non-finite or non-positive
flux dropped; relative flux per (filter, detector) segment (median), segments with < 6 rows dropped; error = flux_err /
segment median. Model: per-segment offset and trend (null) plus two harmonics.
  T1: at our P_best, F-test of the two harmonics against the null.
  T2: free periodogram on our grid (1/T_max .. 1/0.4 h, step 1/(10 T_tot)); best P_best, and whether it is within
      3 sigma_ours (or 5% if larger) of our P_best, of 2 P_best or of P_best / 2.
  T3 (K0123 and every fast object): four-peak test at 2 P_rot: harmonics 1-4 at 1/(2 P_rot) against harmonics 2 and 4 only
      (= two harmonics at 1/P_rot); F-test of the odd harmonics; done on our photometry and on HF's.
      p < 0.01 favours the four-peaked reading (rotation 2 P_rot).
Errors are rescaled per object so that the null model has reduced chi2 = 1 before the F-tests (F-tests are scale-free
anyway); the HF rows are not clipped.

Usage: python -I rot_crossmatch.py <hf dir> <published_catalog.csv> <r3 dir> <outputs dir>
"""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy import stats

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("rot_period", HERE / "rot_period.py")
rp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rp)


def predict(r, mjd):
    t0, t1 = Time(r.utc_first).mjd, Time(r.utc_last).mjd
    f = (mjd - t0) / (t1 - t0)
    ra = r.ra_first + f * (r.ra_last - r.ra_first)
    dec = r.dec_first + f * (r.dec_last - r.dec_first)
    return ra, dec, (mjd >= t0 - 1e-3) & (mjd <= t1 + 1e-3)


def sep_arcsec(ra1, d1, ra2, d2):
    return 3600 * np.hypot((ra1 - ra2) * np.cos(np.radians(d1)), d1 - d2)


def ftest(c0, c1, k, n, p):
    dof = n - p
    if dof <= 0 or c1 <= 0:
        return np.nan
    F = ((c0 - c1) / k) / (c1 / dof)
    return float(stats.f.sf(F, k, dof))


def fit(P, extra):
    t, y, w = P.t_h.to_numpy(), P.y.to_numpy(), 1 / P.e.to_numpy()
    X0 = rp.basis_null(P)
    c0, _ = rp.chi2_fit(X0, y, w)
    c1, b = rp.chi2_fit(np.hstack([X0, extra(t)]), y, w)
    return c0, c1, X0.shape[1], b


def harm(t, nu, ks):
    return np.vstack([f(2 * np.pi * k * nu * t) for k in ks for f in (np.cos, np.sin)]).T


def four_peak(P, P_rot):
    nu2 = 1 / (2 * P_rot)
    t, y, w = P.t_h.to_numpy(), P.y.to_numpy(), 1 / P.e.to_numpy()
    X0 = rp.basis_null(P)
    ce, _ = rp.chi2_fit(np.hstack([X0, harm(t, nu2, (2, 4))]), y, w)
    ca, _ = rp.chi2_fit(np.hstack([X0, harm(t, nu2, (1, 2, 3, 4))]), y, w)
    return ftest(ce, ca, 4, len(P), X0.shape[1] + 8), float(ce - ca)


def hf_lightcurve(E, speed, t0_mjd):
    fl, fe = ("psf_flux", "psf_flux_err") if speed < 6 else ("kron_flux", "kron_flux_err")
    D = E[(E.d_stat >= 1.0) & np.isfinite(E[fl]) & (E[fl] > 0) & np.isfinite(E[fe]) & (E[fe] > 0)].copy()
    D["seg"] = D["filter"].astype(str) + ":" + D["detector"].astype(str)
    D = D[D.groupby("seg").seg.transform("size") >= 6]
    D["t_h"] = (D.mjd_mid - t0_mjd) * 24
    D["y"] = D[fl] / D.groupby("seg")[fl].transform("median")
    D["e"] = D[fe] / D.groupby("seg")[fl].transform("median")
    return D.sort_values("t_h")


def rescale(P):
    t, y, w = P.t_h.to_numpy(), P.y.to_numpy(), 1 / P.e.to_numpy()
    X0 = rp.basis_null(P)
    c0, _ = rp.chi2_fit(X0, y, w)
    P = P.copy()
    P["e"] = P.e * np.sqrt(max(c0 / max(1, len(P) - X0.shape[1]), 1e-6))
    return P


def main():
    hf, pub, r3, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
    out.mkdir(parents=True, exist_ok=True)
    C = pd.read_parquet(hf / "data.parquet")
    E = pd.read_parquet(hf / "epoch_detections.parquet")
    O = pd.read_csv(pub)
    O = O[O.tier == "pixel-confirmed"]
    K = pd.read_csv(Path(sys.argv[0]).resolve().parents[3] / "_work/roman-survey/k/k_exposures.csv")
    t0_mjd = Time(K.start.min(), scale="utc").mjd - (K.t_h.min() - K.exptime.iloc[0] / 7200) / 24
    # position match
    rows = []
    for r in O.itertuples():
        best = None
        for tid, g in E.groupby("roman_obj_id"):
            ra, dec, inn = predict(r, g.mjd_mid.to_numpy())
            if inn.sum() < 5:
                continue
            s = sep_arcsec(g.ra_cal.to_numpy()[inn], g.dec_cal.to_numpy()[inn], ra[inn], dec[inn])
            m = float(np.median(s))
            if m <= 1.0 and (best is None or m < best[1]):
                best = (tid, m, int(inn.sum()))
        rows.append({"oid": r.oid, "status": r.status, "known_name": r.known_name,
                     "hf_id": best[0] if best else "", "hf_median_sep_arcsec": best[1] if best else np.nan,
                     "hf_n_common": best[2] if best else 0})
    M = pd.DataFrame(rows).merge(C[["roman_obj_id", "catalog_status", "dyn_class", "speed_ashr", "horiz_name"]],
                                 left_on="hf_id", right_on="roman_obj_id", how="left").drop(columns="roman_obj_id")
    M.to_csv(out / "crossmatch_hf.csv", index=False, float_format="%.4g")
    dup = M[M.hf_id != ""].hf_id.duplicated(keep=False)
    lines = [f"HF release: {len(C)} objects; our pixel-confirmed tracks: {len(O)}",
             f"matched: {int((M.hf_id != '').sum())} of {len(O)} (known {int(((M.hf_id != '') & (M.status != 'unmatched')).sum())}, "
             f"unmatched-to-MPC {int(((M.hf_id != '') & (M.status == 'unmatched')).sum())}); HF ids matched twice: {int(dup.sum())}",
             "HF objects not matched, by class: " + str(C[~C.roman_obj_id.isin(M.hf_id)].dyn_class.value_counts().to_dict()),
             "HF speed of unmatched HF objects: " + str(C[~C.roman_obj_id.isin(M.hf_id)].speed_ashr.describe().round(2).to_dict())]
    # light-curve check
    T = pd.read_csv(Path(sys.argv[0]).resolve().parents[1] / "outputs/rotation_results/rotation_objects.csv").set_index("oid")
    J = {o["oid"]: o for o in json.load(open(r3 / "period_emp/periods.json"))["objects"]}
    U = T[T.label_B.isin(["U=2", "U=3"])]
    lc = []
    for oid, u in U.iterrows():
        o = J[oid]
        h = M.set_index("oid").loc[oid, "hf_id"]
        row = {"oid": oid, "label": u.label_B, "P_best_h": o["P_best_h"], "P_rot_h": o["P_rot_h"], "sig_P_h": o["sig_P_h"],
               "fast": bool(u.fast_B), "hf_id": h}
        A = pd.read_parquet(r3 / f"phot/phot_{oid}.parquet")
        rp.SCALE["cur"] = 1.0
        Pour = rescale(rp.prep(A[A.kind == "object"], floor=False))
        if row["fast"]:
            row["ours_fourpeak_p"], row["ours_fourpeak_dchi2"] = four_peak(Pour, o["P_rot_h"])
        if h:
            Ph = hf_lightcurve(E[E.roman_obj_id == h], float(C.set_index("roman_obj_id").loc[h, "speed_ashr"]), t0_mjd)
            row["hf_n"] = len(Ph)
            if len(Ph) >= 20:
                Ph = rescale(Ph)
                c0, c1, p0, b = fit(Ph, lambda t: rp.fourier(t, 1 / o["P_best_h"]))
                row["hf_T1_p"] = ftest(c0, c1, 4, len(Ph), p0 + 4)
                row["hf_amp_at_P"] = rp.amplitude_mag(b[p0:], 1 / o["P_best_h"])
                nu, Tmax, Ttot = rp.grid(Ph)
                d, _, _ = rp.periodogram(Ph, nu)
                pb = float(1 / nu[int(np.argmax(d))])
                row["hf_T2_P_best_h"] = pb
                tol = max(3 * o["sig_P_h"], 0.05 * o["P_best_h"])
                row["hf_T2_match"] = ("same" if abs(pb - o["P_best_h"]) <= tol else
                                      "2x" if abs(pb - 2 * o["P_best_h"]) <= 2 * tol else
                                      "half" if abs(pb - o["P_best_h"] / 2) <= tol / 2 else "other")
                if row["fast"]:
                    row["hf_fourpeak_p"], row["hf_fourpeak_dchi2"] = four_peak(Ph, o["P_rot_h"])
        lc.append(row)
    L = pd.DataFrame(lc)
    L.to_csv(out / "hf_lightcurve_check.csv", index=False, float_format="%.4g")
    lines.append("\nlight-curve check of U >= 2 objects on HF photometry:")
    lines += ["  " + ", ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()) for r in lc]
    (out / "crossmatch_report.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()

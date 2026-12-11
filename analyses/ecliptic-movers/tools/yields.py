"""Phase B expected yields for Dataset K: TNOs (shift-and-stack), Neptune Trojans, and asteroids with
usable rotation light curves. Inputs are measured here (depth.json, geometry.json, known_summary.json) or
published (cited in docs/03_phaseB_feasibility.md); every assumption is a named parameter with a range.

Usage: python -I yields.py <outputs/phaseB> <published catalog.csv of roman-ecliptic-stare-asteroids> [p2_epochs.csv]
(p2_epochs.csv: per-epoch photometry of the published tracks from the earlier pipeline, k_phot2.py; local work file)
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

RNG = np.random.default_rng(916)

# --- depth --------------------------------------------------------------------------------------------
N_EXP = {"F146": 24, "F106": 48, "F158": 48}
EMP_SCALE = (1.0, 1.1)          # range applied to the MEASURED single-exposure noise (noise_check.py: PSF-weighted
                                # flux scatter at empty positions of a difference image, one detector, two exposures)
STACK_PENALTY = (0.0, 0.3)      # mag lost to template noise, imperfect PSF matching, correlated noise (assumed range)

# --- colours: AB magnitude in each Roman band minus Cousins R (Vega) for a TNO --------------------------
# Sun (Willmer 2018): R_Vega -27.15; F105W_AB -27.06; F140W_AB -27.01; F160W_AB -26.97 (proxies for F106/F146/F158)
SOLAR_BAND_MINUS_R = {"F106": 0.09, "F146": 0.14, "F158": 0.18}
# TNO reddening beyond solar in R-J (Vega), MBOSS-2 class means: hot 0.25, plutinos 0.53, cold 0.58
RED_RJ = (0.25, 0.58)
FRAC_OF_RJ = {"F106": 0.6, "F146": 0.9, "F158": 1.0}   # fraction of the R-J reddening reached in each band (assumed)

# --- TNO luminosity functions: differential double power law (Bernstein et al. 2004 form), R Vega, deg^-2 mag^-1
LF = {
    "Bernstein+2004 all TNOs": dict(a1=0.88, a2=0.32, Req=23.6, S23=1.08),
    "Fuentes+2009 (FGH09)": dict(a1=0.73, a2=0.20, Req=25.0, S23=1.46),
    "Fuentes+2010 HST archival": dict(a1=0.89, a2=0.29, Req=23.8, S23=1.61),
}
SINGLE = {"Gladman+2001 unbroken (alpha 0.69, R0 23.5)": (0.69, 23.5)}


def sigma_diff(R, p):
    c = 10 ** ((p["a2"] - p["a1"]) * (p["Req"] - 23))
    return (1 + c) * p["S23"] / (10 ** (-p["a1"] * (R - 23)) + c * 10 ** (-p["a2"] * (R - 23)))


def cum(Rlim, p, R_lo=15.0):
    R = np.linspace(R_lo, Rlim, 4000)
    return float(np.trapezoid(sigma_diff(R, p), R))


def m5_stack(depth, filt, n, scale):
    s1 = depth[filt]["sigma_point_psfweighted_diff_nJy"] * scale
    return -2.5 * np.log10(5 * s1 / np.sqrt(n)) + 31.4, s1 / np.sqrt(n)


def main():
    out, catp = Path(sys.argv[1]), sys.argv[2]
    depth = json.load(open(out / "noise_check.json"))
    geo = json.load(open(out / "geometry.json"))
    known = json.load(open(out / "known_summary.json"))
    area = known["footprint_area_deg2"]
    mask = {f: json.load(open(out / "depth.json"))[f]["segment_pixel_fraction"] for f in N_EXP}
    res = {"footprint_area_deg2": area, "mask_fraction_segments": mask}

    # ---- stacked depths (flux-equivalent, flat AB spectrum for the combined stack)
    D = {}
    for scale in EMP_SCALE:
        row = {}
        inv = 0.0
        for f, n in N_EXP.items():
            m, s = m5_stack(depth, f, n, scale)
            row[f"m5_{f}_block"] = m
            row[f"m5_{f}_single"] = m5_stack(depth, f, 1, scale)[0]
            inv += 1 / s ** 2
        sc = inv ** -0.5
        row["m5_all_flatAB"] = -2.5 * np.log10(5 * sc) + 31.4
        row["m7_all_flatAB"] = -2.5 * np.log10(7 * sc) + 31.4
        D[f"scale_{scale}"] = row
    res["depth"] = D
    m7_lo = min(D[k]["m7_all_flatAB"] for k in D) - STACK_PENALTY[1]
    m7_hi = max(D[k]["m7_all_flatAB"] for k in D) - STACK_PENALTY[0]
    m5blk = {f: (min(D[k][f"m5_{f}_block"] for k in D) - STACK_PENALTY[1], max(D[k][f"m5_{f}_block"] for k in D)) for f in N_EXP}
    res["detection_depth_AB"] = {"combined_7sigma": [m7_lo, m7_hi], "per_block_5sigma": m5blk}

    # ---- TNO counts. Detection: 7 sigma in the combined stack. Convert the F146-equivalent AB limit to R (Vega):
    # R = F146_AB - (solar F146-R) + 0.9 * reddening.  Combined stack is weighted to F146, so use F146 colours.
    def r_lim(mAB, red):
        return mAB - SOLAR_BAND_MINUS_R["F146"] + FRAC_OF_RJ["F146"] * red
    Rl = sorted([r_lim(m, red) for m in (m7_lo, m7_hi) for red in RED_RJ])
    R_range = (Rl[0], Rl[-1])
    R_mid = r_lim(0.5 * (m7_lo + m7_hi), np.mean(RED_RJ))
    eff_area = {f: area * (1 - mask[f]) for f in N_EXP}
    a_eff = float(np.mean(list(eff_area.values())))
    tno = []
    for name, p in LF.items():
        for lab, R in (("R_lo", R_range[0]), ("R_mid", R_mid), ("R_hi", R_range[1])):
            # counting to the 50%-completeness magnitude approximates the efficiency roll-over
            tno.append({"LF": name, "case": lab, "R_lim": R, "Sigma_lt_R_deg2": cum(R, p), "N_expected": cum(R, p) * a_eff})
    for name, (al, R0) in SINGLE.items():
        for lab, R in (("R_lo", R_range[0]), ("R_mid", R_mid), ("R_hi", R_range[1])):
            S = 10 ** (al * (R - R0))
            tno.append({"LF": name, "case": lab, "R_lim": R, "Sigma_lt_R_deg2": S, "N_expected": S * a_eff})
    T = pd.DataFrame(tno)
    res["tno"] = {"R_lim_range": R_range, "R_lim_mid": R_mid, "effective_area_deg2": a_eff,
                  "table": T.round(3).to_dict(orient="records")}
    # what the earlier catalogue-level search (rates >= 1"/h, single-exposure detections) could have seen
    R_single = r_lim(np.mean([D[k]["m5_F146_single"] for k in D]), np.mean(RED_RJ))
    res["tno"]["single_exposure_R_lim_F146"] = R_single
    res["tno"]["Sigma_lt_R_single"] = {k: cum(R_single, p) for k, p in LF.items()}

    # fraction of TNO-like orbits with apparent rate >= 1"/h (geometry Monte Carlo summary)
    rates = pd.DataFrame(geo["rates"])
    res["tno"]["rate_table_for_TNOs"] = rates[rates.r_au >= 30][["population", "r_au", "circ_rate", "mc_rate_p05", "mc_rate_p50", "mc_rate_p95", "circ_pa"]].round(3).to_dict(orient="records")

    # ---- Neptune Trojans at the L5 core
    # Sky distribution: libration amplitude A ~ Rayleigh(sigma_A), longitude offset = A sin(phase), phase uniform;
    # inclination i ~ sin(i) x Gaussian(sigma_i); latitude: sin(beta) = sin(i) sin(u), u uniform.
    side = np.sqrt(area)
    nt = []
    for sA in (12.0, 15.0):
        for si in (12.0, 16.0):
            n = 4_000_000
            A = RNG.rayleigh(sA, n)
            lon = A * np.sin(RNG.uniform(0, 2 * np.pi, n))
            ii = np.abs(RNG.normal(0, si, n * 2))
            keep = RNG.uniform(0, 1, n * 2) < np.sin(np.radians(ii)) / np.sin(np.radians(ii)).max()
            ii = ii[keep][:n]
            lat = np.degrees(np.arcsin(np.sin(np.radians(ii)) * np.sin(RNG.uniform(0, 2 * np.pi, len(ii)))))
            lon = lon[:len(lat)]
            frac = np.mean((np.abs(lon) < side / 2) & (np.abs(lat) < side / 2))
            nt.append({"sigma_A": sA, "sigma_i": si, "fraction_of_cloud_in_field": float(frac)})
    NTf = pd.DataFrame(nt)
    fr = (NTf.fraction_of_cloud_in_field.min(), NTf.fraction_of_cloud_in_field.max())
    # magnitude: r_AB = H_r + 5 log10(r Delta) + phase; F146_AB = r_AB - (0.2..0.5)
    rN, DN = geo["planets"]["Neptune"]["r_au"], geo["neptune_L5"]["D_at_rN_au"]
    dist_mod = 5 * np.log10(rN * DN)
    phase = 0.15   # ~1.9 deg phase angle x ~0.08-0.14 mag/deg (assumed)
    H_lim = sorted([m - 0 + c - dist_mod - phase for m in (m7_lo, m7_hi) for c in (0.2, 0.5)])
    N10 = (70.0, 150.0, 245.0)   # N(H_r<10) per cloud: Lin+2021 149 (+95/-81); Alexandersen+2016 150 (+600/-140)
    slopes = {"no further increase (alpha 0)": 0.0, "Sheppard & Trujillo-like shallow (0.2)": 0.2,
              "Lin+2021 faint divot slope (0.5)": 0.5}
    ntr = []
    for lab, al in slopes.items():
        for Hl in (H_lim[0], H_lim[-1]):
            for n10 in N10:
                N_cloud = n10 * 10 ** (al * (Hl - 10))
                ntr.append({"faint_slope": lab, "H_lim": Hl, "N10": n10, "N_cloud_lt_Hlim": N_cloud,
                            "N_in_field_lo": N_cloud * fr[0] * (1 - mask["F146"]), "N_in_field_hi": N_cloud * fr[1] * (1 - mask["F146"])})
    res["neptune_trojans"] = {"cloud_fraction_in_field": fr, "dist_mod": dist_mod, "H_lim_range": [H_lim[0], H_lim[-1]],
                              "table": pd.DataFrame(ntr).round(4).to_dict(orient="records")}

    # ---- asteroids: who has a usable rotation light curve?
    C = pd.read_csv(catp)
    C = C[C.tier == "pixel-confirmed"].copy()
    s1 = {f: depth[f]["sigma_point_psfweighted_diff_nJy"] * np.mean(EMP_SCALE) for f in N_EXP}
    fwhm = np.mean([np.sqrt(depth[f]["NEA_px"]) * 0.11 for f in N_EXP])   # effective PSF width sqrt(NEA) (~0.4")
    rows = []
    for _, r in C.iterrows():
        L = r.rate_arcsec_h * 294.1 / 3600   # trail length per exposure, arcsec
        trail_factor = np.sqrt((L + fwhm) / fwhm)
        snrs = {}
        for f in N_EXP:
            m = r[f"mag_{f.lower()}"]
            if np.isfinite(m):
                snrs[f] = 10 ** ((31.4 - m) / 2.5) / (s1[f] * trail_factor)
        arc_h = (pd.Timestamp(r.utc_last) - pd.Timestamp(r.utc_first)).total_seconds() / 3600
        rows.append({"oid": r.oid, "status": r.status, "rate": r.rate_arcsec_h, "trail_arcsec": L, "mag_mean": r.mag_mean,
                     "snr_best_block": max(snrs.values()) if snrs else np.nan, "n_det": r.n_det, "arc_h": arc_h, "n_blocks": r.n_blocks})
    A = pd.DataFrame(rows)
    # Sizes: heliocentric distance from the rate (circular ecliptic orbits on the line of sight; rough, the
    # rate-distance relation scatters with e and i), H from the published V_est with the H-G phase function
    # (G = 0.15), D = 1329 km / sqrt(p_V) 10^(-H/5) for p_V = 0.06 (dark) and 0.25 (bright) (Masiero+2011 peaks).
    mb = rates[rates.r_au <= 5.2].sort_values("circ_rate")
    A["V_est"] = C["V_est"].to_numpy()
    # measured: per-epoch capsule S/N (z2, r = 2 px on exposure - reference, data + dumo) from the earlier photometry
    if len(sys.argv) > 3:
        E = pd.read_csv(sys.argv[3])
        E = E[E.member.astype(bool)] if "member" in E else E
        z = E.groupby("oid")["z2"].agg(z2_median="median", n_epochs_measured="size")
        A = A.merge(z, left_on="oid", right_index=True, how="left")
    A["r_est_au"] = np.interp(A.rate, mb.circ_rate, mb.r_au, left=np.nan, right=np.nan)
    mr = mb.sort_values("r_au")      # np.interp needs increasing x (mb is sorted by rate, not by r)
    A["Delta_est_au"] = np.interp(A.r_est_au, mr.r_au, mr.Delta_au)
    Rs = geo["roman"]["r_helio_au"]
    cosa = (A.r_est_au ** 2 + A.Delta_est_au ** 2 - Rs ** 2) / (2 * A.r_est_au * A.Delta_est_au)
    alpha = np.arccos(cosa.clip(-1, 1))
    phi1 = np.exp(-3.33 * np.tan(alpha / 2) ** 0.63)
    phi2 = np.exp(-1.87 * np.tan(alpha / 2) ** 1.22)
    A["phase_deg"] = np.degrees(alpha)
    A["H_est"] = A.V_est - 5 * np.log10(A.r_est_au * A.Delta_est_au) + 2.5 * np.log10(0.85 * phi1 + 0.15 * phi2)
    for p in (0.06, 0.25):
        A[f"D_km_p{int(p * 100):02d}"] = 1329 / np.sqrt(p) * 10 ** (-A.H_est / 5)
    A.to_csv(out / "asteroid_lightcurve_snr.csv", index=False, float_format="%.3f")
    tiers = {}
    for lab, cond in {"S/N>=20, arc>=4 h": (A.snr_best_block >= 20) & (A.arc_h >= 4),
                      "S/N>=10, arc>=4 h": (A.snr_best_block >= 10) & (A.arc_h >= 4),
                      "S/N>=20, arc>=8 h": (A.snr_best_block >= 20) & (A.arc_h >= 8)}.items():
        sub = A[cond]
        tiers[lab] = {"n": int(cond.sum()), "known": int((cond & A.status.str.startswith("known")).sum()),
                      "D_km_p25_range": [float(sub.D_km_p25.min()), float(sub.D_km_p25.max())],
                      "D_km_p06_range": [float(sub.D_km_p06.min()), float(sub.D_km_p06.max())],
                      "n_D_lt_1km_p25": int((sub.D_km_p25 < 1).sum()), "n_D_lt_1km_p06": int((sub.D_km_p06 < 1).sum())}
    # counts by magnitude: measured (published tracks, pixel-confirmed; mean AB over filters), slope fitted over
    # 22.5-25.0 where the catalogue search is taken as complete-ish, extrapolated to fainter limits (assumption)
    mags = A.mag_mean.dropna().to_numpy()
    grid = np.arange(21.0, 26.51, 0.5)
    Ncum = {float(m): int((mags < m).sum()) for m in grid}
    fit = (grid >= 22.5) & (grid <= 25.0)
    slope = float(np.polyfit(grid[fit], np.log10([Ncum[float(m)] for m in grid[fit]]), 1)[0])
    extrap = {}
    for m_lim in (26.5, 27.0, 27.5):
        extrap[m_lim] = {f"slope_{s:.2f}": float(Ncum[25.0] * 10 ** (s * (m_lim - 25.0))) for s in (slope - 0.1, slope, slope + 0.1)}
    res["mba_counts"] = {"N_cum_measured": Ncum, "per_deg2_at_25": Ncum[25.0] / area, "slope_22.5_25": slope,
                         "extrapolated_N_in_field": extrap,
                         "note": "measured counts are lower limits fainter than ~25 (catalogue-search incompleteness)"}
    if "z2_median" in A:
        for lab, cond in {"measured capsule S/N (median z2) >= 10, arc >= 4 h": (A.z2_median >= 10) & (A.arc_h >= 4),
                          "measured capsule S/N >= 20, arc >= 4 h": (A.z2_median >= 20) & (A.arc_h >= 4),
                          "measured capsule S/N >= 5, arc >= 4 h": (A.z2_median >= 5) & (A.arc_h >= 4)}.items():
            sub = A[cond]
            tiers[lab] = {"n": int(cond.sum()), "known": int((cond & A.status.str.startswith("known")).sum()),
                          "D_km_p25_range": [float(sub.D_km_p25.min()), float(sub.D_km_p25.max())],
                          "D_km_p06_range": [float(sub.D_km_p06.min()), float(sub.D_km_p06.max())],
                          "n_D_lt_1km_p25": int((sub.D_km_p25 < 1).sum()), "n_D_lt_1km_p06": int((sub.D_km_p06 < 1).sum())}
        tiers["model_vs_measured_median_ratio"] = float(np.nanmedian(A.snr_best_block / A.z2_median))
    res["asteroids"] = {"n_tracks": int(len(A)), "tiers": tiers,
                        "mag_quartiles": A.mag_mean.quantile([0.1, 0.25, 0.5, 0.75, 0.9]).round(2).to_dict(),
                        "trail_arcsec_quartiles": A.trail_arcsec.quantile([0.1, 0.5, 0.9]).round(2).to_dict()}
    json.dump(res, open(out / "yields.json", "w"), indent=1, default=float)
    with open(out / "yields.txt", "w", encoding="utf-8") as fh:
        fh.write(json.dumps({k: v for k, v in res.items() if k not in ("tno", "neptune_trojans")}, indent=1, default=float) + "\n\n")
        fh.write(f"TNO R limit range {R_range}, mid {R_mid:.2f}; effective area {a_eff:.4f} deg2; single-exposure F146 R limit {R_single:.2f}\n")
        fh.write(T.round(2).to_string() + "\n\n")
        fh.write(f"NT cloud fraction in field {fr}; H_lim {H_lim[0]:.2f}-{H_lim[-1]:.2f}\n")
        fh.write(pd.DataFrame(ntr).round(3).to_string() + "\n")
    print(open(out / "yields.txt", encoding="utf-8").read())


if __name__ == "__main__":
    main()

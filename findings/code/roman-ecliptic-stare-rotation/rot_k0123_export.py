"""Export the K0123 (805180 = 2016 CY371) light curve: an ALCDEF draft, a plain CSV, the phase-folded points for the
Skydex page, and a figure. Descriptive only: P_rot, amplitude and labels come from rot_results.py (scheme B) and are
not refitted here, apart from the drawn two-harmonic curve.

Usage: python -I rot_k0123_export.py <phot dir> <k_exposures.csv> <rotation_objects.csv> <out dir>
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

OID = "K0123"
FILT = {0: "F146", 1: "F106", 2: "F158"}


def mjd_of(iso):
    return (pd.Timestamp(iso) - pd.Timestamp("1858-11-17")).total_seconds() / 86400.0


def main():
    phot, ecsv, robj, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3], Path(sys.argv[4])
    out.mkdir(parents=True, exist_ok=True)
    R = pd.read_csv(robj).set_index("oid").loc[OID]
    P = float(R.P_rot_h)
    E = pd.read_csv(ecsv, dtype={"exp": str})
    E["mjd_mid"] = [mjd_of(s) + x / 172800.0 for s, x in zip(E.start, E.exptime)]
    p = pd.read_parquet(phot / f"phot_{OID}.parquet")
    p = p[(p.kind == "object") & (p.usable == True)].merge(E[["iexp", "mjd_mid", "visit", "exp"]], on="iexp")  # noqa: E712
    p = p.sort_values("mjd_mid")
    fnu = p.F2 * p.conv
    efnu = p.e2 * p.conv
    p["ab"] = 31.4 - 2.5 * np.log10(fnu)
    p["ab_err"] = 1.0857 * efnu / fnu
    p["rel"] = -2.5 * np.log10(p.F2 / p.Fseg)
    p["filter"] = p.block.map(FILT)
    p["jd_utc"] = p.mjd_mid + 2400000.5
    t0 = float(p.jd_utc.min())
    p["phase"] = ((p.jd_utc - t0) * 24.0 / P) % 1.0
    # two-harmonic curve at P_rot (drawing only)
    w = 2 * np.pi * (p.jd_utc - t0) * 24.0 / P
    A = np.column_stack([np.ones(len(p))] + [f(k * w) for k in (1, 2) for f in (np.cos, np.sin)])
    c = np.linalg.lstsq(A / p.ab_err.values[:, None], p.rel.values / p.ab_err.values, rcond=None)[0]
    ph = np.linspace(0, 1, 101)
    W = 2 * np.pi * ph
    curve = c[0] + sum(c[1 + 2 * i] * np.cos((i + 1) * W) + c[2 + 2 * i] * np.sin((i + 1) * W) for i in range(2))
    cols = ["jd_utc", "filter", "ab", "ab_err", "rel", "phase", "visit", "exp", "det"]
    p[cols].to_csv(out / "k0123_lightcurve.csv", index=False, float_format="%.6f")
    print(f"{OID}: {len(p)} usable epochs, P_rot {P} h, curve peak-to-peak {curve.max() - curve.min():.3f} mag")
    # Skydex phase plot (relative magnitude, two cycles not needed)
    series = []
    colors = {"F146": "#2563eb", "F106": "#16a34a", "F158": "#dc2626"}
    for f in ("F106", "F146", "F158"):
        q = p[p["filter"] == f]
        series.append({"label": f"Roman {f}", "color": colors[f], "style": "points",
                       "points": [[round(a, 4), round(b, 4), round(e, 4)] for a, b, e in zip(q.phase, q.rel, q.ab_err)]})
    series.append({"label": "two-harmonic fit", "color": "#111827", "style": "line",
                   "points": [[round(a, 3), round(b, 4)] for a, b in zip(ph, curve)]})
    json.dump({"mode": "phase", "x_label": f"Rotational phase (P = {P:.3f} h, double-peaked)",
               "y_label": "Magnitude relative to segment mean", "invert_y": True, "series": series},
              open(out / "k0123_phase_plot.json", "w"), indent=1)
    # ALCDEF draft: one block per filter segment; contact fields left for the submitter
    lines = []
    for f in ("F146", "F106", "F158"):
        q = p[p["filter"] == f]
        t_first = pd.Timestamp("1858-11-17") + pd.to_timedelta(float(q.mjd_mid.iloc[0]), unit="D")
        lines += ["STARTMETADATA", "REVISEDDATA=FALSE", "OBJECTNUMBER=805180", "OBJECTNAME=2016 CY371", "MPCDESIG=2016 CY371",
                  f"SESSIONDATE={t_first:%Y-%m-%d}", f"SESSIONTIME={t_first:%H:%M:%S}",
                  "CONTACTNAME=<SUBMITTER NAME>", "CONTACTINFO=[<SUBMITTER EMAIL>]",
                  "OBSERVERS=Roman Space Telescope program 1083 (STScI)", "FACILITY=Nancy Grace Roman Space Telescope",
                  "MPCCODE=289", "TELESCOPE=2.4m", "DETECTOR=WFI H4RG-10 (WFI" + f"{int(q.det.iloc[0]):02d})",
                  "FILTER=C", "MAGBAND=<CHOOSE: no ALCDEF band matches Roman " + f + "; ask the ALCDEF maintainer>","STANDARD=NONE", "DIFFERMAGS=TRUE", "DIFFZEROMAG=-99.9", "LTCAPP=NONE",
                  "LTCTYPE=NONE", "REDUCEDMAGS=NONE", "DELIMITER=PIPE",
                  f"COMMENT=Roman WFI {f} (no ALCDEF code for this band); magnitudes relative to this block's mean",
                  "COMMENT=Forced trailed-PSF photometry on difference images of public L2 data (MAST, program 1083)",
                  f"COMMENT=P_rot {P:.3f} +- {float(R.sig_P_rot_h):.3f} h, amplitude {float(R.amp_mag):.2f} mag, super-fast-rotator candidate",
                  "COMMENT=JD UTC at mid-exposure (294.1 s), not light-time corrected",
                  "ENDMETADATA"]
        lines += [f"DATA={a:.6f}|{b:+.4f}|{e:.4f}" for a, b, e in zip(q.jd_utc, q.rel, q.ab_err)]
        lines += ["ENDDATA"]
    (out / "k0123_alcdef_DRAFT.txt").write_text("\n".join(lines) + "\n", encoding="ascii")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6.4, 4.0), dpi=150)
        for f in ("F106", "F146", "F158"):
            q = p[p["filter"] == f]
            ax.errorbar(q.phase, q.rel, q.ab_err, fmt="o", ms=3, lw=0.6, color=colors[f], label=f"Roman {f}")
        ax.plot(ph, curve, "k-", lw=1.2, label="two-harmonic fit")
        ax.invert_yaxis()
        ax.set_xlabel(f"Rotational phase (P = {P:.3f} h, zero at JD {t0:.5f})")
        ax.set_ylabel("Relative magnitude")
        ax.set_title("805180 (2016 CY371), Roman WFI, 2026-09-30/10-01")
        ax.legend(fontsize=7, loc="lower right")
        fig.tight_layout()
        fig.savefig(out / "k0123_phase.png")
    except ImportError:
        print("matplotlib not available; no figure")


if __name__ == "__main__":
    main()

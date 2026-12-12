"""Roman colours of cold brown dwarfs from ATMO 2020 spectra, and a check against the empirical late-T colours.

Photon-counting AB magnitudes through the SPLAT Roman-WFI curves (F062, F087, F129, F146, F158) and MKO J (the SPLAT
mko_j curve, Vega system using a Vega spectrum is avoided: MKO J(Vega) = J(AB) - 0.94, Tokunaga & Vacca 2005 table:
J AB-Vega offset 0.94). Reported per Teff (250-1000 K), log g 4.0/4.5/5.0, chemistry CEQ, NEQ weak, NEQ strong:
F146 - J(MKO, Vega), F087 - F146, F062 - F146.

Usage: uv run --no-sync python tools/model_colours.py data/ext/atmo2020/atmosphere_models <splat_filter_dir> outputs/phaseB/model_colours.csv
"""
import glob
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd

C = 2.99792458e14  # micron/s


def curve(path):
    a = np.loadtxt(gzip.open(path, "rt"), comments="#")
    return a[:, 0], a[:, 1]


def abmag(wl, fl, cw, ct):
    """wl micron, fl W/m2/micron (any scale); photon-counting AB (to an arbitrary common zero point)."""
    t = np.interp(wl, cw, ct, left=0, right=0)
    num = np.trapezoid(fl * t * wl, wl)
    den = np.trapezoid(t * C / wl, wl)  # f_nu reference: int T c/lam dlam
    return -2.5 * np.log10(num / den)


def main():
    mdir, fdir, out = sys.argv[1:4]
    bands = {b: curve(os.path.join(fdir, f"Roman-WFI_{b}.txt.gz")) for b in ("F062", "F087", "F129", "F146", "F158")}
    bands["J"] = curve(os.path.join(fdir, "mko_j.txt.gz"))
    rows = []
    for chem in ("CEQ", "NEQ_weak", "NEQ_strong"):
        for f in glob.glob(os.path.join(mdir, f"{chem}_spectra", "spec_T*_lg*.txt")):
            m = re.search(r"spec_T(\d+)_lg([\d.]+)_", os.path.basename(f))
            teff, lg = int(m.group(1)), float(m.group(2))
            if teff > 1000 or lg not in (4.0, 4.5, 5.0):
                continue
            a = np.loadtxt(f, comments="#")
            wl, fl = a[:, 0], np.clip(a[:, 1], 0, None)
            mags = {b: abmag(wl, fl, *c) for b, c in bands.items()}
            rows.append(dict(chem=chem, teff=teff, logg=lg,
                             F146_minus_JMKOvega=round(mags["F146"] - (mags["J"] - 0.94), 3),
                             F087_minus_F146=round(mags["F087"] - mags["F146"], 3),
                             F062_minus_F146=round(mags["F062"] - mags["F146"], 3),
                             F129_minus_F146=round(mags["F129"] - mags["F146"], 3),
                             F087_minus_F129=round(mags["F087"] - mags["F129"], 3)))
    t = pd.DataFrame(rows).sort_values(["chem", "logg", "teff"])
    t.to_csv(out, index=False)
    print(t[t.logg == 4.5].to_string(index=False))


if __name__ == "__main__":
    main()

"""Phase B1: what Roman F146 can see at Vega's distance, compared with WISE W2, using real late-T and Y dwarfs.

Empirical, no atmosphere model:
  * UltracoolSheet v2 (Best, Dupuy, Liu et al.; Zenodo 10.5281/zenodo.15802304): MKO J, W2 (CatWISE/AllWISE as
    compiled there), parallax (plx_formula), IR spectral type.
  * Synthetic Roman F146 (AB) from SpeX spectra (Sanghi, Liu, Best et al.; Zenodo 10.5281/zenodo.11199779), M6-T9.
    Joined by name; gives the F146(AB) - J(MKO, Vega) colour against spectral type.
  * Y dwarfs have no SpeX spectra: F146 - J is taken as the median of T8-T9 (stated as an assumption; the spread of
    T8-T9 is reported).
Each object with plx/err > 5 is moved to Vega's distance (plx 130.23 mas). Its F146(AB) and W2 there are printed
against spectral type, with the F146 limits of program 1085 (single 25.75, 5-exposure stack about 26.6, 20-exposure
stack about 27.4, from depth.csv plus sqrt(N) scaling, to be measured).

Usage: uv run --no-sync python tools/reach.py data/ext/ucs_main.csv data/ext/synthphot_sanghi.csv outputs/phaseB/reach.csv
"""
import re
import sys

import numpy as np
import pandas as pd

PLX_VEGA = 130.23


def sptnum(s):
    m = re.match(r"\s*([MLTY])\s*(\d+(?:\.\d+)?)", str(s))
    if not m:
        return np.nan
    return {"M": 0, "L": 10, "T": 20, "Y": 30}[m.group(1)] + float(m.group(2))


def main():
    ucs, syn, out = sys.argv[1:4]
    u = pd.read_csv(ucs, low_memory=False)
    s = pd.read_csv(syn)
    u["spt"] = u["spt_ir"].map(sptnum)
    u = u[(u.spt >= 26) & u.plx_formula.notna() & (u.plx_formula / u.plxerr_formula > 5)].copy()
    s = s.rename(columns={"Name": "name"})[["name", "Roman_F146"]]
    u = u.merge(s, on="name", how="left")
    u["c146"] = u.Roman_F146 - u.J_MKO
    late_t = u[(u.spt >= 28) & (u.spt < 30)].c146.dropna()
    c_y = late_t.median()
    print(f"F146(AB) - J(MKO): T8-T9 median {c_y:.2f}, 16-84% {late_t.quantile(.16):.2f}..{late_t.quantile(.84):.2f}, "
          f"n={len(late_t)}")
    u["F146_est"] = np.where(u.Roman_F146.notna(), u.Roman_F146, u.J_MKO + c_y)
    dm = 5 * np.log10(PLX_VEGA / u.plx_formula)  # m_at_vega = m + 5 log10(plx_vega/plx)... brighter when nearer
    u["F146_at_vega"] = u.F146_est - dm
    u["W2_at_vega"] = u.W2 - dm
    u["J_at_vega"] = u.J_MKO - dm
    cols = ["name", "spt_ir", "spt", "plx_formula", "J_MKO", "W2", "F146_est", "F146_at_vega", "W2_at_vega"]
    u[cols].sort_values("spt").to_csv(out, index=False)
    g = u.groupby(np.floor(u.spt)).agg(n=("name", "size"), F146_med=("F146_at_vega", "median"),
                                       F146_max=("F146_at_vega", "max"), W2_med=("W2_at_vega", "median"),
                                       W2_max=("W2_at_vega", "max"))
    print(g.round(2).to_string())
    for lim in (25.75, 26.6, 27.4):
        sel = u[u.F146_at_vega < lim]
        print(f"F146 < {lim}: n={len(sel)}, latest type {sel.spt.max()}, faintest W2 at Vega {sel.W2_at_vega.max():.2f}")
    print("objects with F146 at Vega in 25-28.5:")
    print(u[(u.F146_at_vega > 25) & (u.F146_at_vega < 28.5)][cols].sort_values("F146_at_vega").round(2).to_string())


if __name__ == "__main__":
    main()

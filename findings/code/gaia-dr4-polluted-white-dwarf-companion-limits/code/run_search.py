"""Amendment 1: search driver. Applies search.analyse to every star of a sample (12 processes), with the
pre-registered noise model; saves one npz per star in out/<tag>/ and a summary csv. No thresholds applied here.
Usage: python run_search.py data/s40.csv s40"""
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

import search

nm = pd.read_csv("data/noise_model.csv")


def s_of_G(G):
    k = int(np.clip(np.searchsorted(nm.g_hi.values, G, side="right"), 0, len(nm) - 1))
    return float(nm.s_G.values[k])


def one(args):
    sid, G, m_wd, plx, tag = args
    out = f"out/{tag}/{sid}.npz"
    if os.path.exists(out):
        return sid, "cached"
    ep = f"data/ep/ep_{sid}.csv"
    if not os.path.exists(ep):
        return sid, "no epoch file"
    try:
        r = search.analyse(ep, s_of_G(G), m_wd, plx, seed=int(sid % 2 ** 32))
    except Exception as ex:  # noqa
        return sid, f"error {ex!r}"
    if not r["ok"]:
        np.savez(out, ok=False, n_transit=r["n_transit"])
        return sid, "too few transits"
    inj = r.pop("inj")
    np.savez(out, **{k: np.asarray(v) for k, v in r.items()}, **{f"inj_{k}": v for k, v in inj.items()})
    return sid, "ok"


if __name__ == "__main__":
    sample, tag = sys.argv[1], sys.argv[2]
    os.makedirs(f"out/{tag}", exist_ok=True)
    s = pd.read_csv(sample, dtype={"source_id": "int64"})
    m = s.corrected_mass.fillna(s.gaia_mass).fillna(0.6) if "corrected_mass" in s else pd.Series(0.6, index=s.index)
    jobs = [(int(r.source_id), float(r.phot_g_mean_mag), float(mm), float(r.parallax), tag)
            for r, mm in zip(s.itertuples(), m)]
    with Pool(12) as pool:
        res = pool.map(one, jobs, chunksize=4)
    st = pd.DataFrame(res, columns=["source_id", "status"])
    st.to_csv(f"out/{tag}_status.csv", index=False)
    print(st.status.str.split().str[0].value_counts().to_dict())

"""Rotation pipeline, post-publication correction of 2026-12-14 (docs/04_prereg_rotation.md, section 11).

An audit found one epoch at which the forced position of three objects is about 37 px from their own track
(detector 10, exposure index 50: K0014, K0074, K0086). The R3 photometry there measures empty sky but was kept as usable.

  sweep  <r3 dir> <out csv>
      For each selected object, per detector and block: fit a quadratic in time to the forced positions (xmid, ymid),
      three passes, dropping epochs with residual > max(1 px, 5 x median residual). Lists every epoch whose residual
      exceeds 3 px. Reads only object rows; uses no fluxes for the decision (the flux ratio is reported, not used).
  apply  <r3 dir> <bad csv> <new phot dir>
      Copies <r3>/phot to <new phot dir> and sets usable = False for the listed (oid, det, iexp), for the object and
      for its null trails at that epoch, so that object and nulls keep the same epochs. Nothing in <r3>/phot changes.
  splice <frozen periods.json> <rerun periods.json> <bad csv> <out periods.json>
      Takes the rows of the listed objects from the rerun and every other row, and the run-level numbers, from the
      frozen file. rot_period.py draws all objects' bootstraps from one random stream, so a rerun changes the
      bootstrap errors (and empirical FAPs, by <= 0.001) of untouched objects; splicing keeps those as published.

Usage: python -I rot_badepoch.py sweep|apply|splice ...
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

RES_PX = 3.0


def sweep(r3, out):
    sel = {o["oid"] for o in json.load(open(r3 / "period_emp/periods.json"))["objects"]}
    rows, nep = [], 0
    for f in sorted((r3 / "phot").glob("phot_K*.parquet")):
        oid = f.stem.split("_")[1]
        if oid not in sel:
            continue
        d = pd.read_parquet(f, columns=["det", "block", "iexp", "t_h", "xmid", "ymid", "F2", "Fseg", "usable", "kind"])
        for (det, blk), g in d[d.kind == "object"].groupby(["det", "block"]):
            if len(g) < 6:
                continue
            t = g.t_h.to_numpy() - g.t_h.mean()
            x, y = g.xmid.to_numpy(), g.ymid.to_numpy()
            keep = np.ones(len(g), bool)
            for _ in range(3):
                res = np.hypot(x - np.polyval(np.polyfit(t[keep], x[keep], 2), t),
                               y - np.polyval(np.polyfit(t[keep], y[keep], 2), t))
                keep = res < max(1.0, 5 * np.median(res))
            nep += len(g)
            for i in np.where(res > RES_PX)[0]:
                r = g.iloc[i]
                rows.append({"oid": oid, "det": int(det), "block": int(blk), "iexp": int(r.iexp),
                             "offset_px": round(float(res[i]), 1), "usable_as_published": bool(r.usable),
                             "flux_over_segment_median": round(float(r.F2 / r.Fseg), 3)})
    T = pd.DataFrame(rows)
    T.to_csv(out, index=False, lineterminator="\n")
    print(f"objects {len(sel)}, object epochs checked {nep}, displaced by > {RES_PX} px: {len(T)}")
    print(T.to_string(index=False))


def apply(r3, bad, new):
    B = pd.read_csv(bad)
    shutil.copytree(r3 / "phot", new)
    for oid, g in B.groupby("oid"):
        f = new / f"phot_{oid}.parquet"
        P = pd.read_parquet(f)
        m = np.zeros(len(P), bool)
        for r in g.itertuples():
            m |= ((P.det == r.det) & (P.iexp == r.iexp)).to_numpy()
        print(oid, "rows set unusable", int(m.sum()), "of which usable before", int(P.usable[m].sum()))
        P.loc[m, "usable"] = False
        P.to_parquet(f, index=False)


def splice(frozen, rerun, bad, out):
    oids = set(pd.read_csv(bad).oid)
    J = json.load(open(frozen))
    R = {o["oid"]: o for o in json.load(open(rerun))["objects"]}
    J["objects"] = [R[o["oid"]] if o["oid"] in oids else o for o in J["objects"]]
    J["spliced_2026-12-14"] = sorted(oids)
    out.parent.mkdir(parents=True, exist_ok=True)
    json.dump(J, open(out, "w"))
    print("spliced", sorted(oids), "->", out)


if __name__ == "__main__":
    a = [Path(x) for x in sys.argv[2:]]
    {"sweep": sweep, "apply": apply, "splice": splice}[sys.argv[1]](*a)

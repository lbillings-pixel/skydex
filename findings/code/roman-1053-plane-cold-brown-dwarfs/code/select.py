"""Stage A selection (docs/prereg.md), shared by the 1062 positive control and the 1053 search.

Usage: python -I select.py <analysis dir (holds RULES.json)> <cats dir>/<pid> <out dir>
Outputs in <out dir>:
  passes.csv      cell, pass, F129/F184/F062 visit ids and time_mean (pass construction as pre-registered)
  pairs.parquet   every F129 source with S/N >= snr_f129_min matched between pass A and B (both passes' measurements
                  and per-pass rule flags) -- used for the recall (R1) and chance (R2) controls
  stageA.csv      sources passing every rule in both passes, merged across overlapping cells
  cutflow.json    counts per rule; cells skipped and why
Refuses to run if RULES.json's sha256 differs from the pre-registered value.
"""
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

RULES_SHA256 = "0a81dbc1cca227592629f5cad19a11b9d07ccc0eb3a382cb48adfd5dae5e0937"


def load_rules(adir):
    raw = (adir / "RULES.json").read_bytes()
    h = hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest()
    if h != RULES_SHA256:
        sys.exit(f"RULES.json sha256 {h} differs from the pre-registered {RULES_SHA256}; refusing to run")
    return json.loads(raw)


def build_passes(index):
    """Per cell: F129 visits ordered by time_mean; each paired with the nearest-in-time F184 and F062 visit."""
    by = defaultdict(lambda: defaultdict(list))
    for r in index:
        if r.get("rows", 0) == 0:  # amendment A2: empty catalogues (no rows, no PSF columns) are not visits
            continue
        t = pd.Timestamp(r["coadd_info.time_mean"]) if r["coadd_info.time_mean"] else None
        by[r["cell"]][r["filter"]].append((t, r["visit"]))
    passes, skipped = [], {}
    for cell, d in sorted(by.items()):
        f129 = sorted(v for v in d.get("f129", []) if v[0] is not None)
        if len(f129) < 2 or not d.get("f184"):
            skipped[cell] = f"{len(f129)} F129 visit(s) with times; {len(d.get('f184', []))} F184"
            continue
        for p, (t, v) in zip("AB", f129[:2]):
            near = lambda lst: min(lst, key=lambda x: abs((x[0] - t).total_seconds())) if lst else (None, None)
            t184, v184 = near([x for x in d["f184"] if x[0] is not None])
            t062, v062 = near([x for x in d.get("f062", []) if x[0] is not None])
            passes.append({"cell": cell, "pass": p, "v129": v, "t129": t, "v184": v184, "t184": t184,
                           "v062": v062, "t062": t062})
    return pd.DataFrame(passes), skipped


def read(cdir, cell, visit, filt):
    if visit is None or (isinstance(visit, float) and np.isnan(visit)):  # no visit in this filter (stored as NaN)
        return None
    t = pq.read_table(cdir / cell / f"{visit}_{filt}.parquet").to_pandas()
    if not len(t) or "ra_psf" not in t:
        return None
    t["ra_u"] = t.ra_psf.where(np.isfinite(t.ra_psf), t.ra)
    t["dec_u"] = t.dec_psf.where(np.isfinite(t.dec_psf), t.dec)
    return t[np.isfinite(t.ra_u) & np.isfinite(t.dec_u)].reset_index(drop=True)


def xy(t, ra0, dec0):
    return np.c_[(t.ra_u.values - ra0) * np.cos(np.radians(dec0)) * 3600.0, (t.dec_u.values - dec0) * 3600.0]


def mag(f, zp):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(f > 0, zp - 2.5 * np.log10(f), np.nan)


def one_pass(cdir, row, R):
    a, b, c = read(cdir, row.cell, row.v129, "f129"), read(cdir, row.cell, row.v184, "f184"), read(cdir, row.cell, row.v062, "f062")
    ra0, dec0 = float(a.ra_u.median()), float(a.dec_u.median())
    pa_, pb = xy(a, ra0, dec0), xy(b, ra0, dec0)
    ta, tb = cKDTree(pa_), cKDTree(pb)
    zp = R["ab_zeropoint_njy"]
    out = pd.DataFrame({"ra": a.ra_u, "dec": a.dec_u, "f129": a.psf_flux, "e129": a.psf_flux_err,
                        "ext129": a.is_extended.astype(bool), "flags129": a.psf_flags, "img129": a.image_flags})
    d184, i184 = tb.query(pa_, k=1)
    i184 = np.where(np.isfinite(d184), i184, 0)
    out["d184"] = d184
    out["f184"] = b.psf_flux.values[i184]
    out["e184"] = b.psf_flux_err.values[i184]
    out["flags184"] = b.psf_flags.values[i184]
    out["sn129"] = out.f129 / out.e129
    out["sn184"] = out.f184 / out.e184
    out["m129"], out["m184"] = mag(out.f129.values, zp), mag(out.f184.values, zp)
    out["c"] = out.m129 - out.m184
    with np.errstate(divide="ignore", invalid="ignore"):
        out["sig_c"] = 1.0857 * np.sqrt((out.e129 / out.f129) ** 2 + (out.e184 / out.f184) ** 2)
    rb = R["blend_radius_arcsec"]
    n129 = np.array([len(x) for x in ta.query_ball_point(pa_, rb)]) - 1
    n184 = np.array([len(x) for x in tb.query_ball_point(pa_, rb)])
    n184 = n184 - (d184 <= rb)  # do not count the matched F184 row itself
    out["nbr"] = n129 + n184
    out["D1"] = out.d184 <= R["match_f184_arcsec"]
    out["D2"] = (out.sn129 >= R["snr_f129_min"]) & (out.sn184 >= R["snr_f184_min"]) & (out.f129 > 0) & (out.f184 > 0)
    out["Q1"] = ~out.ext129 if R["f129_point_source"] else True
    out["Q2"] = out.nbr == 0
    out["K1"] = out.c < R["k1_c_max"]
    out["K2"] = (out.c + 2 * out.sig_c) < R["k2_c_plus_2sig_max"]
    v1 = np.ones(len(out), bool)
    out["m062"] = np.nan
    if c is not None and len(c):
        tc = cKDTree(xy(c, ra0, dec0))
        d062, i062 = tc.query(pa_, k=1)
        i062 = np.where(np.isfinite(d062), i062, 0)
        m062 = mag(c.psf_flux.values[i062], zp)
        near = d062 <= R["v1_f062_radius_arcsec"]
        out.loc[near, "m062"] = m062[near]
        v1 = ~(near & np.isfinite(m062) & ((m062 - out.m129.values) < R["v1_f062_minus_f129_min"]))
        out["has062"] = True
    else:
        out["has062"] = False
    out["V1"] = v1
    out["ok"] = out[["D1", "D2", "Q1", "Q2", "K1", "K2", "V1"]].all(axis=1)
    return out, ra0, dec0


def main():
    adir, cdir, odir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    odir.mkdir(parents=True, exist_ok=True)
    R = load_rules(adir)
    index = [json.loads(x) for x in (cdir / "index.jsonl").read_text().splitlines()]
    passes, skipped = build_passes(index)
    passes.to_csv(odir / "passes.csv", index=False)
    flags = ["D1", "D2", "Q1", "Q2", "K1", "K2", "V1"]
    cut = {"cells_searched": 0, "cells_skipped": skipped, "f129_rows": 0, "sn_ok_pairs": 0}
    seq = {f"{p}_{k}": 0 for p in "AB" for k in ["D1", "D1D2", "D1D2Q1", "D1D2Q1Q2", "+K1", "+K2", "+V1"]}
    pair_tabs, cands = [], []
    for cell, g in passes.groupby("cell"):
        g = g.set_index("pass")
        A, ra0, dec0 = one_pass(cdir, g.loc["A"], R)
        B, _, _ = one_pass(cdir, g.loc["B"], R)
        cut["cells_searched"] += 1
        cut["f129_rows"] += len(A) + len(B)
        for p, T in (("A", A), ("B", B)):
            m = T.D1.copy(); seq[f"{p}_D1"] += int(m.sum())
            m &= T.D2; seq[f"{p}_D1D2"] += int(m.sum())
            m &= T.Q1; seq[f"{p}_D1D2Q1"] += int(m.sum())
            m &= T.Q2; seq[f"{p}_D1D2Q1Q2"] += int(m.sum())
            for k in ("K1", "K2", "V1"):
                m &= T[k]; seq[f"{p}_+{k}"] += int(m.sum())
        As = A[A.sn129 >= R["snr_f129_min"]].reset_index(drop=True)
        Bs = B[B.sn129 >= R["snr_f129_min"]].reset_index(drop=True)
        if not len(As) or not len(Bs):
            continue
        tB = cKDTree(np.c_[(Bs.ra.values - ra0) * np.cos(np.radians(dec0)) * 3600, (Bs.dec.values - dec0) * 3600])
        d, i = tB.query(np.c_[(As.ra.values - ra0) * np.cos(np.radians(dec0)) * 3600, (As.dec.values - dec0) * 3600], k=1)
        ok = d <= R["pass_match_arcsec"]
        pa_, pb = As[ok].reset_index(drop=True), Bs.iloc[i[ok]].reset_index(drop=True)
        keep = ["ra", "dec", "m129", "m184", "c", "sig_c", "sn129", "sn184", "m062", "has062", "nbr", "ext129",
                "flags129", "flags184", "img129"] + flags + ["ok"]
        pt = pd.concat([pa_[keep].add_suffix("_A"), pb[keep].add_suffix("_B")], axis=1)
        pt.insert(0, "cell", cell)
        pt["sep_AB"] = d[ok]
        cut["sn_ok_pairs"] += len(pt)
        pair_tabs.append(pt)
        both = pt[pt.ok_A & pt.ok_B]
        if len(both):
            cands.append(both)
    pairs = pd.concat(pair_tabs, ignore_index=True) if pair_tabs else pd.DataFrame()
    pairs.to_parquet(odir / "pairs.parquet", index=False)
    cut["sequential"] = seq
    if cands:
        cand = pd.concat(cands, ignore_index=True)
        cand["sn_min"] = cand[["sn129_A", "sn129_B"]].min(axis=1)
        cand = cand.sort_values("sn_min", ascending=False).reset_index(drop=True)
        x = np.c_[cand.ra_A.values * np.cos(np.radians(cand.dec_A.values)) * 3600, cand.dec_A.values * 3600]
        groups = cKDTree(x).query_ball_point(x, R["merge_arcsec"])
        taken, rows = set(), []
        for j, grp in enumerate(groups):
            if j in taken:
                continue
            taken.update(grp)
            r = cand.iloc[j].copy()
            r["n_cells"] = len({cand.cell.iloc[q] for q in grp})
            rows.append(r)
        stage = pd.DataFrame(rows).reset_index(drop=True)
    else:
        stage = pd.DataFrame()
    stage.to_csv(odir / "stageA.csv", index=False)
    cut["stageA_merged"] = len(stage)
    (odir / "cutflow.json").write_text(json.dumps(cut, indent=1, default=str))
    print(json.dumps({k: v for k, v in cut.items() if k != "cells_skipped"} | {"cells_skipped": len(skipped)}, indent=1))


if __name__ == "__main__":
    main()

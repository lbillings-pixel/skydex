"""Stage 2 of the frozen PFAC T-dwarf plan (pf/PLAN.md, stage 2 + A4/A5), on forced photometry (tools/pf_forced.py).

Per stage-1 source:
- A5: C1 F129-F158 <= c129_158_max and C2 F158-F184 <= c158_184_max on the forced means over every covering visit;
  F129 visits must agree (chi2 p >= chi2_p_min).
- Final colour rule (stage 2 item 2, A4 cuts): F087-F129 >= c087_129_min with F087 measured if S/N >= 3, else its
  2-sigma flux limit (lower limit on the colour); same for F106-F129 >= c106_129_min.
- Per-visit check (item 4; defined 2026-12-11 before any candidate was viewed): in F158 and F184, the inverse-variance
  mean without the single highest-S/N visit must still have S/N >= 5 (a band with one visit is flagged, not failed).
- Catalogue-level vetoes (item 3): (a) a source with F158 < 18 within 3"; (b) another source within 0.5" with F158 flux
  >= 0.5x the candidate's; (e) within 1" of a published PFAC transient. Vetoes (a) diffraction spikes, (c) galaxy disk
  and (d) stamp edge/mask are judged on the review sheets (tools/pf_sheet.py) and entered by hand in the output.
Prints counts and reasons; writes the table.

Usage: python -I pf_stage2.py <prefix> pf/stage1.csv pf/stage1_edgefix.csv pf/sources.parquet pf/pfac_transients.csv
       pf/rule.json <out.csv>
"""
import sys, json
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

pre, st1f, fixf, srcf, trf, rulef, outf = sys.argv[1:8]
R = json.load(open(rulef))
Bd = pd.read_csv(pre + "_bands.csv")
V = pd.read_csv(pre + "_visits.csv", dtype={"visit": str})
S1 = pd.read_csv(st1f)
S1["name"] = S1.cell + "_" + S1.sid.astype(str)
fx = pd.read_csv(fixf)
for _, r in fx.iterrows():  # edge source measured in the overlapping cell
    i = np.where(np.hypot((S1.ra - r.ra) * np.cos(np.radians(r.dec)), S1.dec - r.dec) * 3600 < 0.1)[0]
    S1.loc[S1.index[i], "name"] = r.cell + "_" + str(int(r.sid))
S = pd.read_parquet(srcf, columns=["ra", "dec", "f_f158", "m_f158"])
T = pd.read_csv(trf)


def xyz(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


tree = cKDTree(xyz(S.ra.values, S.dec.values))
AS = np.radians(1 / 3600)
rows = []
for _, s in S1.iterrows():
    b = Bd[Bd.name == s["name"]].set_index("filter")
    v = V[V.name == s["name"]]
    o = dict(name=s["name"], ra=s.ra, dec=s.dec, reasons=[], flags=[])
    if not {"f129", "f158", "f184"} <= set(b.index):
        o["reasons"].append("no forced F129/F158/F184")
        rows.append(o)
        continue
    m = {f: b.loc[f, "mag"] if f in b.index else np.nan for f in ["f087", "f106", "f129", "f158", "f184"]}
    o.update({f"m_{f}": m[f] for f in m})
    o.update({f"snr_{f}": (b.loc[f, "snr"] if f in b.index else np.nan) for f in m})
    o["c129_158"], o["c158_184"] = m["f129"] - m["f158"], m["f158"] - m["f184"]
    o["p129"] = b.loc["f129", "p_const"]
    if not o["c129_158"] <= R["c129_158_max"]:
        o["reasons"].append(f"C1 F129-F158 {o['c129_158']:+.2f}")
    if not o["c158_184"] <= R["c158_184_max"]:
        o["reasons"].append(f"C2 F158-F184 {o['c158_184']:+.2f}")
    if b.loc["f129", "nvis"] >= 2 and not o["p129"] >= R["chi2_p_min"]:
        o["reasons"].append(f"F129 visits disagree (p {o['p129']:.1e})")
    for f, key, cut in (("f087", "c087_129", R["c087_129_min"]), ("f106", "c106_129", R["c106_129_min"])):
        if f not in b.index:
            o["flags"].append(f"no {f.upper()} coverage")
            o[key] = np.nan
            continue
        if b.loc[f, "snr"] >= 3:
            o[key], o[key + "_kind"] = m[f] - m["f129"], "measured"
        else:
            o[key], o[key + "_kind"] = b.loc[f, "mag_2sig_limit"] - m["f129"], "lower limit"
        if not o[key] >= cut:
            o["reasons"].append(f"{f.upper()}-F129 {o[key]:.2f} ({o[key + '_kind']}) < {cut:.2f}")
    for f in ("f158", "f184"):
        vv = v[(v["filter"] == f) & np.isfinite(v.flux) & (v.err > 0)]
        if len(vv) < 2:
            o["flags"].append(f"{f.upper()} single visit")
            continue
        vv = vv.drop(index=(vv.flux / vv.err).idxmax())
        w = 1 / vv.err ** 2
        snr = (vv.flux * w).sum() / w.sum() * np.sqrt(w.sum())
        o[f"snr_drop1_{f}"] = snr
        if not snr >= 5:
            o["reasons"].append(f"per-visit: {f.upper()} S/N {snr:.1f} without its best visit")
    p = xyz(np.array([s.ra]), np.array([s.dec]))[0]
    nb = tree.query_ball_point(p, 3 * AS)
    d = np.degrees(np.arccos(np.clip(xyz(S.ra.values[nb], S.dec.values[nb]) @ p, -1, 1))) * 3600
    me = np.argmin(d) if len(d) else None
    f0 = S.f_f158.values[nb][me] if me is not None and d[me] < 0.1 else s.f_f158
    for j, dj in zip(nb, d):
        if dj < 0.1:
            continue
        if S.m_f158.values[j] < 18:
            o["reasons"].append(f"veto a: F158 {S.m_f158.values[j]:.1f} source at {dj:.1f}\"")
        if dj < 0.5 and S.f_f158.values[j] >= 0.5 * f0:
            o["reasons"].append(f"veto b: blend, source at {dj:.2f}\" with {S.f_f158.values[j] / f0:.1f}x the flux")
    dt = np.hypot((T.ra - s.ra) * np.cos(np.radians(s.dec)), T.dec - s.dec) * 3600
    if (dt < 1).any():
        o["reasons"].append(f"veto e: published transient {T.loc[dt.idxmin()].iloc[0]} at {dt.min():.2f}\"")
    o["n_nb3"] = int((d >= 0.1).sum())
    rows.append(o)
O = pd.DataFrame(rows)
O["pass_auto"] = O.reasons.apply(len) == 0
O["reasons"] = O.reasons.apply("; ".join)
O["flags"] = O["flags"].apply("; ".join)
O.to_csv(outf, index=False)
print(f"stage-1 sources {len(O)}; pass the automatic stage-2 checks: {int(O.pass_auto.sum())}")
from collections import Counter
c = Counter(r.split(" ")[0] + " " + r.split(" ")[1] if r.startswith("veto") else r.split(" ")[0] for rs in O.reasons for r in rs.split("; ") if r)
print("failure reasons (a source can have several):", dict(c))
print("flags:", dict(Counter(f for fs in O["flags"] for f in fs.split("; ") if f)))

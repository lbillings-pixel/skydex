"""Photometric subtype and distance for stage-2 survivors (pf/PLAN.md "Classification and distances").

Colours from forced photometry (<prefix>_bands.csv of tools/pf_forced.py): F087-F106, F106-F129, F129-F158, F158-F184,
with the A4 offset applied to the TEMPLATES' F106-F129 (data - template = A4_OFFSET). F087 below S/N 3 enters as a 2-sigma
limit: templates whose F087-F129 is bluer than the limit are penalised by ((limit - colour)/sigma)^2, redder ones not.
chi2 against every field + subdwarf library spectrum M7-T9 (pf/library_colours.csv; colour errors from the forced errors);
best = lowest chi2, range = library spectra within delta chi2 < 2.3. Distance from M_F129 (pf/templates.csv, Dupuy & Liu
2012 + synthetic F129 - J) at the best integer subtype, with 0.39 mag (Dupuy & Liu rms) and 0.25 mag (A9 flux scale) added in quadrature; Z = d sin b + 27 pc.

Usage: python -I pf_type.py <prefix>_bands.csv pf/library_colours.csv pf/templates.csv pf/rule.json <out.csv>   (A4 offsets from rule.json a4_offsets)
"""
import sys
import numpy as np, pandas as pd

import json
bandsf, libf, tplf, rulef, outf = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
OFF = json.load(open(rulef))["a4_offsets"]
B = pd.read_csv(bandsf)
L = pd.read_csv(libf)
L = L[L.cls.isin(["field", "subdwarf"])].dropna(subset=["F087-F106", "F106-F129", "F129-F158", "F158-F184"]).copy()
for c in ("F087-F106", "F106-F129", "F129-F158", "F158-F184"):
    L[c] += OFF[c]  # data = template + offset
L["F087-F129"] = L["F087-F106"] + L["F106-F129"]
T = pd.read_csv(tplf).set_index("spt")
b_rad = np.radians(31.22)
rows = []
for nm, g in B.groupby("name"):
    g = g.set_index("filter")
    f = {k: g.loc[k, "flux"] if k in g.index else np.nan for k in ["f087", "f106", "f129", "f158", "f184"]}
    e = {k: g.loc[k, "err"] if k in g.index else np.nan for k in f}
    m = {k: 31.4 - 2.5 * np.log10(f[k]) if f[k] > 0 else np.nan for k in f}
    s = {k: 1.0857 * e[k] / f[k] if f[k] > 0 else np.nan for k in f}
    obs = {"F106-F129": (m["f106"] - m["f129"], np.hypot(s["f106"], s["f129"])),
           "F129-F158": (m["f129"] - m["f158"], np.hypot(s["f129"], s["f158"])),
           "F158-F184": (m["f158"] - m["f184"], np.hypot(s["f158"], s["f184"]))}
    chi = np.zeros(len(L))
    for c, (v, sg) in obs.items():
        if np.isfinite(v) and np.isfinite(sg):
            chi += ((L[c].values - v) / np.hypot(sg, 0.05)) ** 2  # 0.05 mag template/calibration allowance
    snr087 = f["f087"] / e["f087"] if np.isfinite(f["f087"]) else np.nan
    if np.isfinite(snr087) and snr087 >= 3:
        v, sg = m["f087"] - m["f129"], np.hypot(s["f087"], s["f129"])
        chi += ((L["F087-F129"].values - v) / np.hypot(sg, 0.05)) ** 2
        f087note = f"F087-F129 = {v:.2f} +- {sg:.2f}"
    elif np.isfinite(e["f087"]):
        lim = 31.4 - 2.5 * np.log10(max(f["f087"], 0) + 2 * e["f087"]) - m["f129"]
        chi += np.where(L["F087-F129"].values < lim, ((lim - L["F087-F129"].values) / 0.1) ** 2, 0)
        f087note = f"F087-F129 > {lim:.2f} (2 sigma)"
    else:
        f087note = "no F087"
    i = int(np.argmin(chi))
    ok = chi <= chi[i] + 2.3
    best = L.iloc[i]
    sub = f"T{int(best.sptnum) - 30}" if best.sptnum >= 30 else (f"L{int(best.sptnum) - 20}" if best.sptnum >= 20 else f"M{int(best.sptnum) - 10}")
    M129 = T.loc[sub, "M_F129"] if sub in T.index else np.nan
    dm = m["f129"] - M129
    d = 10 ** (dm / 5 + 1)
    sd = np.sqrt(0.39 ** 2 + s["f129"] ** 2 + 0.25 ** 2)  # + A9 flux-scale term (+-0.25 mag)
    # distance envelope across every integer subtype inside spt_range (advisor review 2026-12-11: a 0.003 mag change
    # flipped one source T7 -> T6 and moved its distance outside the old range)
    Ms = []
    for sn in range(int(np.floor(L.sptnum[ok].min())), int(np.floor(L.sptnum[ok].max())) + 1):
        sb = f"T{sn - 30}" if sn >= 30 else (f"L{sn - 20}" if sn >= 20 else f"M{sn - 10}")
        if sb in T.index and np.isfinite(T.loc[sb, "M_F129"]):
            Ms.append(T.loc[sb, "M_F129"])
    Ms = np.array(Ms) if Ms else np.array([M129])
    d_lo_env = float(np.min(10 ** ((m["f129"] - Ms - sd) / 5 + 1)))
    d_hi_env = float(np.max(10 ** ((m["f129"] - Ms + sd) / 5 + 1)))
    rows.append(dict(name=nm, best=best.spt, best_cls=best.cls, best_name=best["name"], chi2=chi[i],
                     spt_range=f"{L.sptnum[ok].min():.1f}-{L.sptnum[ok].max():.1f}", n_ok=int(ok.sum()),
                     sub=sub, m129=m["f129"], M129=M129, d_pc=d, d_lo=d_lo_env, d_hi=d_hi_env, d_lo_best=10 ** ((dm - sd) / 5 + 1), d_hi_best=10 ** ((dm + sd) / 5 + 1),
                     Z_pc=d * np.sin(b_rad) + 27, f087=f087note,
                     **{k: round(v[0], 3) for k, v in obs.items()}, **{k + "_e": round(v[1], 3) for k, v in obs.items()}))
R = pd.DataFrame(rows)
R.to_csv(outf, index=False)
print(R.round(2).to_string(index=False))

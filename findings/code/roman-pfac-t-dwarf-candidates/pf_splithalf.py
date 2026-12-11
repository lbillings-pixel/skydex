"""Split-half artefact test (steelman, 2026-12-11; added after the candidates were selected): recompute the methane
colours C1 = F129-F158 and C2 = F158-F184 from the EARLY and the LATE half of each candidate's forced-photometry visits
separately (split at the median visit date of that candidate's F129+F158+F184 visits; a band with visits on one side
only is shared by both halves and flagged). A persistent artefact or a transient would not give the same colours in
both halves. Observed colours are compared with the rule.json thresholds directly, as pf_stage2.py does (the A4
offsets are already folded into the thresholds).
Usage: python -I pf_splithalf.py pf/forced4_visits.csv pf/candidates_final.csv pf/rule.json"""
import json, sys
import numpy as np, pandas as pd

V = pd.read_csv(sys.argv[1]); C = pd.read_csv(sys.argv[2]); R = json.load(open(sys.argv[3]))
off = R["a4_offsets"]
V = V[V.name.isin(C.name) & V["filter"].isin(["f129", "f158", "f184"]) & V.flux.notna() & (V.err > 0)]
V["date"] = pd.to_datetime(V.date)


def mean_mag(g):
    w = 1 / g.err ** 2
    f = (g.flux * w).sum() / w.sum(); e = 1 / np.sqrt(w.sum())
    return (31.4 - 2.5 * np.log10(f), 1.0857 * e / f) if f > 0 else (np.nan, np.nan)


rows = []
for r in C.itertuples():
    g = V[V.name == r.name]
    split = g.date.median()
    out = dict(tier=r.tier, name=r.name, split=str(split.date()))
    shared = []
    for half, sel in (("early", g.date <= split), ("late", g.date > split)):
        m = {}
        for b in ("f129", "f158", "f184"):
            gb = g[(g["filter"] == b) & sel]
            if not len(gb):                       # no visit of this band in this half: use all its visits, flag it
                gb = g[g["filter"] == b]; shared.append(f"{b}:{half}")
            m[b] = mean_mag(gb) + (len(gb),)
        c1 = m["f129"][0] - m["f158"][0]
        c2 = m["f158"][0] - m["f184"][0]
        e1 = np.hypot(m["f129"][1], m["f158"][1]); e2 = np.hypot(m["f158"][1], m["f184"][1])
        out.update({f"c1_{half}": round(c1, 3), f"e1_{half}": round(e1, 3), f"c2_{half}": round(c2, 3), f"e2_{half}": round(e2, 3),
                    f"n_{half}": "/".join(str(m[b][2]) for b in ("f129", "f158", "f184"))})
    out["dc1_sig"] = round((out["c1_early"] - out["c1_late"]) / np.hypot(out["e1_early"], out["e1_late"]), 2)
    out["dc2_sig"] = round((out["c2_early"] - out["c2_late"]) / np.hypot(out["e2_early"], out["e2_late"]), 2)
    out["both_pass"] = bool(out["c1_early"] <= R["c129_158_max"] and out["c1_late"] <= R["c129_158_max"]
                            and out["c2_early"] <= R["c158_184_max"] and out["c2_late"] <= R["c158_184_max"])
    out["shared"] = ",".join(shared)
    rows.append(out)
O = pd.DataFrame(rows)
pd.set_option("display.width", 250)
print(O.to_string(index=False))
print(f"\nboth halves inside C1 and C2: {int(O.both_pass.sum())} of {len(O)} (tier A {int(O[O.tier == 'A'].both_pass.sum())} of "
      f"{int((O.tier == 'A').sum())}); |early-late| > 3 sigma in C1: {int((O.dc1_sig.abs() > 3).sum())}, in C2: {int((O.dc2_sig.abs() > 3).sum())}; "
      f"chi2 of the differences: C1 {float((O.dc1_sig ** 2).sum()):.1f}, C2 {float((O.dc2_sig ** 2).sum()):.1f} for {len(O)} dof")

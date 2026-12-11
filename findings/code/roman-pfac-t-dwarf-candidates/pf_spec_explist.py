"""The prism detector-exposures whose undispersed position of 41y66_311 is on the array (pf/spec311/preflight2.txt), with
date, exposure time and PA_V3 from the exposure list (inv/exposures.tsv), and whether each was used for the spectrum.
The drop reasons are the decisions recorded in pf/PLAN.md (amendments S1-S4; each rule was written before its
measurement): they are listed here, not recomputed.
Usage: python -I pf_spec_explist.py > pf/spec311/explist.txt"""
import re
import pandas as pd

REASON = {  # pf/PLAN.md: S1 (SUSPECT; hull rule 3), S2 addendum (width / doubling rule), S4 (flux-consistency rule)
    ("r0108801001001012001", "0001", "17"): "engineering_quality SUSPECT (the plan uses OK exposures only)",
    ("r0108801001001012001", "0003", "17"): "star width +26% over its partner (S2 width rule)",
    ("r0108801001001012001", "0010", "17"): "star trace flux 0.52 of its group (S4 flux rule)",
    ("r0108801001001012001", "0011", "17"): "star width +46% over its group (S2 width rule)",
}
for e in ("0004", "0005", "0006"): REASON[("r0108801001001012001", e, "13")] = "SCA13 pointing: 311 outside the star hull, 1 check star (S1 rule 3)"
for e in ("0007", "0008", "0009"): REASON[("r0108801001001012001", e, "14")] = "SCA14 pointing: 311 outside the star hull, 0 check stars (S1 rule 3)"
E = pd.read_csv("inv/exposures.tsv", sep="\t", dtype=str)
rows = []
for m in re.finditer(r"^(r\d{19})_(\d{4})_wfi(\d\d)_prism\s+eng_q (\w+)", open("pf/spec311/preflight2.txt").read(), re.M):
    v, e, d, q = m.groups()
    r = E[(E.visit == v) & (E.exp.str.zfill(4) == e) & (E.det.str.zfill(2) == d)]
    r = r.iloc[0] if len(r) else E[(E.visit == v) & (E.exp.str.zfill(4) == e)].iloc[0]
    rows.append(dict(program=v[2:6], visit=v, exp=e, sca=d, start=r.start[:19], exptime_s=round(float(r.exptime), 1), pa_v3=round(float(r.pa_v3), 2),
                     eng_q=q, used=(v, e, d) not in REASON, reason=REASON.get((v, e, d), "")))
D = pd.DataFrame(rows).sort_values(["program", "visit", "exp"])
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 80)
print(D.to_string(index=False))
for p, g in D.groupby("program"):
    u = g[g.used]
    print(f"program {p}: {len(g)} detector-exposures cover 311, {len(u)} used ({u.exptime_s.sum():.0f} s); dates {g.start.min()[:10]} to {g.start.max()[:10]}; "
          f"PA_V3 {g.pa_v3.min():.1f}-{g.pa_v3.max():.1f} deg")

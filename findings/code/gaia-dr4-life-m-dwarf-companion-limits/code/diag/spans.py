"""Per-star first-to-last span (days) of the transits the search used (same S.prepare call as search_c.run_star),
for the 1542 searched targets. Writes diag/spans.csv (final review r1: the span was hard-coded in verify.py)."""
import numpy as np, pandas as pd
import search as S
L = pd.read_csv("out/limits_summary_b.csv", dtype={"source_id": "int64"})
out = []
for sid in L.source_id:
    d, sig, _ = S.prepare(f"data/ep/ep_{sid}.csv", 0.0)
    t = d.t_ns.values / 86400e9
    out.append(dict(source_id=sid, n=len(d), span_d=float(t.max() - t.min())))
o = pd.DataFrame(out); o.to_csv("diag/spans.csv", index=False)
assert (o.n.values == L.n.values).all()
print(len(o), "median span %.0f d, range %.0f-%.0f" % (o.span_d.median(), o.span_d.min(), o.span_d.max()))

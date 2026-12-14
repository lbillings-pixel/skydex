"""Rows and column descriptions of the Cosmic DAWN table J/A+A/708/A104/totsamp for the 12 candidates, copied from the
VizieR replies saved by eu_cds.py on 2026-12-10 (all-catalogue cones of 2", CfA mirror).
Usage: python -I tools/eu_dawnrows.py <folder of saved replies viz_*.tsv> <catalog.csv> <out txt>"""
import sys, os, re, csv, glob, math
raw, cat, outp = sys.argv[1:4]
f = float
B = sorted([r for r in csv.DictReader(open(cat, encoding="utf-8")) if r["blue_wd_candidate"] == "True"], key=lambda r: f(r["VIS_AB"]))
assert len(B) == 12
o, head, rows = [], None, {}
for fn in sorted(glob.glob(os.path.join(raw, "viz_*.tsv"))):
    t = open(fn, encoding="utf-8", errors="replace").read().replace("\r", "")
    m = re.search(r"(#Name: J/A\+A/708/A104\n#Title: [^\n]*\n).*?(#Name: J/A\+A/708/A104/totsamp\n#Title: [^\n]*\n)((?:#Column[^\n]*\n)+)([^\n]*\n)[^\n]*\n-[-\t]*\n((?:[^\n#]+\n)+)", t, re.S)
    assert m, fn
    cols = [re.sub(r"Distance from center \([^)]*\)", "Distance from center", c) for c in m.group(3).split("\n") if c and "\t_r\t" in c or c.startswith("#Column\t") and "\t_r\t" not in c]
    h = m.group(1) + m.group(2) + "\n".join(cols) + "\n"
    head = head or h; assert h == head, fn
    names = m.group(4).strip("\n").split("\t")
    best = min((dict(zip(names, [x.strip() for x in ln.split("\t")])) for ln in m.group(5).strip("\n").split("\n")), key=lambda d: f(d["_r"]))
    i = min(range(12), key=lambda k: math.hypot((f(B[k]["ra_deg"]) - f(best["RAJ2000"])) * math.cos(math.radians(f(best["DEJ2000"]))), f(B[k]["dec_deg"]) - f(best["DEJ2000"])))
    sep = 3600 * math.hypot((f(B[i]["ra_deg"]) - f(best["RAJ2000"])) * math.cos(math.radians(f(best["DEJ2000"]))), f(B[i]["dec_deg"]) - f(best["DEJ2000"]))
    assert sep < 0.5 and abs(sep - f(best["_r"])) < 0.02 and i + 1 not in rows, (fn, sep)
    rows[i + 1] = best
assert sorted(rows) == list(range(1, 13))
o.append("# Cosmic DAWN table J/A+A/708/A104/totsamp: VizieR's description and the nearest row to each of the 12 candidates.")
o.append("# Copied from the VizieR replies of 2026-12-10 (all-catalogue cones of 2\", CfA mirror) by eu_dawnrows.py.\n")
o.append(head)
o.append(" #  sep(\")  DAWN ID   RAJ2000      DEJ2000     flag  tot    sf     q")
for i in range(1, 13):
    d = rows[i]; o.append(f"{i:2d}  {f(d['_r']):.3f}   {d['ID']:>8s}  {f(d['RAJ2000']):.6f}  {f(d['DEJ2000']):+.6f}  {d['flag']:5s} {d['tot']:6s} {d['sf']:6s} {d['q']}")
tt = [i for i in range(1, 13) if rows[i]["tot"] == "True"]
o.append(f"\ntot True: {len(tt)} of 12: " + ", ".join(f"#{i}" for i in tt))
open(outp, "w", encoding="utf-8", newline="\n").write("\n".join(o) + "\n")

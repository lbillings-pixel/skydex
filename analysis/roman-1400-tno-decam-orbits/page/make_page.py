"""Fill template.md from the committed result files. What is not known yet stays "@@". usage: make_page.py <results dir> <objects.csv of the first page> <page dir> <entry.md>"""
import csv, datetime, json, re, sys
from pathlib import Path
R, pg, out = Path(sys.argv[1]), Path(sys.argv[3]), Path(sys.argv[4]); J = lambda n: json.loads((R / n).read_text("utf8")); O = {r["id"]: r for r in csv.DictReader(open(sys.argv[2]))}; sh = lambda i: i.replace("R1400-", "")
def names(v): v = [sh(i) for i in v]; return v[0] if len(v) == 1 else ", ".join(v[:-1]) + " and " + v[-1]
V, G, L, P, K = {z["id"]: z for z in J("verdicts.json")}, {z["id"]: z for z in J("ranges.json")}, J("R1400-D014_limits.json"), J("planted24.json"), J("controls_compare.json"); acc = sorted(G); assert acc == sorted(i for i, z in V.items() if z["accepted"])
T = L["objects"]; F = {i: J(f"{i}_final.json") for i in acc}; one = [i for i in acc if V[i]["verdict"]["shifts15"] != "linked"]; poss = [i for i, z in V.items() if "possible" in z["verdict"].values()]; nl = [i for i in V if i not in acc and i not in poss]
def rg(i, k, d): a, b = G[i]["ranges"][k]["page"]; return f"{G[i]['joint'][k]:.{d}f} [{a:.{d}f}-{b:.{d}f}]"
def y23(i):
    f = R / f"{i}_test23.json"
    if i in ("R1400-D032", "R1400-D044", "R1400-S146"): return json.loads(f.read_text())["outcome"] if f.exists() else "@@"
    return "1 image" if i == "R1400-S140" else "no images"
def amp(i): return float(re.search(rf"^{i} .*LINK amplitude ([\d.]+)", (R / "amp24.txt").read_text(), re.M)[1])
def mv(i): return float(re.search(rf"^{i} .*largest ([\d.]+) arcsec", (R / "amp24.txt").read_text(), re.M)[1])
X, Y = J("shuffle25.json"), J("shufflewho.json"); assert sorted(z["id"] for z in Y["accepted"]) == acc and all(w["false_a19"] == 0 for w in X["totals"].values()) and X["agree"]
rows = "\n".join(f"| {sh(i)}{' †' if i in one else ''} | {float(O[i]['mag_median']):.1f} | {F[i]['r_au']:.2f} | {rg(i, 'a', 1 if G[i]['joint']['a'] > 100 else 2)} | {rg(i, 'e', 3)} | {G[i]['joint']['i']:.1f} | {rg(i, 'q', 1)} | {V[i]['link']['s25']:.1f}, {V[i]['link']['s24']:.1f} | {y23(i)} |" for i in acc)
cl = {}
for i in acc: cl.setdefault(G[i]["cls"], []).append(i)
near = [(i, k, G[i]["joint"]["a"], 30.07 * v ** (2 / 3)) for i in acc for k, v in {"2:3": 1.5, "3:5": 5 / 3, "4:7": 1.75, "1:2": 2, "2:5": 2.5, "1:3": 3}.items() if abs(G[i]["joint"]["a"] - 30.07 * v ** (2 / 3)) < 1 ]; assert not any(G[i]["possible_resonances"] for i in acc)
t = P["total"]; j = [G[i]["joint"] for i in acc]; d = "R1400-D031"
D = dict(n=len(acc), t=T, ntest=len(V), notest=T - len(V), both=len(acc) - len(one), weak=names(one), amin=f"{min(x['a'] for x in j):.0f}", amax=f"{max(x['a'] for x in j):.0f}", d31=sh(d), d31a=f"{G[d]['joint']['a']:.0f} au", d31q=f"{G[d]['joint']['q']:.1f} au", fl=f"{max(w['false_a19'] for w in X['false_links_over_23_upper95'].values()):.2f}", fl0=f"{max(w['false'] for w in X['false_links_over_23_upper95'].values()):.2f}", fs=max(w['false'] for w in X['totals'].values()), fd=f"{max(z['largest'] for z in Y['false']):.0f}", nsh=X['searches'], nc=Y['accepted'][0]['chance_searches'], weak25=", ".join(f"{sh(z['id'])} ({z['chance_at_or_above']} do)" for z in Y['accepted'] if z['chance_at_or_above']), ns=f"{L['searches']:,}", tr=f"{L['ways']['shifts15']['T24']:.1f}", ta=f"{L['ways']['A17']['T24']:.1f}",
         ctl=f"{max(z[k]['median'] for z in K.values() for k in z if k.startswith(('images', 'orbit'))):.2f}", rows=rows, epoch=(datetime.date(1858, 11, 17) + datetime.timedelta(F[d]["epoch_mjd_tdb"])).strftime("%d %B %Y"), poss=names(poss), nl_ids=names(nl), pl=f"{sum(s['planted'] for s in P['sets']):,}", pr=t["A17"]["recovered_a19"], pw=t["A17"]["wrong_a19"], bmin=f"{min(map(amp, acc)):.1f}", bmax=f"{max(map(amp, acc)):.1f}", mv=f"{max(map(mv, acc)):.1f}", c23="D032, D044 and S146",
         classes="\n".join(f"- **{k[0].upper() + k[1:]}:** {names(v)}." for k, v in cl.items() if k), res=", ".join(f"{sh(i)} {abs(a - b):.2f} au from {k}" for i, k, a, b in sorted(near, key=lambda q: abs(q[2] - q[3]))), imin=f"{min(x['i'] for x in j):.0f}", a19=names([i for i, z in V.items() if z["before_a19"] != z["verdict"]]))
text = re.sub(r"\{(\w+)\}", lambda k: str(D[k[1]]), (pg / "template.md").read_text("utf8")); out.write_text(text, "utf8", newline="\n"); print(len(text.split("---\n", 2)[2].split()), "words in the body; summary", len(re.search(r'summary: "(.*)"', text)[1]), "characters; still open:", text.count("@@")); print("near a resonance", near)

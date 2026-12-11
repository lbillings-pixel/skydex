"""Targeted VizieR cones (CfA mirror, coordinates only) of the 12 published blue movers against named white-dwarf and
ultracool-dwarf catalogues: the all-catalogue cone (eu_cds.py) has missed tables before. Each catalogue is first
confirmed to exist (title read back), then queried at 5" around every candidate.

Usage: python -I eu_cds2.py eu/entry_out/blue_movers.csv
"""
import sys, time, urllib.request, urllib.parse
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
BASE = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
CATS = ["J/MNRAS/508/3877", "J/MNRAS/482/4570", "J/MNRAS/507/4646", "J/MNRAS/455/3413", "J/ApJS/204/5",
        "J/ApJS/234/1", "J/A+A/589/A49", "J/MNRAS/489/5301", "J/A+A/690/A166"]
R = 5.0


def get(params, tries=3):
    url = BASE + urllib.parse.urlencode(params, safe="/+")
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "python-urllib"}), timeout=180) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            err = e
            time.sleep(5 * (k + 1))
    raise RuntimeError(f"{url}: {err}")


B = pd.read_csv(sys.argv[1])
rc = "ra" if "ra" in B.columns else B.columns[0]
dc = "dec" if "dec" in B.columns else B.columns[1]
print(f"# Targeted VizieR cones, {R:.0f}\" around each of the {len(B)} candidates (CfA mirror), "
      f"{time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}")
total = 0
for c in CATS:
    meta = get({"-source": c, "-meta": "", "-out.max": "1"})
    titles = [l.split(":", 1)[1].strip() for l in meta.splitlines() if l.startswith("#Title:")]
    tables = [l.split(":", 1)[1].strip() for l in meta.splitlines() if l.startswith("#Name:")]
    if not titles:
        print(f"{c:22s} NOT FOUND on the mirror (not queried)")
        continue
    hits = []
    for i, r in B.iterrows():
        txt = get({"-source": c, "-c": f"{r[rc]:.6f} {r[dc]:+.6f}", "-c.rs": f"{R}", "-out.max": "50", "-out.add": "_r"})
        rows = [l for l in txt.splitlines() if l and not l.startswith("#") and l[0].isdigit()]
        if rows:
            hits.append((f"RA {r[rc]:.5f}", len(rows), min(float(x.split("\t")[0]) for x in rows)))
    total += len(hits)
    print(f"{c:22s} {titles[0][:70]:70s} | tables {len(tables) - 1 if len(tables) > 1 else len(tables)} | "
          + ("no row within 5\"" if not hits else "; ".join(f"{a}: {n} row(s), nearest {d:.2f}\"" for a, n, d in hits)))
print(f"SUMMARY: candidates x catalogues with a row within {R:.0f}\": {total}")

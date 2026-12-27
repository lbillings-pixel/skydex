"""Automatic galaxy redshifts that survey catalogues give for the listed sources, from saved VizieR and NED replies.
usage: photoz.py <candidates.csv> <extra.csv> <out.csv> <reply.tsv or ned_*.csv> [...]     match: within 0.5 arcsec of the VIDEO place (NED: 1 arcsec)
Whole-VizieR replies were obtained for 3 of the 26 and for one extra source in full; the others are covered only in part, so the list is a lower limit."""
import csv, math, re, sys
c1, c2, out, *files = sys.argv[1:]; T = [(r["name"], float(r["ra_deg_video"]), float(r["dec_deg_video"])) for f in (c1, c2) for r in csv.DictReader(open(f, encoding="utf8"))]
COL = {"J/ApJS/235/36/catalog": ("zphot",), "J/ApJS/262/15/xmmlss_v1": ("z", "Star"), "J/MNRAS/513/3719/xmmphotz": ("zphTemp", "zphHBbest")}; O = {}
sep = lambda a, d, r, e: math.hypot((a - r) * math.cos(math.radians(e)), d - e) * 3600
for f in files:
    L = open(f, encoding="utf8", errors="replace").read().splitlines()
    if f.endswith(".csv"):
        for r in csv.DictReader(L):
            for n, ra, de in T:
                if r.get("z") and sep(float(r["ra"]), float(r["dec"]), ra, de) < 1: O[(n, "NED " + r["prefname"], "z")] = float(r["z"])
        continue
    tab = head = cen = None
    for l in L:
        if l.startswith("#Name:"): tab, head = l[6:].strip(), None; continue
        m = re.search(r"Distance from center \((\d+\.\d+)([-+]\d+\.\d+)\)", l); cen = (float(m[1]), float(m[2])) if m else cen
        if tab not in COL or l.startswith("#") or not l.strip(): continue
        c = [x.strip() for x in l.split("\t")]
        if "_RAJ2000" in c or "_r" in c: head = c; continue
        if head is None or len(c) != len(head): continue
        d = dict(zip(head, c))
        try: a, e, far = (float(d["_RAJ2000"]), float(d["_DEJ2000"]), 0) if "_RAJ2000" in d else (*cen, float(d["_r"]))
        except ValueError: continue
        for n, ra, de in T:
            if sep(a, e, ra, de) + far < .5:       # replies without positions give the distance from the search centre
                for k in COL[tab]:
                    if d.get(k): O[(n, tab, k)] = float(d[k])
with open(out, "w", newline="\n", encoding="utf8") as g: w = csv.writer(g); w.writerow(["name", "catalogue", "column", "value"]); [w.writerow([*k, v]) for k, v in sorted(O.items())]
print(open(out).read())

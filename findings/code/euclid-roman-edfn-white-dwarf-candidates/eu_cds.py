"""Known-object check for the 12 published EDF-N blue movers: SIMBAD (TAP, CfA mirror) within R_SIMBAD and the VizieR
all-catalogue cone (CfA mirror) within R_VIZ, plus a wider listing (R_WIDE) because the positions are at the Euclid/Roman
epoch and older catalogues may lag by ~1" for 50 mas/yr over 20 yr. Sends only coordinates.

Usage: python -I eu_cds.py eu/entry_out/blue_movers.csv eu/entry_out/cds_raw > eu/entry_out/cds_check.txt
"""
import csv, os, sys, time, urllib.parse, urllib.request

R_SIMBAD, R_VIZ, R_WIDE = 3.0, 2.0, 5.0
UA = {"User-Agent": "python-urllib"}


def get(url, data=None, timeout=300, tries=3):
    for k in range(tries):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, data=data, headers=UA), timeout=timeout).read().decode("utf-8", "replace")
        except Exception as e:
            err = e
            time.sleep(5 * (k + 1))
    raise err


def simbad(ra, dec, rad):
    q = (f"SELECT main_id, ra, dec, otype, sp_type, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec})) * 3600 AS sep "
         f"FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {rad / 3600})) = 1 ORDER BY sep")
    body = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)).encode()
    rows = get("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", data=body).strip().splitlines()
    return rows[1:]


def vizier_all(ra, dec, rad):
    p = {"-c": f"{ra} {dec}", "-c.rs": str(rad), "-out.max": "50", "-out.add": "_r"}
    t = get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(p), timeout=600)
    blocks, cur = [], []
    for l in t.splitlines():
        if l.startswith("#RESOURCE") or l.startswith("#Table"):
            if cur: blocks.append(cur)
            cur = [l]
        else:
            cur.append(l)
    if cur: blocks.append(cur)
    hits = []
    for b in blocks:
        name = next((l.split(":", 1)[1].strip() for l in b if l.startswith("#Name:")), None)
        title = next((l.split(":", 1)[1].strip() for l in b if l.startswith("#Title:")), "")
        data = [l for l in b if l.strip() and not l.startswith("#")]
        sep = next((k for k, l in enumerate(data) if set(l.replace("\t", "")) <= {"-", " "} and "-" in l), None)
        if name and sep is not None and len(data) - sep - 1 > 0:
            hdr = data[0].split("\t")
            rr = [dict(zip(hdr, l.split("\t"))) for l in data[sep + 1:]]
            seps = sorted(float(r["_r"]) for r in rr if r.get("_r", "").strip())
            hits.append((name, len(rr), seps[0] if seps else float("nan"), title))
    return t, len(blocks), hits


src, rawdir = sys.argv[1], sys.argv[2]
os.makedirs(rawdir, exist_ok=True)
rows = list(csv.DictReader(open(src)))
print(f"# Known-object check of {len(rows)} candidates ({src}); SIMBAD {R_SIMBAD}\" and VizieR all-catalogue {R_VIZ}\" "
      f"(CfA mirrors), wider listing to {R_WIDE}\"; run {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}")
n_sim, n_viz = 0, 0
for i, r in enumerate(rows, 1):
    ra, dec = float(r["ra"]), float(r["dec"])
    print(f"\n#{i:02d} RA {ra:.6f} Dec {dec:+.6f}  VIS {float(r['mvis']):.2f}")
    s = simbad(ra, dec, R_WIDE)
    close = [x for x in s if float(x.rsplit(",", 1)[1]) <= R_SIMBAD]
    n_sim += bool(close)
    print(f"  SIMBAD <= {R_SIMBAD}\": {len(close)}   (<= {R_WIDE}\": {len(s)})")
    for x in s: print("     ", x)
    raw, nb, hits = vizier_all(ra, dec, R_WIDE)
    open(os.path.join(rawdir, f"viz_{i:02d}.tsv"), "w", encoding="utf-8").write(raw)
    close = [h for h in hits if h[2] <= R_VIZ]
    n_viz += bool(close)
    print(f"  VizieR all-catalogue: {nb} blocks; tables with a row <= {R_VIZ}\": {len(close)}   (<= {R_WIDE}\": {len(hits)})")
    for nm, n, s0, ti in sorted(hits, key=lambda h: h[2]):
        print(f"      {nm:<28} n={n:3d} nearest {s0:5.2f}\" | {ti[:90]}")
print(f"\nSUMMARY: candidates with a SIMBAD object <= {R_SIMBAD}\": {n_sim}/{len(rows)}; "
      f"with any VizieR row <= {R_VIZ}\": {n_viz}/{len(rows)}")

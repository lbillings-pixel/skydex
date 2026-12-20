"""Gate 0: published types of the Gaia-selected candidates (SIMBAD, CfA mirror). Metadata only.
usage: types.py <loop/tools> <cool_candidates.json> <known_roap.csv> <raw_dir> <out.json>"""
import collections, csv, json, re, sys, time
sys.path.insert(0, sys.argv[1]); import tap  # noqa: E402
C = json.load(open(sys.argv[2])); out = []; t0 = time.time(); CTL = (187.27792, 2.05239)
SQL = tap._cone_sql("basic", "g.oid, g.main_id, g.otype, g.sp_type, g.sp_bibcode, g.nbref", 5 / 3600)
for k in range(0, len(C), 40):
    P = C[k:k + 40]
    for attempt in (1, 2):
        try:
            r = tap.query(tap.SIMBAD, SQL, tap.points([(a[1], a[2]) for a in P] + [CTL]), need=("ot_idx", "main_id", "sp_type"), raw_dir=sys.argv[4], tag="simbad", timeout=50)
            break
        except Exception as e:
            print("FAIL", k, attempt, repr(e)[:150], flush=True); r = None
    if r is None:
        break
    g = collections.defaultdict(list)
    for x in r:
        g[int(x["ot_idx"])].append(x)
    assert g[len(P)], "control missing"
    out += [dict(id=a[0], ra=float(a[1]), dec=float(a[2]), g=a[3], bp_rp=a[4], da=a[5], teff=a[6], simbad=g[i]) for i, a in enumerate(P)]
    print(k + len(P), round(time.time() - t0), "s", flush=True)
kn = [r for r in csv.DictReader(open(sys.argv[3], encoding="utf8")) if r["ra_deg"]]
for s in out:
    m = [r for r in kn if abs(float(r["dec_deg"]) - s["dec"]) < .01 and tap.sep_arcsec(float(r["ra_deg"]), float(r["dec_deg"]), s["ra"], s["dec"]) < 20]
    s["known"] = [(r["name"], r["freq_per_day"], r["status"], r["source"]) for r in m]
    sp = max((x["sp_type"] or "" for x in s["simbad"]), key=len, default=""); s["sp"] = sp
    s["cls"] = "none" if not sp else "peculiar" if re.search(r"p|Si|Sr|Cr|Eu", sp) else "Am" if "m" in sp else "normal"
json.dump(out, open(sys.argv[5], "w"), indent=0)
print("looked up", len(out), "of", len(C), "in SIMBAD", sum(bool(s["simbad"]) for s in out), collections.Counter(s["cls"] for s in out))
print("types", collections.Counter(s["sp"] for s in out).most_common(40))
print("otypes", collections.Counter(s["simbad"][0]["otype"] if s["simbad"] else "-" for s in out).most_common(12))
print("known pulsator list", [(s["simbad"][0]["main_id"] if s["simbad"] else s["id"], s["known"]) for s in out if s["known"]])

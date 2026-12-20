"""TIC numbers and 200-s sectors (56-111) of the Gaia-selected candidates. Metadata only, no flux.
usage: targets.py <loop/tools> <types.json> <out_dir>"""
import json, sys, urllib.parse
from pathlib import Path
sys.path.insert(0, sys.argv[1]); import fetch  # noqa: E402
S = json.load(open(sys.argv[2])); OUT = Path(sys.argv[3]); p = OUT / "tic.json"
if not p.exists():
    q = dict(service="Mast.Tic.Crossmatch", params=dict(raColumn="ra", decColumn="dec", radius=0.00417), format="json", pagesize=5000, page=1, removenullcolumns=False,
             data=dict(fields=[dict(name="id", type="int"), dict(name="ra", type="float"), dict(name="dec", type="float")], data=[dict(id=i, ra=s["ra"], dec=s["dec"]) for i, s in enumerate(S)]))
    r = json.loads(fetch.get("https://mast.stsci.edu/api/v0/invoke", data=("request=" + urllib.parse.quote(json.dumps(q))).encode(), headers={"Content-Type": "application/x-www-form-urlencoded"}, timeout=120))
    assert r["status"] == "COMPLETE" and len(r["data"]) < 5000, r.get("msg"); p.write_text(json.dumps(r["data"]))
by = {}
for r in json.loads(p.read_text()):
    by.setdefault(r["id_"], []).append(r)
out, drop = [], []
for i, s in enumerate(S):
    c = [r for r in by.get(i, []) if r["objType"] == "STAR" and r["Tmag"] is not None and r["disposition"] in (None, "")]
    if not c or abs(min(r["Tmag"] for r in c) - s["g"]) > 1.0:
        drop.append(s["id"]); continue
    b = min(c, key=lambda r: r["Tmag"]); m = s["simbad"][0]["main_id"] if s["simbad"] else ""
    out.append(dict(tic=int(b["MatchID"]), name=m, hd=m[2:].strip() if m.startswith("HD") else "", sp=s["sp"], lit=s["cls"], cool=s["teff"] == "cool", gaia=s["id"], G=s["g"], bp_rp=s["bp_rp"], da=s["da"],
                    Tmag=b["Tmag"], Teff=b["Teff"], ra=s["ra"], dec=s["dec"], blend15=round(sum(10 ** (-.4 * (r["Tmag"] - b["Tmag"])) for r in c if r is not b), 4)))
assert len({t["tic"] for t in out}) == len(out); print("stars", len(S), "with TIC", len(out), "dropped", drop, flush=True)
q = OUT / "sectors.json"; d = json.loads(q.read_text()) if q.exists() else {}
for i, t in enumerate(out):
    k = str(t["tic"])
    if k not in d:
        r = json.loads(fetch.get(f"https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={t['ra']:.5f}&dec={t['dec']:.5f}&radius=0", timeout=60)); d[k] = sorted({int(v["sector"]) for v in r["results"]})
        q.write_text(json.dumps(d))
    if i % 40 == 39:
        print(i + 1, flush=True)
for t in out:
    t["sectors"] = [s for s in d[str(t["tic"])] if 56 <= s <= 111]
json.dump(out, open(OUT / "targets.json", "w"), indent=0); N = [len(t["sectors"]) for t in out]
print("with sectors 56-111", sum(n > 0 for n in N), "two or more", sum(n > 1 for n in N), "files", sum(N), "lit types", {c: sum(t["lit"] == c for t in out) for c in ("peculiar", "Am", "normal", "none")})

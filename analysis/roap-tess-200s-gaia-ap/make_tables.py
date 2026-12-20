"""Collect every number the page quotes. usage: make_tables.py <data_dir> <results_dir> <folder with the raw Gaia NSS replies>"""
import csv, glob, io, json, sys
from pathlib import Path
D, O = Path(sys.argv[1]), Path(sys.argv[2]); J = lambda p: json.load(open(p, encoding="utf8"))
T = {t["tic"]: t for t in J(D / "targets.json")}; S = {r["tic"]: r for r in J(D / "s_targets.json")}; sample = {s["id"]: s for s in J(O / "sample.json")}
miss = {(b[0], b[1]) for b in J(D / "targets_failed.json")}; nul = [{r["tic"]: r for r in J(D / f"s_null{k}.json")} for k in (1, 2)]; inj = {a: {r["tic"]: r for r in J(D / f"s_inj{a}.json")} for a in (40, 80, 160)}
fast = lambda r: sum(p["f"] >= 60 for p in r.get("peaks", []))


def found(r):
    if not r["n"]:
        return 0
    t = r["truth"][0]; t = min(t, 432 - t); return int(any(abs(q["f"] - t) <= .05 for q in r["peaks"]))


rows = [dict(tic=k, name=" ".join(t["name"].split()), gaia_dr3=t["gaia"], ra=round(t["ra"], 5), dec=round(t["dec"], 5), G=round(t["G"], 2), Tmag=round(t["Tmag"], 2), bp_rp=round(t["bp_rp"], 3), index_5200_mmag=t["da"], published_type=t["sp"], type_class=t["lit"], sectors_listed=len(t["sectors"]),
             sectors_downloaded=sum((k, s) not in miss for s in t["sectors"]), sectors_used=S[k]["n"], fast_peaks=fast(S[k]), null1_fast=fast(nul[0][k]), null2_fast=fast(nul[1][k]), found40=found(inj[40][k]), found80=found(inj[80][k]), found160=found(inj[160][k])) for k, t in T.items()]
with open(O / "stars.csv", "w", newline="", encoding="utf8") as f:
    w = csv.DictWriter(f, rows[0], lineterminator="\n"); w.writeheader(); w.writerows(rows)
ids = {t["gaia"]: k for k, t in T.items() if S[k].get("peaks")}; out = []
for p in sorted(glob.glob(sys.argv[3] + "/nss_*.reply")):
    for r in csv.DictReader(io.StringIO(open(p, encoding="utf8").read())):
        if r.get("source_id") in ids:
            out.append(dict(tic=ids[r["source_id"]], solution_type=r.get("solution_type", ""), significance=r.get("significance", ""), period=r.get("period", ""), period_error=r.get("period_error", ""), k1=r.get("semi_amplitude_primary", ""), k1_error=r.get("semi_amplitude_primary_error", "")))
out = [dict(t) for t in {tuple(o.items()) for o in out}]; out.sort(key=lambda o: (o["tic"], o["solution_type"]))
with open(O / "nss.csv", "w", newline="") as f:
    w = csv.DictWriter(f, out[0], lineterminator="\n"); w.writeheader(); w.writerows(out)
print(len(rows), "stars;", len(out), "NSS rows"); [print(o) for o in out]

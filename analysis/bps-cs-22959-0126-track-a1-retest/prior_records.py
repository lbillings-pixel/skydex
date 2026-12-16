"""Earlier REE / CP records of the 11 Track A1 stars from the saved raw replies (docs/prereg.md, "Previously uncatalogued").

Usage: python -I prior_records.py <raw_vizier dir> <raw_gaia dir> <parent catalog.csv> <out prior_records.json>
Rule (pre-registered): "already published as REE-rich" if GALAH DR3 (J/MNRAS/506/150) gives [Eu/Fe], [Nd/Fe], [La/Fe]
or [Ce/Fe] >= +1.0 with that element's flag = 0, or a catalogue lists the star as Ap / CP / roAp (here: Gaia DR3
vari_classifier_result, Gaia DR4 classifier, Renson III/260, Balona 2022 roAp tables).
"""
import csv
import io
import json
import sys
from pathlib import Path

RV, RG = Path(sys.argv[1]), Path(sys.argv[2])
ELS = ("La", "Ce", "Nd", "Eu", "Sm")
RULE_ELS = ("La", "Ce", "Nd", "Eu")
stars = [r for r in csv.DictReader(open(sys.argv[3], encoding="utf-8")) if r["track"] == "TrackA1_GALAH_Ap"]


def tsv_rows(p):
    if not p.exists():
        return None
    lines = [ln for ln in p.read_text(encoding="utf-8", errors="replace").splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 3:
        return []
    hdr = lines[0].split("\t")
    return [dict(zip(hdr, ln.split("\t"))) for ln in lines[3:]]  # header, units, dashes, rows


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


g3 = {r["source_id"]: r for r in csv.DictReader(open(RG / "gaia_dr3_vclass_stars.csv", encoding="utf-8"))}
g4 = {}
for r in csv.DictReader(open(RG / "gaia_dr4_vclass_stars.csv", encoding="utf-8")):
    g4.setdefault(r["source_id"], []).append(r)  # one row per DR4 classifier (Ovr, OvrCv, ...)
out = {"rule": __doc__.split("Rule (pre-registered): ")[1].strip(), "stars": {}}
for s in stars:
    key = s["name"].replace(" ", "_")
    rows = None  # None: not queried / failed; []: queried, no row
    for suffix in ("J_MNRAS_506_150_stars", "J_MNRAS_506_150_stars__byGaia"):
        rr = tsv_rows(RV / f"{key}__{suffix}.tsv")
        if rr is not None:
            rows = rr if rows is None else rows + rr
        if rr:
            break
    dr3 = None
    if rows:
        r = min(rows, key=lambda x: num(x.get("_r")) or 99)
        dr3 = {"sobject_id": r.get("GALAH", "").strip(), "sep_arcsec": num(r.get("_r")), "teff": num(r.get("Teff")),
               "flag_sp": num(r.get("Flagsp")),
               **{e: {"x_fe": num(r.get(f"[{e}/Fe]")), "flag": num(r.get(f"f_[{e}/Fe]"))} for e in ELS}}
    gid = s["gaia_dr3_source_id"]
    c3 = g3.get(gid, {}).get("best_class_name") or None
    c4 = [(r["classifier_name"], r["classifier_best_class_name"], num(r["classifier_best_class_prob"]))
          for r in g4.get(gid, []) if r["classifier_best_class_name"]]
    renson = tsv_rows(RV / f"{key}__III_260_catalog.tsv")
    balona = [tsv_rows(RV / f"{key}__J_MNRAS_510_5743_{t}.tsv") for t in ("table1", "table3", "tablea1", "tablea2")]
    dr3_hits = [e for e in RULE_ELS if dr3 and dr3[e]["x_fe"] is not None and dr3[e]["x_fe"] >= 1.0 and dr3[e]["flag"] == 0]
    cat_hits = []
    if c3 and any(k in c3.split("|") for k in ("CP", "MCP", "ROAP", "ACV")):
        cat_hits.append(f"Gaia DR3 classifier {c3}")
    for cname, cls, p4 in c4:
        if cls == "CP":
            cat_hits.append(f"Gaia DR4 classifier {cname} CP (p = {p4:.3f})")
    if renson:
        cat_hits.append("Renson III/260")
    if any(b for b in balona):
        cat_hits.append("Balona 2022")
    checked = {"galah_dr3": rows is not None, "renson": renson is not None,
               "balona": all(b is not None for b in balona), "gaia_dr3_class": True, "gaia_dr4_class": True}
    out["stars"][s["name"]] = {"gaia_dr3_source_id": gid, "galah_dr3": dr3, "dr3_rule_hits": dr3_hits,
                               "catalogue_hits": cat_hits, "checked": checked,
                               "verdict": "already published as REE-rich or CP" if (dr3_hits or cat_hits)
                               else "no earlier REE or Ap record found"}
n = sum(v["verdict"].startswith("already") for v in out["stars"].values())
out["n_already"] = n
out["n_stars"] = len(out["stars"])
json.dump(out, open(sys.argv[4], "w", encoding="utf-8"), indent=1)
for k, v in out["stars"].items():
    print(f"{k:24s} {v['verdict']:38s} DR3 {v['dr3_rule_hits']} cat {v['catalogue_hits']}")
print("already:", n, "of", len(out["stars"]))

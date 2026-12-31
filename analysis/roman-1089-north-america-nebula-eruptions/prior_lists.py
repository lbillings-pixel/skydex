"""Published variability tables against the reviewed stars and the lead star, by position (2 arcsec); chance rate = the same stars shifted by 30 arcsec in four directions.
usage: prior_lists.py <stars.csv of page_table.py> <dir with the saved replies> <lead ra> <lead dec> <out csv>"""
import csv, sys
from math import cos, hypot, radians
from pathlib import Path
R = Path(sys.argv[2]); LEAD = float(sys.argv[3]), float(sys.argv[4])
T = [(r["id"], float(r["ra"]), float(r["dec"]), r) for r in csv.DictReader(open(sys.argv[1], encoding="utf8"))]; T.append(("lead", *LEAD, None))


def vizier(f):
    """rows of a saved VizieR reply: (ra, dec, row)"""
    L = [l.split("\t") for l in Path(f).read_text("utf8", "replace").splitlines() if l.strip() and not l.startswith("#")]
    H = [x.strip() for x in L[0]]
    for l in L[3:]:
        r = dict(zip(H, [x.strip() for x in l]))
        try:
            yield float(r["_RAJ2000"]), float(r["_DEJ2000"]), r
        except ValueError:
            continue


TAB = {"VarWISE (Paz+ 2026)": [(float(r["ra"]), float(r["dec"]), r) for r in csv.DictReader(open(R / "irsa_varwiseext_box.csv", encoding="utf8"))]}
for name, f in (("Petrosky+ 2021 (WISE)", "viz_J_MNRAS_503_3975.tsv"), ("Chen+ 2020 (ZTF)", "viz_J_ApJS_249_18.tsv"), ("VSX", "viz_B_vsx_vsx.tsv"), ("Gaia DR3 variables", "viz_I_358_varisum.tsv"),
                ("Heinze+ 2018 (ATLAS)", "viz_J_AJ_156_241.tsv"), ("Oelkers+ 2018 (KELT)", "viz_J_AJ_155_39.tsv"), ("Hillenbrand+ 2022", "viz_J_AJ_163_263.tsv"), ("Bhardwaj+ 2019", "viz_J_A_A_627_A135.tsv"), ("Lucas+ 2017", "viz_J_MNRAS_472_2990.tsv")):
    TAB[name] = list(vizier(R / f))


def nearest(t, ra, de, r=2.):
    d = [(hypot((x - ra) * cos(radians(de)), y - de) * 3600, q) for x, y, q in t if abs(y - de) < .01]
    d = min(d, key=lambda z: z[0], default=(99, None)); return d if d[0] < r else (None, None)


box = [(x, y) for x, y, _ in TAB["VarWISE (Paz+ 2026)"]]; lo, hi = [min(z[k] for z in box) for k in (0, 1)], [max(z[k] for z in box) for k in (0, 1)]
print("VarWISE box", [round(v, 2) for v in lo + hi], "| stars outside it:", [n for n, x, y, _ in T if not (lo[0] <= x <= hi[0] and lo[1] <= y <= hi[1])])
out = []
for n, x, y, r in T:
    hit = {k: nearest(t, x, y) for k, t in TAB.items()}; hit = {k: v for k, v in hit.items() if v[0] is not None}
    v = hit.get("VarWISE (Paz+ 2026)", (None, {}))[1]; p = hit.get("Petrosky+ 2021 (WISE)", (None, {}))[1]
    out.append(dict(id=n, name="2MASS J20570733+4337043" if r is None else r["name"], cls="lead star" if r is None else r["class"], known_before="" if r is None else r["known"], tables=" + ".join(hit), varwise=v.get("designation", ""), varwise_w1_amp=v.get("w1_amp", ""), varwise_period_d=v.get("period1", ""), petrosky=p.get("WISE", ""), petrosky_w1_amp=p.get("Amp", ""), largest_sep_arcsec=round(max(z[0] for z in hit.values()), 2) if hit else ""))
w = csv.DictWriter(open(sys.argv[5], "w", newline="", encoding="utf8"), out[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(out)
for k, t in TAB.items():
    c = sum(nearest(t, x + dx / 3600 / cos(radians(y)), y + dy / 3600)[0] is not None for _, x, y, _ in T for dx, dy in ((30, 0), (-30, 0), (0, 30), (0, -30)))
    print(f"{k}: {len(t)} rows, matches {sum(k in o['tables'] for o in out)} of {len(out)}, shifted {c} of {4 * len(out)}")
y = [o for o in out if o["cls"] == "likely young"]; n = [o for o in y if not o["known_before"]]; none = [o for o in n if not o["tables"]]
print("likely young", len(y), "| in the lists of the pre-registration", len(y) - len(n), "| the other", len(n), ": in a published variability table", len(n) - len(none), "| in none", len(none), [o["id"] for o in none])
print("lead star:", out[-1])

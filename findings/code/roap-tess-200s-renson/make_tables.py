"""Collect every number the page quotes. usage: make_tables.py <data_dir> <out_dir>"""
import csv, json, re, sys
from pathlib import Path
import numpy as np
D, O = Path(sys.argv[1]), Path(sys.argv[2]); J = lambda n: json.load(open(D / n)); N = {"149850524": ("TIC 149850524", "BD-00 2119"), "190600952": ("TIC 190600952", "CD-35 5152"), "170902706": ("HD 161755", "TIC 170902706"), "429182005": ("HD 102812", "TIC 429182005")}
T = {t["tic"]: t for t in J("targets.json")}; S = {r["tic"]: r for r in J("s_targets.json")}; nb, al, px = J("neighbours.json"), J("alias.json"), J("pixels.json"); pred = J("prediction.json")["190600952"]["combined"]
run = [r for r in S.values() if r["n"]]; n_files = len(J("targets_failed.json")); want = sum(len(t["sectors"]) for t in T.values())
out = dict(stars_listed=len(T), searched=len(run), cool_searched=sum(T[r["tic"]]["cool"] for r in run), two_plus=sum(r["n"] > 1 for r in run), files=want - n_files, files_searched=sum(r["n"] for r in run), files_missing=n_files)
used = [s[0] for r in run for s in r["sectors"]]; out["sector_range"] = [min(used), max(used)]
out["null_detections"] = [sum(any(p["f"] >= 60 for p in r["peaks"]) for r in J(f"s_null{k}.json") if r["n"]) for k in (1, 2)]
out["completeness"] = {}
for a in (40, 80, 160):
    R = [r for r in J(f"s_inj{a}.json") if r["n"]]; g = lambda r: min(r["truth"][0], 432 - r["truth"][0]); hit = [any(abs(q["f"] - g(r)) <= 0.05 for q in r["peaks"]) for r in R]; out["completeness"][a] = round(float(np.mean(hit)), 2)
m = re.search(r"with data (\d+), testable (\d+), recovered (\d+)", (O / "gate1.txt").read_text()); out["controls"] = [int(v) for v in m.groups()]
pc = J("pixel_controls.json"); out["pixel_controls"] = {t: v["combined"][0]["p"] for t, v in pc.items()}; rows = []
for t, (nm, alt) in N.items():
    r = S[int(t)]; tt = T[int(t)]
    for k, fr in enumerate(nb[t]["freqs"]):
        if fr["f"] < 60:
            continue
        p = next(q for q in r["peaks"] if abs(q["f"] - fr["f"]) < 0.02); a = al[t]["freqs"][k]
        rows.append(dict(star=nm, other=alt, tic=int(t), sp=tt["sp"], doubt=tt["doubt"], ra=tt["ra"], dec=tt["dec"], gaia=tt["gaia"], G=round(nb[t]["G"], 2), Tmag=round(tt["Tmag"], 2), f=a["f"]["mean"], period_min=round(1440 / a["f"]["mean"], 2), alias=a["432-f"]["mean"], alias_min=round(1440 / a["432-f"]["mean"], 2),
                         amp_ppm=round(p["amp_ppm"]), sectors=" ".join(str(s[0]) for s in r["sectors"]), n_sectors=r["n"], p_search=p["p"], p_without_best=p["p_without_best"], p_pixels=px[t]["combined"][k]["p"],
                         offset_arcsec=round(float(np.hypot(*fr["mean_offset_arcsec"])), 1), offset_err=fr["err_arcsec"], offset_sigma=fr["target_sigma"], rotation_d=al[t]["rotation"]["P_days"], rotation_power=al[t]["rotation"]["mean_power"],
                         f_chi2=a["f"]["chi2"], f_dof=a["f"]["dof"]))
out["prediction"] = {str(c["f"]): c["p"] for c in pred}; out["prediction_sectors"] = [109, 110, 111]
with open(O / "candidates.csv", "w", newline="") as f:
    w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)
json.dump(out, open(O / "summary.json", "w"), indent=1); print(json.dumps(out))
for r in rows:
    print(r)

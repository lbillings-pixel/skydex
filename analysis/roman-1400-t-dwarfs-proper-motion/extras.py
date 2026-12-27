"""Table of the sources found by the extra pass (amendment A8), kept apart from the 26.
usage: extras.py <rescue.json> <places.json> <img_key3.json> <judge3.txt> <sigma2.json> <extra.csv>
Motion: catalogue J shift over the years since the middle of the J image the source is on (dates as in final.py)."""
import csv, json, sys
import numpy as np
rf, pf, kf, jf, sf, out = sys.argv[1:]; S = json.load(open(rf))["rows"]; L = json.load(open(pf)); K = json.load(open(kf)); sg = json.load(open(sf)); J = {l.split("|")[0]: l.rstrip("\n").split("|") for l in open(jf, encoding="utf8") if l.strip()}
E = {"172": (57274.28, 57635.25), "197": (55837.26, 56535.29), "218": (55143.07, 55499.29)}; yr = lambda m: 2000 + (m - 51544.5) / 365.25; NAME = {"172": "west", "197": "centre", "218": "east"}; rows = []; f3 = lambda x: "" if x is None or not np.isfinite(x) else f"{x:.3f}"
for r in S:
    n = next(k for k, v in K.items() if v["vid"] == r["video_row"]); st = K[n]["stack"].split("_")[2][:3]; t0, t1 = E[st]; dt = 2026.95 - yr((t0 + t1) / 2); o = r["offset_arcsec"]; j = np.array(o["J"]); s = max(float(np.interp(r["J_eso"], sg["J"]["m"], sg["J"]["s"])), .035); m = float(np.hypot(*j)); p = L[str(r["video_row"])]
    rows.append(dict(name=p["name"], ra_deg_2026_95=f'{p["ra"]:.6f}', dec_deg_2026_95=f'{p["dec"]:.6f}', video_row=r["video_row"], ra_deg_video=f'{r["ra_video"]:.6f}', dec_deg_video=f'{r["dec_video"]:.6f}', why_missed=r["why"], tile=r["tile"], years=f"{dt:.2f}", j_images=NAME[st], shifts_by_image=f"{dt:.2f} {j[0]:.3f} {j[1]:.3f}", **{b + "_eso": f3(r[b + "_eso"]) if b != "J" else f'{r["J_eso"]:.4f}' for b in "YJH"},
        **{f"d{x}_{b}_arcsec": f3(o[b][i]) for b in "JHY" for i, x in enumerate(("ra", "dec"))}, sigma_J_arcsec=f3(s), pm_ra_mas_yr=round(j[0] / dt * 1000), pm_dec_mas_yr=round(j[1] / dt * 1000), pm_mas_yr=round(m / dt * 1000), pm_err_mas_yr=round(float(np.hypot(s / dt, m / dt * (yr(t1) - yr(t0)) / 2 / 3 ** .5 / dt)) * 1000),
        **{b: f3(v) for b, v in r["mag"].items()}, **{b + "_err": f3(v) for b, v in r["mag_err"].items()}, **{b + "_n": v for b, v in r["n_exp"].items()}, image_review=J[n][3], image_note=J[n][5].replace(",", ";")))
with open(out, "w", newline="\n", encoding="utf8") as f: w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)
print([(r["name"], r["pm_mas_yr"], r["pm_err_mas_yr"], r["image_review"]) for r in rows])

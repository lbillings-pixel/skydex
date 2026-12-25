"""Tables for the page, from the result files only. usage: tables.py <results dir> <out dir>"""
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

R, O = Path(sys.argv[1]), Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True); J = lambda f: json.load(open(R / f)); yr = lambda m: 2000 + (m - 51544.5) / 365.25; T = 11342512
C = J("first_count.json"); F = J("typefit.json"); E = J("epochs_all.json"); A = J("astrom_T.json"); AF = J("after.json"); K = {q["row"]: p for p, q in J("judge_key.json").items() if q["kind"] == "star"}; V = {r["picture"]: r["verdict"] for r in csv.DictReader(open(R / "judge_verdicts.csv"))}; LAST = A["points"][3]["t"]; Q = J("quick_look.json"); QL = {q["row"]: q["lw"] for q in Q}
rows = []
for c in sorted(C, key=lambda c: (c["type"] != "T", c["f160w_vega"])):
    r = c["row"]; D = [q for q in csv.DictReader(open(R / "hst_dates" / f"hst_{r}.csv")) if q["proposal_id"] == "14610" and q["time_bounds_lower"]]; t = {b: yr(np.mean([float(q["time_bounds_lower"]) for q in D if q["energy_bandpassName"] == b])) for b in ("F160W", "F814W")}; t0 = t["F160W"] if r == T else np.mean(list(t.values())); P = [e for e in E[str(r)] if np.isfinite(e["off"][0]) and max(e["sd"]) < 10]; third = min(P, key=lambda e: math.hypot(*e["sd"])) if P else None; part = sp = ex = ""
    if third:
        d = np.array([c["dx"], c["dy"]]); f0 = (third["t"] - 2017.9) / (2026.95 - 2017.9); part = f0 + float(np.array(third["off"]) @ d) / 1000 / float(d @ d); sp = math.hypot(*third["sd"]) / 2 ** .5 / 1000 / math.hypot(*d); ex = (third["t"] - t0) / (LAST - t0)
    f = F[str(r)]; verdict = V[K[r]]; still = bool(third) and abs(part - 1) < 3 * max(sp, .02) and part > .9
    status = "blend" if still else ("mover" if verdict == "MOVED" else "not decided")
    rows.append(dict(row=r, colour_type=c["type"], ra_2017="%.6f" % c["ra"], dec_2017="%.6f" % c["dec"], ra_2026="%.6f" % (c["ra"] + c["dx"] / 3600 / math.cos(math.radians(c["dec"]))), dec_2026="%.6f" % (c["dec"] + c["dy"] / 3600), f160w_vega="%.2f" % c["f160w_vega"], f160w_snr="%.0f" % c["f160w_snr"], f110w_f160w="%.2f" % c["F110W-F160W"], hubble_year="%.2f" % t0, webb_year="%.2f" % LAST, shift_east="%.3f" % c["dx"], shift_north="%.3f" % c["dy"], motion_mas_yr="%.1f" % (c["d"] * 1000 / (LAST - t0)), third_date=third["date"] if third else "", third_filter=third["filt"] if third else "", part_covered="%.2f" % part if third else "", part_error="%.2f" % sp if third else "", part_expected="%.2f" % ex if third else "", judge=verdict, best_type=f["best"], type_low=f["lo_scaled"], type_high=f["hi_scaled"], type_chi2="%.1f" % f["chi2"], type_dof=f["dof"], f360m_f430m_minus_m33="%.2f" % (QL[r]["colour"] - QL[r]["field"]), status=status))
w = csv.DictWriter(open(O / "stars.csv", "w", newline=""), list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)


def factors(t, ra, de):
    e = get_body_barycentric("earth", Time(t, format="jyear", scale="tdb")).xyz.to_value("au"); a, d = math.radians(ra), math.radians(de); return e[0] * math.sin(a) - e[1] * math.cos(a), e[0] * math.cos(a) * math.sin(d) + e[1] * math.sin(a) * math.sin(d) - e[2] * math.cos(d)


c = [q for q in C if q["row"] == T][0]; p0 = np.array(E[str(T)][0]["pred"]) - (E[str(T)][0]["t"] - 2017.9) / (2026.95 - 2017.9) * np.array([c["dx"], c["dy"]]); L = [("PHATTER catalogue (infrared)", A["points"][0]["t"], p0, (.0025, .0025), "")] + [(q["band"], q["t"], np.array(q["pos"]), q["err"], q["n"]) for q in A["points"]]
with open(O / "t_star_positions.csv", "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n"); w.writerow(["measurement", "year", "east_mas", "north_mas", "error_east_mas", "error_north_mas", "comparison_stars", "parallax_factor_east", "parallax_factor_north"])
    for n, t, p, e, k in L: w.writerow([n, "%.4f" % t, *("%.1f" % v for v in (p - p0) * 1000), *("%.1f" % (v * 1000) for v in e), k, *("%.3f" % v for v in factors(t, c["ra"], c["dec"]))])
m = J("models.json"); w = csv.writer(open(O / "models.csv", "w", newline=""), lineterminator="\n"); w.writerow(["model", "teff_K", "logg", "f360m_f430m_ab", "f360m_f405n_ab", "f405n_f430m_ab"])
for r in m["models"]: w.writerow([r["model"], "%.0f" % r["teff"], r["logg"], *("%.3f" % r[k] for k in ("c360_430", "c360_405", "c405_430"))])

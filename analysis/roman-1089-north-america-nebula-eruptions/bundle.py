"""Collect the tables attached to the page from the run's result files; nothing is calculated here except joins and counts of rows.
usage: bundle.py <run dir> <out dir>"""
import csv, json, re, sys
from pathlib import Path
R, O, H = Path(sys.argv[1]), Path(sys.argv[2]), Path(__file__).resolve().parent; O.mkdir(parents=True, exist_ok=True)
rd = lambda f: list(csv.DictReader(open(f, encoding="utf8")))


def wr(name, rows, cols=None):
    w = csv.DictWriter(open(O / name, "w", newline="", encoding="utf8"), cols or list(rows[0]), lineterminator="\n", extrasaction="ignore"); w.writeheader(); w.writerows(rows); print(name, len(rows), "rows")


wr("light_curve.csv", rd(R / "out/lead_star.csv"))
S = []
for r in rd(R / "data/spherex/N189/spherex_k.csv"):
    if r["K"]: S.append(dict(band="K", kind=r["kind"], mag_2mass=r["k2mass"], exposure=r["obs"], year=f"{float(r['year']):.4f}", wavelength_micron=f"{float(r['wl']):.4f}", mag=f"{float(r['K']):.4f}", err=f"{1.0857 * float(r['err']) / float(r['ratio']):.4f}"))
wr("spherex.csv", S)
num = lambda x, f: format(float(x), f) if x else ""; Q = []
for n, d in (("2MASS J20570733+4337043", "N189"), ("HBC 722", "HBC722")):
    p, k = rd(R / f"data/spec/{d}/spectrum.csv"), rd(R / f"data/spec/{d}/spectrum_overflow.csv"); assert [(r["kind"], r["obs"], r["wl"]) for r in p] == [(r["kind"], r["obs"], r["wl"]) for r in k]
    Q += [dict(star={"star": n, "check": n + " neighbour"}[r["kind"]], detector=r["det"], exposure=r["obs"], year=num(r["year"], ".4f"), wavelength_micron=num(r["wl"], ".5f"), flag=r["flag"], flux_mjy=num(r["flux_mjy"], ".5g"), err_mjy=num(r["err"], ".3g") if r["flux_mjy"] else "", flux_overflow_kept_mjy=num(q["flux_mjy"], ".5g"), err_overflow_kept_mjy=num(q["err"], ".3g") if q["flux_mjy"] else "") for r, q in zip(p, k)]
wr("spectrum.csv", Q); wr("allwise_neighbours.csv", rd(R / "data/dustlaw/awise_neighbour.csv"))
A = [dict(zip(("year", "wavelength_micron", "aperture_mag", "fit_mag"), m)) for m in re.findall(r"^\s+([\d.]+)\s+([\d.]+) micron\s+aperture ([\d.]+)\s+fit ([\d.]+)", (R / "work/spherex_aper.log").read_text("utf8"), re.M)]; wr("spherex_aperture.csv", A)
(O / "water_log.txt").write_text("\n".join(f"## {h}\n" + re.sub(r"(?m)^(N189)", "2MASS J20570733+4337043", (R / f"work/{f}.log").read_text("utf8")) for h, f in (("500 resamples, as fixed before (A14)", "water"), ("30000 resamples (A16)", "water_30000"), ("30000 resamples, overflow values kept (A16)", "water_overflow"))), "utf8", newline="\n"); wr("near_wise.csv", rd(R / "out/near_wise.csv"), ["id", "name", "table", "entry", "separation_arcsec"])
wr("neighbours.csv", [r for r in rd(R / "out/lead_neighbours.csv") if r["band"] == "UKIDSS K" or float(r["dx"]) ** 2 + float(r["dy"]) ** 2 < .36])
P = {r["id"]: r for r in rd(R / "out/prior_lists.csv")}; T = rd(R / "out/stars.csv"); Y = {r["id"]: r for r in rd(R / "data/class.csv")}; E = {p["id"]: p["year"] for p in json.load(open(R / "data/plan.json")) if p["kind"] == "candidate"}
for r in T:
    r.update({k: P[r["id"]][k] for k in ("known_before", "tables", "varwise", "petrosky")}, wise_regular=Y[r["id"]]["wise_regular"], image_ref_year=round(E[r["id"]], 3), wise_long_since=round(2000 + (float(Y[r["id"]]["wise_since"]) - 51544.5) / 365.25, 2) if Y[r["id"]]["wise_since"] else "", wise_long_size=Y[r["id"]]["wise_size"], wise_long_band=Y[r["id"]]["wise_band"], spitzer_or_wise_excess="yes" if "1.0" in (Y[r["id"]]["spitzer_excess"], Y[r["id"]]["wise_excess"]) else "")
wr("stars.csv", T, ["id", "name", "ra", "dec", "kind", "tier", "k1", "y1", "k2", "y2", "k26", "change_max", "change_vs_nearest", "dmag_image", "image_ref_year", "class", "words", "wise_long_since", "wise_long_size", "wise_long_band", "lists", "spitzer_or_wise_excess", "wise_regular", "known_before", "tables", "varwise", "petrosky"])
K = json.load(open(R / "data/key.json")); B = {r["item"]: r for r in rd(R / "data/blind_answers.csv")}; I = {r["id"]: r for r in rd(R / "data/image_list.csv")}
wr("review.csv", [dict(item=n, kind=k["kind"], id=k["id"], catalogue=I[k["id"]]["kind"] if k["kind"] == "candidate" else "unchanged", chosen_as=I[k["id"]]["why"] if k["kind"] == "candidate" else "control", answer=B[n]["answer"], dmag_image=round(k["dmag_image"], 3), missing_core=k["missing_core"], note=B[n]["note"]) for n, k in sorted(K.items(), key=lambda q: int(q[0]))])
wr("not_looked_at.csv", [dict(r, k1=r["k1"][:7], k2=r["k2"][:7], k26=r["k26"][:7], ra=f"{float(r['ra']):.6f}", dec=f"{float(r['dec']):.6f}") for r in rd(R / "data/not_looked_at.csv")], ["id", "ra", "dec", "kind", "tier", "k1", "k2", "k26"])
n = lambda f: len(rd(R / f)); L = Path(R / "data/lists/J_ApJS_193_25.tsv").read_text("utf8", "replace"); row = next(l for l in L.splitlines() if "20570733+4337043" in l); head = next(l for l in L.splitlines() if l.startswith("_RAJ2000") and "[RGS2011]" in l).split("\t"); q = dict(zip([h.strip() for h in head], [x.strip() for x in row.split("\t")])); hb = next(l for l in L.splitlines() if "20581702+4353433" in l and "LkHa188/G4" in l).split("\t"); hb = dict(zip([h.strip() for h in head], [x.strip() for x in hb]))
J = dict(opened=n("data/list_opened.csv"), set_aside_gaps=n("data/gaps.csv"), main_list=n("data/list_main.csv"), movers=n("data/movers.csv"), images=n("data/image_list.csv"), not_looked_at=n("data/not_looked_at.csv"), seen_once=n("data/list_once.csv"), rebull2011=dict(number=q["recno"], cls=q["cl"], cluster=q["Clu"], twomass=q["2MASS"]), hbc722_cluster=hb["Clu"], varwise={k: P["lead"][k] for k in ("varwise", "varwise_w1_amp", "varwise_period_d")}, too_bright=dict(zip(("ukidss_stars", "left"), (int(re.search(r"UKIDSS stars K 11.5-16.5: (\d+)", (R / "work/too_bright.log").read_text("utf8"))[1]), int(re.search(r"saturated in F184: (\d+)", (R / "work/too_bright.log").read_text("utf8"))[1])))))
json.dump(J, open(O / "counts.json", "w", newline="\n"), indent=1); print(J)
for f in ("docs/gate_run3.txt", "docs/gate_run2.txt"): (O / Path(f).name).write_bytes((H / f).read_bytes())

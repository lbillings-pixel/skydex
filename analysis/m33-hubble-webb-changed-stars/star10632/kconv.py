"""Star 10632 on the UKIRT K scale at the two Webb dates with a 2 micron filter, two ways:
(a) the zero point K - F212N of ordinary red field stars (UKIRT/WFCAM, Javadi et al. 2015) with a correction for the star's own steeper spectrum; December 2026 only;
(b) K from the star's own Webb fluxes (broad and medium filters, not a spectrum): power laws between the filters, averaged over K (2.03-2.37 micron, flat, photon-weighted), Vega zero point 631 Jy. The aperture corrections are approximate (5-10%).
usage: kconv.py <sed.txt> <old.txt> <kscale.txt> <nearinfrared.csv> <out.json> <webb_pairs.csv>"""
import csv, json, re, sys
import numpy as np
rd = lambda p: open(p, encoding="utf-8").read()
S = rd(sys.argv[1]).split("== row 5370")[0]; new = {b: float(re.search(rf"{b} o009:\s+([\d.]+)", S).group(1)) for b in ("f150w", "f212n", "f360m")}
old = {b: float(re.search(rf"row 10632 {b}\s+MJD 59809\.8.*?:\s+([\d.]+) \+-", rd(sys.argv[2])).group(1)) for b in ("F090W", "F200W", "F335M")}
x = np.linspace(2.03, 2.37, 400); mean = lambda g: (g(x) / x).sum() / (1 / x).sum()
def spec(w, f): return lambda l: np.exp(np.interp(np.log(l), np.log(w), np.log(f)))
k = lambda f: 2.5 * np.log10(631e6 / f)
g26 = spec([1.501, 2.120, 3.621], [new[b] for b in ("f150w", "f212n", "f360m")]); g22 = spec([0.903, 1.989, 3.365], [old[b] for b in ("F090W", "F200W", "F335M")])
rat = lambda g: 2.5 * np.log10(mean(g) / g(np.array([2.12]))[0])
bb = lambda T, A: rat(lambda l: l ** -3 / np.expm1(14387.8 / (l * T)) * 10 ** (-.4 * A * .114 * (l / 2.2) ** -1.7)); ref = [bb(T, A) for T in (3000, 3500, 4000) for A in (0, 1)]
K0 = float(re.search(r"K scale ([\d.]+)", rd(sys.argv[3])).group(1)); a = [K0 - (rat(g26) - r) for r in (min(ref), max(ref))]
U = [float(r["mag"]) for r in csv.DictReader(open(sys.argv[4])) if r["band"] == "K"]; faint = max(U)
out = dict(k_2026_zero_point_only=K0, k_2026_field_stars=[round(float(min(a)), 2), round(float(max(a)), 2)], k_2026_own_spectrum=round(float(k(mean(g26))), 2), k_2022_own_spectrum=round(float(k(mean(g22))), 2), faintest_earlier_k=faint, earlier_k_measurements=len(U))
allk = [*a, k(mean(g26))]; out["fainter_2026"] = [round(float(min(allk)) - faint, 2), round(float(max(allk)) - faint, 2)]; out["fainter_2022"] = round(float(k(mean(g22))) - faint, 2)
W = {}
for r in csv.DictReader(open(sys.argv[6])):
    if r["role"] == "neighbour" and float(r["flux_new_uJy"]) > 0: W.setdefault((r["filter_old"], r["filter_new"]), []).append(2.5 * np.log10(float(r["flux_old_uJy"]) / float(r["flux_new_uJy"])))
s15, s21 = 10 ** (.4 * np.median(W["F150W", "F150W"])), 10 ** (.4 * np.median(W["F200W", "F212N"]))  # test: neighbours read fainter in December 2026; F200W and F212N differ, so the second is an upper limit
out["k_2026_own_f150w_scaled"] = round(float(k(mean(spec([1.501, 2.120, 3.621], [new["f150w"] * s15, new["f212n"], new["f360m"]])))), 2); out["k_2026_own_f150w_f212n_scaled"] = round(float(k(mean(spec([1.501, 2.120, 3.621], [new["f150w"] * s15, new["f212n"] * s21, new["f360m"]])))), 2); out["f212n_below_f200w_neighbours"] = round(float(np.median(W["F200W", "F212N"])), 3)
json.dump(out, open(sys.argv[5], "w"), indent=1); print(json.dumps(out, indent=1))

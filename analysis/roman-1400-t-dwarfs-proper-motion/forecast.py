"""Expected T4 to T9 dwarfs, corrected (amendments A6 to A8, made after the 26 were known; cuts and list unchanged).
usage: forecast.py <the eight arguments of leak.py; the last is ignored> <tiles.json> <epochs.json> <rescue_count.json> <out.json>
Changes against leak.py's forecast, one after the other:
1. VIDEO J detection taken at the star's J (ESO), not at its F129: T dwarfs are brighter in J for their F129 than ordinary stars.
2. Velocities relative to the Sun from Soubiran+2003 (astro-ph/0210628, Table and sect. 5): thin disc lag 12, dispersions (39, 20, 20); thick disc lag 51, (63, 39, 39) km/s;
   the Sun's U and W, 11.1 and 7.25 km/s, from Schoenrich+2010 (0912.3693). Before: random directions, Rayleigh speeds with the 29 km/s median of Faherty+2009.
3. Thick disc: 12% of the thin disc locally, height 900 pc (Juric+2008). The published density is the sum of both, so the thin part is 1/1.12 of it.
4. (A7) VIDEO's Y and H images are not from the same years as J: their shifts are scaled by the ratios measured on other moving sources (epochs.json). Lowers the number,
   because the motion test asks for equal shifts.
5. (A8) The look-up of the Roman source missed part of the moving sources: share lost by tile and J (rescue.py count).
6. (A8) Both losses repaired: shifts compared after scaling by the ratios, no look-up loss. Step 6 minus step 5 is what the extra pass should find.
Each step by tile, with the tile's own years (A4)."""
import json, math, sys
from pathlib import Path
import numpy as np
H = Path(__file__).resolve().parent; tj, ej, lj, out_ = sys.argv[9:13]; sys.argv = sys.argv[:9]; __file__ = str(H / "leak.py"); T_ = json.load(open(tj)); RT = json.load(open(ej))["ratios"]; LOSS = json.load(open(lj))["loss_by_tile_J_under_over_22"]; DATES = LOOK = FIXED = False; src = (H / "leak.py").read_text(encoding="utf8").split("K21L = {")[0]
assert src.count("cj(F)") == 1 and src.count("- [11, 12, 7]") == 1
for a_, b_ in (("ob = {b: off + rng", "ob = {b: off * SENS.get('r' + b, 1) + rng"), ('ob["H"] = off + rng', 'ob["H"] = off * SENS.get("rH", 1) + rng')): assert src.count(a_) == 1; src = src.replace(a_, b_)
for a_, b_ in (("t &= rng.random(n) < cj(F);", "t &= (rng.random(n) >= np.where(J < 22, *SENS['loss'])) if SENS.get('loss') else True; t &= rng.random(n) < cj(F);"), ('(ob[b] - ob["J"])', '(ob[b] / (SENS["r" + b] if SENS.get("fixed") else 1) - ob["J"])')): assert src.count(a_) == 1; src = src.replace(a_, b_)
src = src.replace("cj(F)", "(cj(J - dJ) if FIX else cj(F))").replace("- [11, 12, 7]", "+ [-11.1, 0, -7.25]"); FIX = False; exec(src)   # lags below are relative to the Sun
C = {t: templ(20 + t, 21 + t) for t in range(4, 10)}; C = {t: c if len(c) > 3 else templ(28, 30) for t, c in C.items()}; K, B = ns["K21"], ns["B21"]; B = {**B, "T9": (K["T9"][0], K["T9"][1])}
def run(tab, thin, thick, hz=290, n=150000):
    tot = fld_ = 0; var = {t: 0. for t in range(4, 10)}; by = []
    for yr, w, tl, lo_ in zip(T_["years"], T_["share"], ("west", "centre", "east"), LOSS):
        SENS["base"] = yr; SENS["loss"] = lo_ if LOOK else None; SENS["fixed"] = FIXED; x = 0; SENS.update({"r" + b: RT[f"{b} {tl}"]["ratio"] if DATES else 1 for b in "YH"})
        for t in range(4, 10):
            rho = tab[f"T{t}"][0]; a = (10 + t, ns["poly"](ns["CJ"], 10 + t + .25), .6); f = 1 / 1.12 if thick else 1; z = pop(*a, rho * f, hz, thin, C[t], n, 1200) + (pop(*a, rho * f * .12, 900, thick, C[t], n, 2000) if thick else 0); v = z[2].sum(); fld_ += w * z[0].sum(); x += v; var[t] += w * v
        by.append(round(float(w * x), 2)); tot += w * x
    err = math.sqrt(sum((var[t] * tab[f"T{t}"][1] / tab[f"T{t}"][0]) ** 2 for t in var)); return dict(total=round(float(tot), 1), density_error=round(err, 1), by_tile_w_c_e=by, survive=round(float(tot / fld_), 3), by_type={f"T{t}": round(float(v), 1) for t, v in var.items()})
thin, thick = (12, 39, 20, 20), (51, 63, 39, 39); o = dict(J_eso_minus_F129_of_ordinary_stars=round(dJ, 3) if "dJ" in globals() else None)
if "dJ" not in globals(): dJ = float(np.nanmedian(A[bright, 4] - M["f129"][bright])); o["J_eso_minus_F129_of_ordinary_stars"] = round(dJ, 3)
o["J_minus_F129_AB_of_T4_T9"] = [round(float(np.median([c["J"] for c in C[t]])), 2) for t in range(4, 10)]
o["before (A4)"] = run(K, None, None); FIX = True; o["1 J detection"] = run(K, None, None); o["2 velocities"] = run(K, thin, None); o["3 thick disc (A6)"] = run(K, thin, thick); DATES = True; o["4 band dates (A7)"] = run(K, thin, thick); LOOK = True; o["5 look-up loss = corrected (A8)"] = run(K, thin, thick); C7 = o["5 look-up loss = corrected (A8)"]
o["height 200 pc"] = run(K, thin, thick, 200); o["height 400 pc"] = run(K, thin, thick, 400); o["Best+2021 densities"] = run(B, thin, thick)
LOOK = False; FIXED = True; o["6 both losses repaired (A8)"] = run(K, thin, thick); o["6 height 200 pc"] = run(K, thin, thick, 200); o["6 height 400 pc"] = run(K, thin, thick, 400); o["6 Best+2021 densities"] = run(B, thin, thick)
m = C7["total"]; pois = lambda m, k=26: 1 - sum(math.exp(-m) * m ** i / math.factorial(i) for i in range(k)); g = np.random.default_rng(6).normal(m, C7["density_error"], 20000)
o["chance_of_26_or_more"] = dict(counting_only=round(pois(m), 3), with_density_error=round(float(np.mean([pois(max(x, .1)) for x in g[:5000]])), 3)); o["chance_of_14_or_more_east"] = round(pois(C7["by_tile_w_c_e"][2], 14), 3); json.dump(o, open(out_, "w"), indent=1)
for k, v in o.items(): print(k, v)

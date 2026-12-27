"""Gate 1: expected T and Y dwarfs with a usable older detection, counted separately, from PUBLISHED densities.
usage: gate1.py <depth.json> <out.json>     No real candidate is looked at.
Densities: Kirkpatrick+2021 (2011.11616) Table 15, per integer subtype, 1e-3 pc^-3. Best+2021 (2010.15853) Table 2 as a check for T0-T8.
Absolute magnitudes: Kirkpatrick+2021 Table 13, M_J(MKO) and M_ch2 against type, rms 0.60 and 0.31 (Vega).
Scale height: 290 pc (Ryan+2011, quoted by Ryan+2017). Tangential speeds: Rayleigh with the 29 km/s median of Faherty+2009 (0809.3008),
the sample without its > 100 km/s objects. VISTA J is taken as MKO J. Binaries, thick disc and halo not added."""
import json, math, sys
import numpy as np
D = json.load(open(sys.argv[1])); rng = np.random.default_rng(1400)
K21 = {"T0": (.24, .09), "T1": (.24, .09), "T2": (.44, .12), "T3": (.27, .10), "T4": (.47, .13), "T5": (1.18, .20), "T6": (1.45, .22), "T7": (1.52, .23),
       "T8": (3.54, .47), "T9": (1.86, .32), "Y0": (2.50, .63), "Y1": (1.21, .36)}
B21 = {"T0": (.13, .05), "T1": (.18, .07), "T2": (.35, .10), "T3": (.19, .06), "T4": (.36, .10), "T5": (.91, .16), "T6": (.97, .18), "T7": (1.40, .22), "T8": (1.34, .23)}
CJ = [11.808, .33790, -.19013, .071759, -.0099829, 6.3147e-4, -1.8672e-5, 2.1526e-7]
C2 = [10.071, .18897, -.062186, .019711, -.0023844, 1.3230e-4, -3.3136e-6, 2.9971e-8]
num = lambda s: {"T": 10, "Y": 20}[s[0]] + int(s[1]) + .25
poly = lambda c, x: sum(k * x ** i for i, k in enumerate(c))
AB = .916  # J_AB - J_Vega, VISTA; Roman F129 is taken as equal to J (AB), limit from the catalogues' own errors
SR = (math.pi / 180) ** 2; sinb = math.sin(math.radians(58)); S1 = 29 / 1.1774
A_J = 4.5 * D["video_and_roman_deg2"] / D["video_deg2"]; A_S = 9.4 * D["deepdrill_and_roman_deg2"] / D["deepdrill_deg2"]
CH2 = -2.5 * math.log10(D["deepdrill_flux_uJy_at_snr5"] * 1e-6 / 179.7)
def count(tab, survey, lim, hz=290, n=400000, dmax=1200):
    """per type: [old detection and Roman F129, the same and motion above 5 sigma]"""
    out = {}
    for t, (rho, _) in tab.items():
        x = num(t); d = dmax * rng.random(n) ** (1 / 3); w = np.exp(-d * sinb / hz); mu5 = 5 * np.log10(d / 10); z = rng.normal(size=n)
        J = poly(CJ, x) + .60 * z + mu5; c = poly(C2, x) + .31 * z + mu5
        if survey == "J": m, base, fw, floor, area = J, 15.4, .85, .03, A_J
        else: m, base, fw, floor, area = c, 10.6, 1.8, .10, A_S
        snr = 5 * 10 ** (.4 * (lim - m)); sig = np.hypot(1.3 * fw / 2.355 / snr, floor)
        mu = np.hypot(rng.normal(0, S1, n), rng.normal(0, S1, n)) / 4.74 / d
        ok = (m < lim) & (J + AB < D["roman_5sigma_AB_f129"][0]); f = rho * 1e-3 * area * SR / 3 * dmax ** 3 / n
        out[t] = [float((w * ok).sum() * f), float((w * (ok & (mu * base > 5 * sig))).sum() * f)]
    return out
def total(o, keys): return [round(sum(o[k][i] for k in keys if k in o), 2) for i in (0, 1)]
G = {"T0-T4": ["T0", "T1", "T2", "T3", "T4"], "T5-T7": ["T5", "T6", "T7"], "T8-T9": ["T8", "T9"], "all T": [k for k in K21 if k[0] == "T"], "Y0-Y1": ["Y0", "Y1"]}
res = {"area_J": round(A_J, 2), "area_ch2": round(A_S, 2), "ch2_limit_vega": round(CH2, 2), "M_J": {t: round(poly(CJ, num(t)), 2) for t in K21}, "M_ch2": {t: round(poly(C2, num(t)), 2) for t in K21}}
runs = {"VIDEO J<23.3 (adopted)": (K21, "J", 23.3, 290), "VIDEO J<23.0": (K21, "J", 23.0, 290), "VIDEO J<23.58 (published 5 sigma)": (K21, "J", 23.58, 290),
        "VIDEO J<23.3, height 200 pc": (K21, "J", 23.3, 200), "VIDEO J<23.3, height 400 pc": (K21, "J", 23.3, 400), "VIDEO J<23.3, Best+2021 T0-T8": (B21, "J", 23.3, 290),
        "Spitzer 4.5 um": (K21, "S", CH2, 290), "Spitzer 4.5 um, 0.5 mag brighter": (K21, "S", CH2 - .5, 290)}
for name, a in runs.items():
    o = count(*a); res[name] = {g: total(o, k) for g, k in G.items()}
    if name.endswith("adopted)") or name == "Spitzer 4.5 um": res[name]["density_error"] = {g: [round(math.sqrt(sum((o[k][i] * K21[k][1] / K21[k][0]) ** 2 for k in G[g])), 2) for i in (0, 1)] for g in ("all T", "Y0-Y1")}
json.dump(res, open(sys.argv[2], "w"), indent=1)
for k, v in res.items(): print(k, v)

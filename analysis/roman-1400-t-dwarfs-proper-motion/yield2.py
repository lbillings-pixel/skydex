"""Expected T dwarfs that pass the frozen motion test, before colour losses. usage: yield2.py <depth.json> <sigma2.json> <eval.json> <out.json>
Same published inputs as gate1.py (imported by running it is avoided: its tables are read from its source)."""
import json, re, sys
from pathlib import Path
import numpy as np
src = Path(__file__).with_name("gate1.py").read_text().split("def total")[0]; argv, sys.argv = sys.argv, [sys.argv[0], sys.argv[1], "-"]; ns = {}; exec(src, ns); sys.argv = argv
S, E = json.load(open(argv[2])), json.load(open(argv[3])); rng = np.random.default_rng(1401); keep = 1 - E["B_red_stars"]["0-24.2"]["untestable"]; ZPJ = 1.192; out = {}
for name, tab, hz in (("Kirkpatrick+2021", ns["K21"], 290), ("height 200 pc", ns["K21"], 200), ("height 400 pc", ns["K21"], 400), ("Best+2021", ns["B21"], 290)):
    o = {}
    for t, (rho, _) in tab.items():
        if t[0] != "T": continue
        n, dm = 400000, 1200; d = dm * rng.random(n) ** (1 / 3); J = ns["poly"](ns["CJ"], ns["num"](t)) + .6 * rng.normal(size=n) + 5 * np.log10(d / 10) + ZPJ
        s = np.maximum(np.interp(J, S["J"]["m"], S["J"]["s"]), .035); mv = np.hypot(rng.normal(0, ns["S1"], n), rng.normal(0, ns["S1"], n)) / 4.74 / d * 15.4
        ok = (J < 24.2) & (mv + 0 >= np.maximum(.30, 5 * s)) & (mv < 2.5); o[t] = float((np.exp(-d * ns["sinb"] / hz) * ok).sum() * rho * 1e-3 * ns["A_J"] * ns["SR"] / 3 * dm ** 3 / n * keep)
    out[name] = {g: round(sum(o.get(k, 0) for k in ks), 1) for g, ks in {"T0-T4": ["T0", "T1", "T2", "T3", "T4"], "T5-T7": ["T5", "T6", "T7"], "T8-T9": ["T8", "T9"], "all T": list(o)}.items()}
json.dump(out, open(argv[4], "w"), indent=1); print(json.dumps(out, indent=1))

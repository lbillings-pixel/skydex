"""S10 post-unblinding copy of pf_spec_types.py for 515/764 (args: <tag> <roll:snr,...>); not gating."""
"""Post-unblinding, not gating (pf/PLAN.md "POST-UNBLINDING NOTES"): chi^2 of every SpeX standard and of the best galaxy and
quasar against 41y66_311's combined prism spectrum (both programs), relative to the best template, rescaled by the best
fit's reduced chi^2 exactly as pf_spec_classify.fit does; and the frozen rule rerun with the best standard removed.
Reads only the saved per-program spectra (pf/spec311/unblind/spec311_roll*.csv).
Usage: python -I pf_spec_types.py > pf/spec311/types311.txt"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, "tools")
import pf_spec_classify as K

TAG = sys.argv[1]; SNR = {k: float(v) for k, v in (x.split(":") for x in sys.argv[2].split(","))}
rolls = {rl: pd.read_csv(f"pf/spec2/t{TAG}/unblind/spec{TAG}_roll{rl}.csv") for rl in SNR}
tot, n = {}, 0
for rl, C in rolls.items():
    C = C[(C.lam >= K.LO) & (C.lam <= K.HI) & np.isfinite(C.f) & np.isfinite(C.sig) & (C.sig > 0)]
    T = K.templates(C.lam.values); n += len(C)
    for name, t in T.items():
        ok = np.isfinite(t)
        if ok.sum() < 10 or not np.any(t[ok] != 0): tot[name] = np.inf; continue
        w = 1 / C.sig.values[ok] ** 2
        a = (w * C.f.values[ok] * t[ok]).sum() / (w * t[ok] ** 2).sum()
        tot[name] = tot.get(name, 0.0) + float((w * (C.f.values[ok] - a * t[ok]) ** 2).sum())
best = min(tot, key=tot.get)
scale = max(tot[best] / (n - len(rolls)), 1.0)
print(f"bins {n}; best template {best}; reduced chi2 {tot[best] / (n - len(rolls)):.2f}")
print("delta chi2 relative to the best, rescaled:")
for name in [f"{c}{i}.0" for c in "MLT" for i in range(10)]:
    print(f"  {name} {(tot[name] - tot[best]) / scale:+.1f}")
g = min((k for k in tot if k.startswith("gal")), key=tot.get); q = min((k for k in tot if k.startswith("qso")), key=tot.get)
print(f"  best galaxy {g} {(tot[g] - tot[best]) / scale:+.1f}")
print(f"  best quasar {q} {(tot[q] - tot[best]) / scale:+.1f}")
R = K.fit(rolls, 25.0, SNR, exclude=(best,))
a = R["scopes"]["all"]
print(f"frozen rule with {best} removed: {R['decision']}; best {a['best']}; delta chi2 (best non-T minus best T) {a['dchi_nonT_minus_T']:+.1f}")

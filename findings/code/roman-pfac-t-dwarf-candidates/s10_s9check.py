"""S10 check: the S9 contamination test (synthetic / injected F129, F158 per roll in 0.75-1.40; red chi^2 <= 4) on the dimmed T5
injections (T5d, positions 3-5) of one candidate. Injected band fluxes = dimming factor (from the tile log) x the template scaled to
the candidate's F129. Usage: python -I pf/spec2/s9check.py <tdir> <candidate>"""
import sys, os, glob, json, re
sys.path.insert(0, "tools")
import numpy as np
os.environ["PF_TARGET"] = sys.argv[2]
import pf_spec_fm as F, pf_spec_extract as X, pf_spec_classify as K, pf_spec_inject as I
from pf_spec_unblind2 import synth  # identical copy of pf_spec_controls.synth
tdir = sys.argv[1]
for k in (3, 4, 5):
    d = f"{tdir}/inject/T5d_p{k}"
    use = [json.load(open(f))["exp"] for f in sorted(glob.glob(d + "/*_tile.json")) if json.load(open(f))["tile_pass"]]
    res, _ = X.run(d, d + "/ext_s9", use=use, log=lambda *a: None)
    R = K.fit({rl: v["comb"] for rl, v in res.items()}, 25.0, {rl: v["snr"] for rl, v in res.items()}, log=lambda *a: None)
    out = []
    for rl, v in res.items():
        exp = v["per_exp"][0].exp.iloc[0]; sca = int(exp.split("_wfi")[1][:2])
        fac = float(re.search(r"dimmed T5 at p\d by ([0-9.]+)", open(f"{tdir}/inject/log_T5d_{k}_{exp}.txt").read()).group(1))
        b = fac * I.scaled("T5", sca)[1]; det = F.Detector(sca)
        out.append(f"{rl} F129 {synth(v['comb'], det, 'f129') / b[2]:.3f} F158 {synth(v['comb'], det, 'f158') / b[3]:.3f}")
    print(f"T5d p{k}: {'; '.join(out)}; red chi2 {R['scopes']['all']['red_chi2']:.2f}")

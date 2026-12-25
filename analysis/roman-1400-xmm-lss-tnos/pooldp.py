"""Detection chance of the five search strips pooled, with the noise of every exposure, for planting over the whole field at once.
usage: pooldp.py <all_exp.json> <strip dir> <out.json>"""
import glob
import json
import sys

import numpy as np

X = json.load(open(sys.argv[1])); s, P, N, sp = {}, 0, 0, []
for f in sorted(glob.glob(sys.argv[2] + "/dp*.json")):
    d = json.load(open(f)); e = json.load(open(f.replace("dp", "s").replace(".json", "_exp.json"))); s.update({q["file"]: v for q, v in zip(e, d["sig"])}); n = np.array(d["n"], float); P = P + np.nan_to_num(np.array(d["p"], float)) * n; N = N + n; sp.append(d["spos_times_sn"])
json.dump(dict(edge=d["edge"], p=(P / np.maximum(N, 1)).tolist(), sig=[s.get(q["file"]) for q in X], spos_times_sn=np.mean(sp, 0).tolist()), open(sys.argv[3], "w")); print("exposures with a noise value", sum(s.get(q["file"]) is not None for q in X), "of", len(X))

"""Distance from Roman at the mean time of the first detections, with the new orbits: the main page's distances and ranges are from Roman, those of this run from the Sun. usage: after5.py <ref> <arcs_178.json> <out.json>"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o
R = o.Ref(sys.argv[1]); res = {}
for r in json.load(open(sys.argv[2]))["objects"]: t = float(np.mean(r["t"][:r["n_old"]])); x, v = o.state(np.array(r["p"]), np.array(r["B"])); res[r["id"]] = round(float(np.linalg.norm(x[0] + v[0] * (t - o.T0) - R.roman([t])[0])), 3)
json.dump(res, open(sys.argv[3], "w"), indent=1); print(len(res))

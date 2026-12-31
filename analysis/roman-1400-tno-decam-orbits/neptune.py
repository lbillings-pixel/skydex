"""Note A31: how far the place of a resonance moves with the choice of Neptune's orbit: Neptune's barycentric semi-major axis from the JPL vectors of this run, lowest and highest over the years of the images.
usage: neptune.py <data dir> <results dir>   -> neptune_a.json"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import orbit as o
D, R = map(Path, sys.argv[1:3]); f = o.Ref(D / "ref").f["neptune"]; t = np.arange(56400., 61490., 10.); x, v = f(t), f.derivative()(t)
MU = o.K2 * (1 + 1 / 6023600 + 1 / 408523.71 + 1 / 328900.56 + 1 / 3098708 + 1 / 1047.3486 + 1 / 3497.898 + 1 / 22902.98 + 1 / 19412.24)
a = 1 / (2 / np.linalg.norm(x, axis=1) - (v ** 2).sum(1) / MU); r = dict(mjd=[t[0], t[-1]], lowest_au=float(a.min()), highest_au=float(a.max()))
(R / "neptune_a.json").write_text(json.dumps(r, indent=1) + "\n", "utf8", newline="\n"); print(r)

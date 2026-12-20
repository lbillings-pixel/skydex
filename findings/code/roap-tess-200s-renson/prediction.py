"""A3b: TIC 190600952 in sectors 109-111 only (never searched). usage: prediction.py <cut_dir> <out.json>"""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pixels  # noqa: E402
t = 190600952; ra, de, f, S = pixels.STARS[t]; pixels.STARS = {t: (ra, de, f, [109, 110, 111])}; pixels.measure(sys.argv[1], sys.argv[2])
for c in json.load(open(sys.argv[2]))[str(t)]["combined"]:
    print("prediction", c["f"], "p", "%.1e" % c["p"], "PASS" if c["p"] < 1e-3 else "FAIL")

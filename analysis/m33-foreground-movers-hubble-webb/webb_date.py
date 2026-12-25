"""Observation dates of the Webb F150W mosaic of the T star (tile o007), from its header. The motion fit uses the midpoint of the observation, 0.14 d earlier than MJD-AVG: less than 0.1 mas. usage: webb_date.py <data dir of the mosaics> <out.json>"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mos

h = mos.Mosaic(sys.argv[1], "o007", "f150w").hdr; o = {k: float(h[k]) for k in ("MJD-BEG", "MJD-AVG", "MJD-END")}; print(o); json.dump(dict(mosaic="jw09622-o007 F150W", **o), open(sys.argv[2], "w"), indent=1)

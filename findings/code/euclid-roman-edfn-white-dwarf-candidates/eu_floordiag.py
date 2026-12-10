"""Diagnostic for the blind-test miss (tile 273 selected 67 vs ~42 predicted): selection count on tile 273 with its own
galaxy PM floor vs tile 272's floor (rule otherwise identical). Usage: python -I eu_floordiag.py <cal273> <cal272>"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eu_std2 import load, calib, rule, targets
a, b = sys.argv[1], sys.argv[2]
F = load(a); k, fl, _ = calib(a, F); _, fl2, _ = calib(b, load(b))
for lab, f in (("own floor", fl), ("floor of the other tile", fl2)):
    s, _, _ = rule(F, k, f); T = targets(F)
    print(f"{lab}: {dict((int(i), round(v, 1)) for i, v in f.items())} -> selected {int((s & T).sum())}, of which VIS < 21: {int((s & T & (F.mvis < 21)).sum())}")
G = (F.plp < 0.02) & (F.rext > 0.5)
print("galaxies per VIS bin used for the floor:", {lo: int((G & (F.mvis >= lo) & (F.mvis < lo + 1)).sum()) for lo in range(18, 23)})

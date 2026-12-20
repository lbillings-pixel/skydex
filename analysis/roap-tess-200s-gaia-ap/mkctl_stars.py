"""Star list (pixels.py format) for the pixel-localisation controls (A5): the known roAp controls of gate 1 with the largest
expected amplitude, catalogue position from the QLP light-curve header, known frequency, the searched sectors.
usage: mkctl_stars.py <lc_dir> <controls.json> <controls_freq.json> <n> <out.json>"""
import json, sys
from pathlib import Path
from astropy.io import fits
lc, C, P = sys.argv[1], json.load(open(sys.argv[2])), json.load(open(sys.argv[3])); out = {}
for t in sorted(C, key=lambda k: -P[k][1])[:int(sys.argv[4])]:
    s = C[t][0]; h = fits.getheader(Path(lc) / f"hlsp_qlp_tess_ffi_s{s:04d}-{int(t):016d}_tess_v01_llc.fits", 0)
    out[t] = [float(h["RA_OBJ"]), float(h["DEC_OBJ"]), [round(P[t][0], 2)], C[t]]; print(t, out[t], "expected ppm", P[t][1])
json.dump(out, open(sys.argv[5], "w"))

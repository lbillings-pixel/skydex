"""Positive controls: roAp stars with a TESS pulsation frequency in the tables of Holdsworth et al. 2021, their published strongest
frequency (1/d) and amplitude (ppm), positions from the TESS target lists, sectors 56+ from TESScut.
usage: controls.py <loop/tools> <holdsworth2021.txt> <target_list_dir> <out_dir>"""
import json, re, sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import fetch  # noqa: E402
lines = [l.strip() for l in Path(sys.argv[2]).read_text("utf8").split("\n")]
a = next(i for i, l in enumerate(lines) if l.startswith("Table 1:")); b = next(i for i, l in enumerate(lines) if l.startswith("4.1.1") and i > a)
freq = {}; tic = None
for k in range(a, b):
    l = lines[k]
    if re.fullmatch(r"\d{6,10}", l) and tic != int(l) and "/" not in l and re.fullmatch(r"[\d.]+|[\d-]+.*", lines[k + 2] or "x"):
        tic = int(l); freq.setdefault(tic, [])
    m = re.fullmatch(r"([\d.]+)\\pm [\d.]+", l); n = re.fullmatch(r"([\d.]+)\\pm [\d.]+", lines[k + 1])
    if tic and m and n and 0.6 < float(m[1]) < 5 and float(n[1]) < 5 and len(m[1]) > len(n[1]):
        freq[tic].append((float(m[1]) * 86.4, float(n[1]) * 921.0))
freq = {t: max(v, key=lambda q: q[1]) for t, v in freq.items() if v}; pos = {}
for p in sorted(Path(sys.argv[3]).glob("*.csv")):
    for l in p.read_text().splitlines():
        c = l.split(",")
        if c[0].isdigit() and int(c[0]) in freq:
            pos[int(c[0])] = (float(c[4]), float(c[5]))
out = {}
for t, (ra, de) in pos.items():
    r = json.loads(fetch.get(f"https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={ra:.5f}&dec={de:.5f}&radius=0", timeout=60))
    out[str(t)] = sorted({int(v["sector"]) for v in r["results"] if int(v["sector"]) >= 56})
json.dump(out, open(Path(sys.argv[4]) / "controls.json", "w")); json.dump({str(t): v for t, v in freq.items()}, open(Path(sys.argv[4]) / "controls_freq.json", "w"))
print("controls with a frequency", len(freq), "with position", len(pos), "with sectors", sum(map(bool, out.values())), "files", sum(map(len, out.values())))
for t, v in freq.items():
    print(t, "%.3f /d %.0f ppm" % v, out.get(str(t)))

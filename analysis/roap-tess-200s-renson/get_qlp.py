"""Download the 200-s QLP light curves of a star list (no flux is read here).
usage: get_qlp.py <loop/tools> <targets.json|controls.json> <out_dir>"""
import json, sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import fetch  # noqa: E402
d = json.load(open(sys.argv[2])); out = Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)
L = [(int(k), v) for k, v in d.items()] if isinstance(d, dict) else [(t["tic"], t["sectors"]) for t in sorted(d, key=lambda t: not t["cool"])]
jobs = [(t, s) for t, v in L for s in v]; bad = []
for i, (t, s) in enumerate(jobs):
    z = f"{t:016d}"; n = f"hlsp_qlp_tess_ffi_s{s:04d}-{z}_tess_v01_llc.fits"; p = out / n
    if not p.exists():
        try:
            fetch.download(f"https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/qlp/s{s:04d}/{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:]}/{n}", p)
        except Exception as e:
            bad.append((t, s, repr(e)[:200]))
            if "403" in repr(e) or len(bad) > 100:
                print("STOP", bad[-1], flush=True); break
    if i % 100 == 0:
        print(i, "of", len(jobs), "failed", len(bad), flush=True)
json.dump(bad, open(out.parent / (Path(sys.argv[2]).stem + "_failed.json"), "w")); print("DONE", len(jobs), "failed", len(bad))

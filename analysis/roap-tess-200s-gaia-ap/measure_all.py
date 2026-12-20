"""pixels.py measure, one process per star. usage: measure_all.py <stars.json> <cut_dir> <out.json> [workers]"""
import json, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
S = json.load(open(sys.argv[1])); me = Path(__file__).resolve().parent / "pixels.py"
with tempfile.TemporaryDirectory() as tmp:
    def one(k):
        a, b = Path(tmp) / f"{k}.json", Path(tmp) / f"{k}_out.json"; a.write_text(json.dumps({k: S[k]}))
        r = subprocess.run([sys.executable, "-I", str(me), "measure", str(a), sys.argv[2], str(b)], capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError(k + r.stderr[-800:])
        return r.stdout, json.loads(b.read_text())
    with ThreadPoolExecutor(int(sys.argv[4]) if len(sys.argv) > 4 else 10) as ex:
        R = list(ex.map(one, S))
out = {}
for s, d in R:
    print(s, end=""); out.update(d)
json.dump(out, open(sys.argv[3], "w"), indent=0)

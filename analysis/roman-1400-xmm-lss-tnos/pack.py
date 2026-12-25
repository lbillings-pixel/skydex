"""Collect the attachments and write the entry. usage: pack.py <run data dir> <analysis dir> <review dir> <final 0|1> <pass 73 complete at MAST 0|1>"""
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

D, A, V, final = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4] == "1"; whole = sys.argv[5] == "1"; E = D / "export"; T = V / "attachments"; shutil.rmtree(T, ignore_errors=True); T.mkdir(parents=True); (V / "assets").mkdir(exist_ok=True)
X = {e["file"] for e in json.load(open(D / "all" / "all_exp.json"))}; I = [r for r in json.load(open(D / "inv_1400b.json")) if r["pass"] in (61, 62, 72) and r["detector"]]; f = [r["fileSetName"] for r in I if r["optical_element"] == "F106"]; o = [r["fileSetName"] for r in I if r["optical_element"] != "F106"]
n73, n72 = (len(list((D / "held").glob(f"r0140001{p}*.parquet"))) for p in ("073", "072"))
if not final: n72, n73 = map(int, re.search(r"one interim run now \((\d+) F106 catalogues of pass 72, (\d+) of pass 73\)", (A / "docs" / "prereg.md").read_text("utf8")).groups())  # what the interim run had, not what has arrived since
json.dump(dict(f106_listed=len(f), f106_linked=sum(q in X for q in f), others_missing=sum(q not in X for q in o), pass73_used=n73, f106_heldout=n72, final=final, pass73_complete=whole), open(E / "status.json", "w"))
shutil.copy(D / "export_example.json", E / "example.json"); shutil.copy(D / "img" / "key.json", E / "review_key1.json"); shutil.copy(D / "img" / "key2.json", E / "review_key2.json"); shutil.copy(D / "img" / "round1.txt", E / "review_round1.txt"); shutil.copy(D / "img" / "round2.txt", E / "review_round2.txt")
for n in ("objects.csv", "detections.csv", "planted.csv", "asteroids.csv", "controls.csv", "known.csv", "nearby.csv", "missed.csv", "forced.csv", "area.txt", "asteroid_counts.txt", "status.json", "interim.json", "example.json", "review_key1.json", "review_key2.json", "review_round1.txt", "review_round2.txt"): shutil.copy(E / n, T / n)
for n in ("template.md", "prior.json", "verify.py", "make_page.py"): shutil.copy(A / "page" / n, T / n)
for n in ("prereg.md", "image_review.md"): shutil.copy(A / "docs" / n, T / n)
from PIL import Image  # noqa: E402
Image.open(D / "export_fig.png").convert("RGB").save(V / "assets" / "figure.webp", quality=88)
subprocess.run([sys.executable, "-I", str(A / "page" / "make_page.py"), str(E), str(A / "page"), str(V / "entry.md")], check=True)
sys.exit(subprocess.run([sys.executable, "-I", str(T / "verify.py"), str(T), str(V / "entry.md")]).returncode)

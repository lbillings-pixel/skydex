"""Collect attachments from the public copy of the branch and write the entry. usage: pack.py <run dir> <repo> <public map json> <review dir>"""
import json, shutil, subprocess, sys
from pathlib import Path
R, repo, V = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[4]); M = json.load(open(sys.argv[3])); m = M["map"]; tip = M["pub_tip"]; p = "analysis/roman-1400-t-dwarfs-proper-motion"; T = V / "attachments"; shutil.rmtree(V, ignore_errors=True); T.mkdir(parents=True); (V / "assets").mkdir()
g = lambda *a: subprocess.run(["git", "-C", repo, *a], capture_output=True, check=True).stdout
for f in ("RULES2.json", *("docs/" + x for x in "sigma2.json eval.json leak.json tiles.json forecast.json epochs.json controls.json gate1.json img_key.json img_key2.json judge.txt judge2.txt prereg_motion.md prereg_colour.md prereg_images.md leak_notes.md candidates.csv photometry.json prereg_rescue.md photoz.csv rescue.json rescue_count.json extra.csv img_key3.json judge3.txt".split()), *("page/" + x for x in ("template.md", "verify.py", "make_page.py"))): (T / Path(f).name).write_bytes(g("show", f"{tip}:{p}/{f}"))
subj = {l.split("\t")[1]: l.split("\t")[0] for l in g("log", "--format=%H%x09%s", tip, "-60").decode().splitlines()}
h = lambda s: next(v for k, v in subj.items() if s in k)[:12]
json.dump(dict(h_motion=h("pre-registration of the motion test"), h_a2=h("amendment A2 to the motion test"), h_eval=h("evaluation run of the motion test"), h_colour=h("pre-registration part 2"), h_select=h("selection script and blind image check rules"), h_a8=h("amendment A8, one extra pass"), h_a8b=h("before the extra pass"), pub_tip=tip), open(T / "status.json", "w"), indent=1)
from PIL import Image
Image.open(R / "data" / "export" / "figure.png").convert("RGB").save(V / "assets" / "figure.webp", quality=88)
subprocess.run([sys.executable, "-I", str(T / "make_page.py"), str(T), str(V / "entry.md")], check=True); rc = subprocess.run([sys.executable, "-I", str(T / "verify.py"), str(T), str(V / "entry.md")]).returncode; shutil.rmtree(T / "__pycache__", ignore_errors=True); sys.exit(rc)

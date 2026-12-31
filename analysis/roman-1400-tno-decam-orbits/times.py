"""Note A29: when our 2025 paths were committed, and when the first page with a DECam orbit of one of these objects appeared, both read from git.
usage: times.py <clone of the repository> <results dir> <our commit> <their commit>   -> times.json"""
import json, subprocess, sys
from datetime import datetime, timezone
from pathlib import Path
repo, R, ours, theirs = sys.argv[1], Path(sys.argv[2]), sys.argv[3], sys.argv[4]
def show(c):
    t, s = subprocess.run(["git", "-C", repo, "show", "-s", "--format=%ct%x09%s", c], capture_output=True, check=True).stdout.decode("utf8").strip().split("\t"); return dict(commit=c, utc=datetime.fromtimestamp(int(t), timezone.utc).strftime("%Y-%m-%d %H:%M"), subject=s)
r = dict(our_paths_2025=show(ours), first_page=show(theirs)); assert r["our_paths_2025"]["utc"] < r["first_page"]["utc"]
(R / "times.json").write_text(json.dumps(r, indent=1) + "\n", "utf8", newline="\n"); print(json.dumps(r, indent=1))

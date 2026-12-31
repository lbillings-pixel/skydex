"""Dates (UTC, as the server gave them) and checksums of the Minor Planet Center files that known.py and known_own.py read, so that the page takes them from the files. Refuses files other than those compared.
usage: mpcfiles.py <results dir> <directory of the files>   -> mpc_files.json"""
import hashlib, json, sys
from datetime import datetime, timezone
from pathlib import Path
R, D = map(Path, sys.argv[1:3]); used = json.load(open(R / "known_objects.json"))["sha256"]; r = {}
for n in used:
    h = hashlib.sha256()
    with open(D / n, "rb") as f:
        while b := f.read(1 << 22): h.update(b)
    assert h.hexdigest() == used[n], f"{n} is not the file that known.py compared"
    r[n] = dict(utc=datetime.fromtimestamp((D / n).stat().st_mtime, timezone.utc).strftime("%Y-%m-%d %H:%M"), sha256=used[n])
(R / "mpc_files.json").write_text(json.dumps(r, indent=1) + "\n", "utf8", newline="\n"); print({n: z["utc"] for n, z in r.items()})

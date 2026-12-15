"""Download URL -> path through fetch.py; refuse non-FITS bodies (fetch.download can cache error bodies)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(sys.argv[3]).resolve()))
import fetch  # noqa: E402
url, dest = sys.argv[1], Path(sys.argv[2])
p = fetch.download(url, dest)
head = p.read_bytes()[:30]
if dest.suffix == ".fits" and not head.startswith(b"SIMPLE"):
    p.unlink()
    raise SystemExit(f"not FITS (deleted): {url} -> {head!r}")
print(p, p.stat().st_size)

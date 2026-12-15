"""Fetch one URL through the loop's polite fetcher and save the raw reply (probe of archive access)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(sys.argv[3]).resolve()))
import fetch  # noqa: E402

url, out = sys.argv[1], Path(sys.argv[2])
out.parent.mkdir(parents=True, exist_ok=True)
try:
    b = fetch.get(url)
    out.write_bytes(b)
    print(len(b), "bytes ->", out)
except Exception as e:  # report, never hide
    print("FAILED", type(e).__name__, e)

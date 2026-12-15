"""Fetch 2MASS PSC (II/246/out, CfA VizieR mirror, asu-tsv) in 0.5 x 0.5 deg tiles covering every cell of a program,
for the A4 absolute check. Cell centres come from s_region in the catalogue index. A reply is accepted only if it
echoes the request (#INFO request=) and names II/246; otherwise that tile is "not checked". Resumable.

Usage: python -I tmass_tiles.py <loop tools dir> <cats dir>/<pid> <out dir>
"""
import json
import sys
import urllib.parse
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import fetch  # noqa: E402

TILE = 0.5


def centre(s_region):
    v = [float(x) for x in s_region.split()[2:]]
    ra, dec = v[0::2], v[1::2]
    return sum(ra) / len(ra), sum(dec) / len(dec)


def main():
    cdir, out = Path(sys.argv[2]), Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    cells = {}
    for line in (cdir / "index.jsonl").read_text().splitlines():
        r = json.loads(line)
        if r.get("wcsinfo.s_region") and r["cell"] not in cells:
            cells[r["cell"]] = centre(r["wcsinfo.s_region"])
    tiles = sorted({(round(ra / TILE) * TILE, round(dec / TILE) * TILE) for ra, dec in cells.values()})
    (out / "cell_centres.json").write_text(json.dumps(cells, indent=0))
    status = {}
    for ra, dec in tiles:
        name = f"tmass_{ra:07.2f}_{dec:+06.2f}.tsv"
        f = out / name
        if not f.exists():
            q = {"-source": "II/246/out", "-c": f"{ra:.4f} {dec:+.4f}", "-c.bm": f"{TILE * 60 + 4:.0f}x{TILE * 60 + 4:.0f}",
                 "-out.max": "unlimited", "-out": "RAJ2000 DEJ2000 Jmag e_Jmag Hmag e_Hmag Kmag e_Kmag Qflg Cflg",
                 "-oc.form": "d"}
            url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(q)
            try:
                f.write_bytes(fetch.get(url, timeout=300))
                f.with_suffix(".url.txt").write_text(url)
            except Exception as e:
                status[name] = f"not checked: {type(e).__name__}: {e}"
                continue
        txt = f.read_text(encoding="utf-8", errors="replace")
        status[name] = "ok" if ("#INFO\trequest=" in txt and "II/246" in txt) else "not checked: no echo"
    (out / "tiles_status.json").write_text(json.dumps(status, indent=1))
    print(len(cells), "cells;", len(tiles), "tiles;", sum(v == "ok" for v in status.values()), "ok")


if __name__ == "__main__":
    main()

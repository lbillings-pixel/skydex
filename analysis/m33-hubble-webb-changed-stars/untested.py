"""How many sample stars with F150W data were not tested in any field (added after the first final review; no cut changed). usage: untested.py <phatter_bright.csv> <proc dir> <out.json>"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import mos  # noqa: E402
D, H, G = mos.stars(sys.argv[1]); T = mos.tiles(sys.argv[2], D, H); data = {t: H & np.isfinite(T[t, "f150w", "raw"]) for t in mos.TILES}; test = {t: H & np.isfinite(T[t, "f150w"]) for t in mos.TILES}; a, b = mos.TILES
any_, ok = data[a] | data[b], test[a] | test[b]; miss = [data[t] & ~test[t] for t in mos.TILES]
out = dict(with_data=int(any_.sum()), tested=int(ok.sum()), untested=int((any_ & ~ok).sum()), entries_not_tested={t: int(m.sum()) for t, m in zip(mos.TILES, miss)}, of_these_tested_in_the_other_field=int(((miss[0] | miss[1]) & ok).sum()), not_tested_in_both_fields=int((miss[0] & miss[1]).sum()))
json.dump(out, open(sys.argv[3], "w"), indent=1); print(out)

"""Planted objects after both seasons (A9), per target and brightness: recovered = kept orbit within 2 arcsec of the planted one in every exposure; wrong = kept, but another orbit; ambiguous = passes, none kept.
Under both limits, and with the safeguard of A19 (the kept peak's 2025 score is at or above the target's own T25; checked after the peak is kept, so it only removes links).
usage: planted24.py <results dir> [output json]"""
import json, sys
from pathlib import Path
R = Path(sys.argv[1]); ids = json.load(open(R / "R1400-D014_limits.json"))["ids"]; out, tot, miss = [], {}, []
for i in ids:
    T25 = json.load(open(R / f"{i}_null25.json"))["T25"]
    for m in ("0.0", "0.5"):
        f = R / f"{i}_judge24_dm{m}.json"
        if not f.exists(): miss.append(f"{i} {m}"); continue
        P = {r["k"]: r for r in json.load(open(R / f"{i}_plant24_dm{m}.json"))["res"]}; J = json.load(open(f)); row = dict(id=i, dm=float(m), planted=len(J["res"]), T25=round(T25, 2), T24=J["T24"])
        for y in ("shifts15", "A17"):
            c = dict(recovered=0, wrong=0, ambiguous=0, recovered_a19=0, wrong_a19=0)
            for r in J["res"]:
                if r["kept"][y] is None: c["ambiguous"] += bool(r["passed"][y]); continue
                w = "recovered" if max(r["off"][y]) <= 2 else "wrong"; c[w] += 1; c[w + "_a19"] += P[r["k"]]["peaks"][r["kept"][y]]["score"] >= T25
            row[y] = c
            for k, v in c.items(): tot.setdefault(y, {}).setdefault(k, 0); tot[y][k] += int(v)
        out.append(row); print(i, m, "planted", row["planted"], "|", " | ".join(f"{y}: " + " ".join(f"{k} {int(v)}" for k, v in row[y].items()) for y in ("shifts15", "A17")))
print("sets", len(out), "planted", sum(r["planted"] for r in out), "missing", len(miss), tot)
if len(sys.argv) > 2: Path(sys.argv[2]).write_text(json.dumps(dict(sets=out, total=tot, missing=miss), indent=0) + "\n", newline="\n")

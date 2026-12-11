"""Known-object summary for the final candidates, re-derived from the RAW VizieR responses (steelman, 2026-12-11):
a response carrying '#INFO Error=' (database unreachable) is a FAILED query, not a non-match (pf_known.py logged 9 such
responses as 'none' before its fix). So is a BARE response, one that does not echo the query position ('#INFO -c=...'):
the mirror also sent those during the outage, for queries it never ran (none of the answered responses here was bare).
Later reruns (raw dirs given later on the command line) replace failed ones; an answered one is never replaced by a failure.
With PF_FAILED_OUT=<csv> set, the failed (or not run) candidates' name,ra,dec are written there, for a rerun.
For every table with a row within 2", prints the table title and the row, and for rows with a position, the Roman
sources (pf/sources.parquet, merged catalogue magnitudes) within 4" of that position.
Usage: python -I pf_known_hits.py pf/candidates_final.csv pf/sources.parquet pf/known_raw [pf/known_raw2 ...]"""
import os, re, sys
import numpy as np, pandas as pd
C = pd.read_csv(sys.argv[1]); S = pd.read_parquet(sys.argv[2], columns=["ra", "dec", "m_f087", "m_f106", "m_f129", "m_f158", "m_f184", "r50_158"])
raws = sys.argv[3:]


def parse(txt):
    if re.search(r"^#INFO\s+Error=", txt, re.M) or txt.startswith("ERROR") or not re.search(r"^#INFO\s+-c=", txt, re.M):
        return None
    out, name, title, hdr = {}, None, "", None
    for l in txt.splitlines():
        if l.startswith("#Name:"):
            name, hdr = l.split(":", 1)[1].strip(), None
        elif l.startswith("#Title:") and name:
            title = l.split(":", 1)[1].strip()
        elif name and l and not l.startswith("#"):
            if hdr is None:
                hdr = l.split("\t")
            elif l[0].isdigit():
                row = dict(zip(hdr, l.split("\t")))
                if float(row.get("_r", "99") or 99) <= 2.0:
                    out.setdefault(name, (title, hdr, []))[2].append(row)
    return out


status = {}
for d in raws:
    for n in C.name:
        f = os.path.join(d, f"vizier_{n}.tsv")
        if os.path.exists(f):
            p = parse(open(f, encoding="utf-8").read())
            if p is not None or n not in status:
                status[n] = (d, p)
ans = [n for n in C.name if n in status and status[n][1] is not None]
fail = [n for n in C.name if n in status and status[n][1] is None]
miss = [n for n in C.name if n not in status]
print(f"VizieR all-catalogue cone (2\", CfA mirror) over the {len(C)} final candidates: answered {len(ans)}, failed {len(fail)}"
      f"{' (' + ', '.join(fail) + ')' if fail else ''}, not run {len(miss)}")
if os.environ.get("PF_FAILED_OUT"):
    C[C.name.isin(fail + miss)][["name", "ra", "dec"]].to_csv(os.environ["PF_FAILED_OUT"], index=False)
allt = {}
for n in ans:
    for t in status[n][1]:
        allt.setdefault(t, []).append(n)
for t, ns in sorted(allt.items(), key=lambda kv: -len(kv[1])):
    print(f"  {t}: {len(ns)} of {len(ans)} answered positions")
for t, ns in sorted(allt.items(), key=lambda kv: -len(kv[1])):
    if len(ns) == len(ans):
        print(f"\n{t} [{status[ns[0]][1][t][0]}]: returned at every answered position (a position look-up, not a source)")
        continue
    for n in ns:
        title, hdr, rows = status[n][1][t]
        c = C[C.name == n].iloc[0]
        print(f"\n{t} [{title}] at {n} (tier {c.tier}, F129 {c.m_f129:.2f}):")
        for row in rows:
            print("   " + "; ".join(f"{k}={v.strip()}" for k, v in row.items() if v.strip()))
            rk = next((k for k in ("RAJ2000", "RA_ICRS") if k in row and row[k].strip()), None)  # source positions only
            dk = {"RAJ2000": "DEJ2000", "RA_ICRS": "DE_ICRS"}.get(rk)
            if rk and row.get(dk, "").strip():
                ra, de = float(row[rk]), float(row[dk])
                sep = np.hypot((S.ra - ra) * np.cos(np.radians(de)), S.dec - de) * 3600
                near = S[sep < 4].assign(sep=sep[sep < 4]).sort_values("sep")
                print(f"   Roman sources within 4\" of this row's position ({len(near)}); brightest F087 {near.m_f087.min():.2f}, "
                      f"brightest F158 {near.m_f158.min():.2f}:")
                print("   " + near.round(2).to_string(index=False).replace("\n", "\n   "))
print(f"\n# raw replies from: {' '.join(raws)}")

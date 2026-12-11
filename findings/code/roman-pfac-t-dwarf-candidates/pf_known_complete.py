"""Were the answered VizieR all-catalogue replies complete? (steelman, 2026-12-11)
A reply has no end marker, and during the outage the stream sometimes died partway (IncompleteRead). A reply cut off
cleanly would list only a PREFIX of the catalogues that cover the position. Test: order all catalogue resources by
their mean relative position across the answered replies; for each reply, count the near-universal resources (present
in >= 90% of answered replies) that come after the reply's last resource but are missing from it. A truncated reply
misses such resources; a reply that differs only in coverage does not.
Usage: python -I pf_known_complete.py <rawdir> [<rawdir> ...]   (answered = echoes the query position, no error)"""
import glob, os, re, sys
R = {}
for d in sys.argv[1:]:
    for f in sorted(glob.glob(os.path.join(d, "vizier_*.tsv"))):
        t = open(f, encoding="utf-8", errors="replace").read()
        if t.startswith("ERROR") or re.search(r"^#INFO\s+Error=", t, re.M) or not re.search(r"^#INFO\s+-c=", t, re.M):
            continue
        R[os.path.basename(f)[7:-4]] = re.findall(r"^#RESOURCE=(\S+)", t, re.M)
rank = {}
for v in R.values():
    for i, x in enumerate(v):
        rank.setdefault(x, []).append(i / max(1, len(v) - 1))
order = sorted(rank, key=lambda x: sum(rank[x]) / len(rank[x]))
pos = {x: i for i, x in enumerate(order)}
common = {x for x in order if len(rank[x]) >= 0.9 * len(R)}
print(f"answered replies: {len(R)}; distinct catalogue resources: {len(order)}; near-universal (>= 90% of replies): {len(common)}, "
      f"the last of them at rank {max(pos[x] for x in common)} of {len(order) - 1} (a cut before that rank would show)")
bad = 0
for n, v in sorted(R.items(), key=lambda kv: len(kv[1])):
    last = pos[v[-1]]
    tail_missing = sorted(x for x in common - set(v) if pos[x] > last)
    bad += bool(tail_missing)
    print(f"  {n}: {len(v)} resources; last at rank {last} of {len(order) - 1}; near-universal resources missing after it: "
          f"{len(tail_missing)}" + (f" ({', '.join(tail_missing[:5])})" if tail_missing else ""))
print(f"SUMMARY: replies that look cut off: {bad} of {len(R)}")

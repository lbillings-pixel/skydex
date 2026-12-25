"""Score a blind review. usage: score.py <verdicts.txt: 'VERDICT n n ...' per line> <key.json>"""
import json
import sys
from collections import Counter

K = json.load(open(sys.argv[2])); V = {n: l.split()[0] for l in open(sys.argv[1]) if l.strip() for n in l.split()[1:]}
assert set(V) == set(K), "cases missing or unknown"
print(dict(Counter((K[n]["kind"], V[n]) for n in K)))

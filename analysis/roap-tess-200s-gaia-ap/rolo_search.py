"""Search the full text of Rolo et al. (2026, arXiv 2604.19255) for the seven stars, their frequencies and any list of targets (after final review r3).
Text extracted from the arXiv PDF with pypdf; PDF line breaks can split identifiers, so whitespace is removed before matching as well.
Also records their sample sentence and the arXiv ids of every roAp paper whose full text the prior-claim check read (ax_<id>.txt in the same folder).
usage: rolo_search.py <ax_2604.19255.txt> <out.json>"""
import json, re, sys
from pathlib import Path
T = open(sys.argv[1], encoding="utf8").read(); Z = re.sub(r"\s+", "", T)
SAMPLE = re.sub(r"(\w)- (\w)", r"\1\2", " ".join(re.search(r"We cross-matched the.{0,400}?200-s cadence\.", T, re.S).group(0).split())).replace("the\u223c", "the ~")  # undo PDF hyphenation
READ = sorted(p.stem[3:] for p in Path(sys.argv[1]).parent.glob("ax_*.txt"))
STARS = {"82682307": ["TYC 1881-72-1", "1881-72-1"], "363650701": ["TYC 9274-1775-1", "9274-1775"], "458559912": ["HD 303227", "303227"], "440034683": ["TYC 3247-784-1", "3247-784"],
         "372047247": ["BD+35 4696", "+35 4696", "+354696"], "290403072": ["CD-73 1592", "-73 1592", "-731592"], "386748723": ["HD 65240", "65240"]}
FREQ = ["117.4", "132.3", "167.3", "84.9", "158.7", "103.6", "105.4", "100.8", "163.5"]
out = dict(chars=len(T), sample_sentence=SAMPLE, full_texts_read=READ, stars={}, freqs={}, n_tic_numbers=len(set(re.findall(r"TIC\s*(\d{5,10})", T))), tic_numbers=sorted(set(re.findall(r"TIC\s*(\d{5,10})", T)), key=int),
           availability=[" ".join(T[max(0, m.start() - 150):m.end() + 150].split()) for m in re.finditer(r"(?i)available|CDS|zenodo|github|online|supplementary|appendix", T)][:12])
for t, al in STARS.items():
    out["stars"][t] = {a: (a in T) or (a.replace(" ", "") in Z) for a in [t] + al}
for f in FREQ:
    out["freqs"][f] = [" ".join(T[max(0, m.start() - 80):m.end() + 80].split()) for m in re.finditer(re.escape(f), T)][:5]
print("chars", out["chars"], "distinct TIC numbers", out["n_tic_numbers"], out["tic_numbers"])
for t, v in out["stars"].items():
    print(t, "FOUND" if any(v.values()) else "absent", v)
for f, v in out["freqs"].items():
    print("freq", f, len(v), v[:2])
for a in out["availability"]:
    print("--", a[:300])
json.dump(out, open(sys.argv[2], "w"), indent=0)

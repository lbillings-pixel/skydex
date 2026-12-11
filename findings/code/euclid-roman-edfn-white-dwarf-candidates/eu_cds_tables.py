"""Per-candidate rows from the VizieR dumps written by eu_cds.py (cds_raw/viz_NN.tsv, NN = row of blue_movers.csv):
Cosmic DAWN stellar-mass-function sample flags (J/A+A/708/A104/totsamp: tot = in the galaxy sample), Euclid SED-fit
redshift (J/A+A/712/A182/catalog), Pan-STARRS point-source score (II/381/hlsp_ps1_tm), Legacy Surveys DR8 type
(VII/292/north). Nearest row within 2". Candidates numbered as in the entry (by VIS magnitude).

Usage: python -I eu_cds_tables.py eu/entry_out/blue_movers.csv eu/entry_out/cds_raw
"""
import sys, os
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
B = pd.read_csv(sys.argv[1])
num = B.mvis.rank(method="first").astype(int)
T = {"J/A+A/708/A104/totsamp": ("DAWN_tot", "tot"), "J/A+A/712/A182/catalog": ("A182_zbest", "zbest"),
     "II/381/hlsp_ps1_tm": ("PS1_psScore", "psScore"), "VII/292/north": ("LS8_type", "type")}


def blocks(path):
    cur = []
    for l in open(path, encoding="utf-8"):
        if l.startswith("#RESOURCE") or l.startswith("#Table"):
            if cur:
                yield cur
            cur = [l]
        else:
            cur.append(l)
    if cur:
        yield cur


out = []
for i, r in B.iterrows():
    rec = {"n": num[i], "ra": round(r.ra, 6), "dec": round(r.dec, 6), "vis": round(r.mvis, 2)}
    for b in blocks(os.path.join(sys.argv[2], f"viz_{i + 1:02d}.tsv")):
        name = next((l.split(":", 1)[1].strip() for l in b if l.startswith("#Name:")), "")
        if name not in T:
            continue
        hdr, rows = None, []
        for l in b:
            if l.startswith("#") or not l.strip():
                continue
            if hdr is None:
                hdr = l.rstrip("\n").split("\t")
                continue
            if l[0].isdigit():
                rows.append(dict(zip(hdr, l.rstrip("\n").split("\t"))))
        rows = [x for x in rows if float(x["_r"]) <= 2.0]
        if rows:
            x = min(rows, key=lambda x: float(x["_r"]))
            col, key = T[name]
            v = x[key].strip()
            rec[col] = f"{float(v):.2f}" if key in ("zbest", "psScore") else v
            rec[col + "_r"] = float(x["_r"])
    out.append(rec)
D = pd.DataFrame(out).sort_values("n")
print(D.to_string(index=False))
print(f"\nin the Cosmic DAWN galaxy sample (tot True): {int((D.DAWN_tot == 'True').sum())} of {len(D)}: "
      f"#{', #'.join(str(v) for v in D[D.DAWN_tot == 'True'].n)}")
print(f"in the DAWN table but tot False: #{', #'.join(str(v) for v in D[D.DAWN_tot == 'False'].n)}")
print(f"with a Euclid SED fit (J/A+A/712/A182): {int(D.A182_zbest.notna().sum())}")

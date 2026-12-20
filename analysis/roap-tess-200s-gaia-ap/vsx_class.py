"""VSX type and Gaia DR3 variability class of a star, read literally from a saved VizieR TSV reply (B/vsx/vsx and I/358/vclassre rows).
usage: vsx_class.py <tic> <v_a_<tic>.tsv> <out.json>"""
import json, sys
t, src, outp = sys.argv[1:4]; r = {}
for ln in open(src, encoding="utf8"):
    f = [x.strip() for x in ln.rstrip("\n").split("\t")]
    if len(f) > 7 and f[3].startswith("Gaia DR3 ") and "vsx_type" not in r:
        r.update(vsx_name=f[3], vsx_type=f[7])
    if len(f) > 5 and f[4].startswith("nTransits") and "dr3_class" not in r:
        r.update(dr3_source=f[2], dr3_class=f[5])
print(t, r); json.dump({t: r}, open(outp, "w"), indent=0)

"""List the blue movers used in the parallax stack: selected targets (std_char.csv of each tile) with VIS-J < 0.5 and
21 <= VIS < 25.5. Writes ra,dec,tile,VIS,VIS-J,PM to <out.csv>. Usage: python -I eu_blue.py <out.csv> <caldir> [...]"""
import sys, os, pandas as pd
rows = []
for cd in sys.argv[2:]:
    S = pd.read_csv(os.path.join(cd, "std_char.csv"))
    b = S[(S.vis_j < 0.5) & (S.mvis >= 21) & (S.mvis < 25.5)].assign(tile=cd)
    rows.append(b[["ra", "dec", "tile", "mvis", "vis_j", "p5", "g_source_id"]])
B = pd.concat(rows); B.to_csv(sys.argv[1], index=False)
print(f"blue movers: {len(B)}; with a Gaia source within 1\": {B.g_source_id.notna().sum()}"); print(B.round(5).to_string(index=False))

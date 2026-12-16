"""Cross-match the public Ghavami (2026) DR4 red-dwarf orbital-signal table (36 signals not in the DR4 tables,
GitHub Armanghavami/Gaia-DR4-red-dwarf-orbital-candidates, tables/gaia_dr4_orbital_candidates_v32.csv; Zenodo
10.5281/zenodo.25138179) and its secondary-signal table with the searched sample. Writes lit/ghavami_xmatch.csv."""
import io, urllib.request
import pandas as pd
U = "https://raw.githubusercontent.com/Armanghavami/Gaia-DR4-red-dwarf-orbital-candidates/main/tables/"
def get(f):
    r = urllib.request.urlopen(urllib.request.Request(U + f, headers={"User-Agent": "skydex-analysis"}), timeout=60)
    return pd.read_csv(io.BytesIO(r.read()))
g, s = get("gaia_dr4_orbital_candidates_v32.csv"), get("secondary_signals_v32.csv")
L = pd.read_csv("out/limits_summary_b.csv", dtype={"source_id": "int64"})
c = pd.read_csv("out/candidates_b.csv", dtype={"source_id": "int64"})
full = set(c[c.vet_scaled & c.cls.isin(["clean", "unconstrained_fit"])].source_id)
rows = []
for tab, d in (("orbital_candidates", g), ("secondary_signals", s)):
    for r in d.itertuples():
        sid = int(r.gaia_dr4_source_id)
        if sid in set(L.source_id):
            rows.append(dict(table=tab, source_id=sid, name=L.set_index("source_id").name[sid],
                             their_P_d=getattr(r, "period_d", getattr(r, "primary_period_d", None)),
                             their_label=getattr(r, "known_planet", ""), in_full_check=sid in full))
o = pd.DataFrame(rows, columns=["table", "source_id", "name", "their_P_d", "their_label", "in_full_check"])
o.to_csv("lit/ghavami_xmatch.csv", index=False)
print(len(g), "orbital signals,", len(s), "secondary;", len(o), "in sample;", int(o.in_full_check.sum()), "among the 17")
print(o.to_string())

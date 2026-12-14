"""Exact Gaia source IDs for the movers' catalogue (correction of 2026-12-14).

The tile tables carry Gaia source_id through pandas columns that hold missing values, i.e. as 64-bit floats, which cannot
represent a 19-digit ID: about half of the IDs written to catalog.csv were off by 128. exact_ids() replaces every ID by the
one in the Gaia cone file that (a) lies within 512 of the rounded value and (b) has the same proper motion to 0.001 mas/yr
where the catalogue row carries one. IDs are read and written as strings. Used by eu_entry.py and eu_entry_correct.py."""
import glob
import pandas as pd


def _fix(ids, pmra, cone, what):
    cone = cone.assign(_i=[int(s) for s in cone.source_id])
    out, changed = [], 0
    for s, pm in zip(ids, pmra):
        if not isinstance(s, str) or s == "":
            out.append(""); continue
        c = cone[(cone._i - int(s)).abs() <= 512]
        if pd.notna(pm):
            c = c[(c.pmra.astype(float) - float(pm)).abs() < 0.00051]
        assert len(c) == 1, f"{what} {s}: {len(c)} cone rows"
        changed += c.source_id.iloc[0] != s
        out.append(c.source_id.iloc[0])
    return out, changed


def exact_ids(cat, dr3_cone="eu/gaia_1042.csv", dr4_glob="eu/gaia4/dr4_*.csv"):
    """cat: DataFrame with gaia_dr3_source_id, gaia_pmra, gaia_dr4_source_id, gaia_dr4_pmra (IDs as strings)."""
    g3 = pd.read_csv(dr3_cone, dtype={"source_id": str})
    g4 = pd.concat([pd.read_csv(f, dtype={"source_id": str}) for f in sorted(glob.glob(dr4_glob))]).drop_duplicates("source_id")
    cat = cat.copy()
    cat["gaia_dr3_source_id"], n3 = _fix(cat.gaia_dr3_source_id, cat.gaia_pmra, g3, "DR3")
    cat["gaia_dr4_source_id"], n4 = _fix(cat.gaia_dr4_source_id, cat.gaia_dr4_pmra, g4, "DR4")
    return cat, n3, n4

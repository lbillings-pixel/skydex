"""Whole-table check of Kepler et al. 2021 (VizieR J/MNRAS/507/4646, SDSS DR16 white dwarfs and subdwarfs) at the 12
EDF-N blue movers (2026-12-11). A 5" cone is not a meaningful test of this table: table2 has no position columns of
its own, and VizieR derives (and indexes) its positions from Galactic coordinates rounded to 0.1 deg, up to arcminutes
from the true position (98" for the first row, against its SDSS name). The cone path itself works: a cone at that
derived position returns the row. So the table is downloaded whole by a non-positional query (no coordinates are
sent), positions are parsed from the SDSS names (HHMMSS.ss+DDMMSS.ss, J2000), and matched here.
Completeness: the download must be shorter than its row limit and the same length under a second, different limit;
the table's RA order (first row at RA ~0) is reported.
Usage: python -I eu_kepler21_full.py <positions.csv with name,ra,dec> <rawdir>"""
import os, re, sys, time, urllib.request, urllib.parse
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
BASE = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
T = "J/MNRAS/507/4646/table2"
RAW = sys.argv[2]
os.makedirs(RAW, exist_ok=True)
NAME = re.compile(r"^J?(\d\d)(\d\d)(\d\d(?:\.\d+)?)([+-])(\d\d)(\d\d)(\d\d(?:\.\d+)?)$")


def get(params, tries=4):
    url = BASE + urllib.parse.urlencode(params, safe="/+,")
    err = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "python-urllib"}), timeout=600) as r:
                t = r.read().decode("utf-8", "replace")
            m = re.search(r"^#INFO\s+Error=(.*)$", t, re.M)
            if m:
                err = "VizieR: " + (m.group(1).strip() or "error line with no text")
            elif not re.search(r"^#RESOURCE=\S", t, re.M):
                err = "VizieR: bare reply (query not processed)"
            else:
                return t
        except Exception as e:
            err = e
        time.sleep(15 * (k + 1))
    raise SystemExit(f"download of {T} failed: {err}")


def body(txt):
    """Header and data rows of the single table in an ASU-TSV reply."""
    hdr, rows, on = None, [], False
    for l in txt.splitlines():
        if l.startswith("#") or (not l.strip() and not on):
            continue
        if not l.strip():
            break
        if hdr is None:
            hdr = l.split("\t")
        elif set(l.replace("\t", "")) == {"-"}:  # the separator line (a 1-character first column gives "-\t...")
            on = True
        elif on:
            rows.append(l.split("\t"))
    return hdr, rows


def sep(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(np.radians, (ra1, de1, ra2, de2))
    a = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))) * 3600


got = {}
for lim in ("99999", "149999"):
    t = get({"-source": T, "-out.max": lim})
    open(os.path.join(RAW, f"J_MNRAS_507_4646_table2__full_{lim}.tsv"), "w", encoding="utf-8").write(t)
    got[lim] = body(t)
n = {k: len(v[1]) for k, v in got.items()}
hdr, rows = got["99999"]
assert len(set(n.values())) == 1 and 0 < max(n.values()) < 99999, f"empty or incomplete download: {n}"
ni = hdr.index("Name")
pos = []
for r in rows:
    m = NAME.match(r[ni].strip())
    if m:
        hh, mm, ss, sg, dd, dm, ds = m.groups()
        pos.append(((int(hh) + int(mm) / 60 + float(ss) / 3600) * 15, (1 if sg == "+" else -1) * (int(dd) + int(dm) / 60 + float(ds) / 3600)))
    else:
        pos.append((np.nan, np.nan))
P = np.array(pos)
ok = ~np.isnan(P[:, 0])
ras = P[ok, 0]
print(f"# {T} (Kepler+ 2021), downloaded whole from the CfA mirror {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}")
print(f"rows: {n['99999']} under -out.max 99999 and {n['149999']} under 149999 (complete); positions parsed from the SDSS "
      f"name for {ok.sum()} of {len(rows)}; RA {ras.min():.3f}-{ras.max():.3f} deg, Dec {P[ok, 1].min():+.3f} to "
      f"{P[ok, 1].max():+.3f} deg; RA order: {'ascending' if np.all(np.diff(ras) >= -1e-6) else 'not monotonic'}")
if not ok.all():
    print("  names not parsed: " + "; ".join(rows[i][ni].strip() for i in np.where(~ok)[0][:10]))
B = pd.read_csv(sys.argv[1])
near = []
for r in B.itertuples():
    s = sep(r.ra, r.dec, P[ok, 0], P[ok, 1])
    i = int(np.argmin(s))
    near.append(s[i])
    w = np.where(s <= 60)[0]
    print(f"{r.name}: nearest row {s[i] / 3600:.3f} deg ({rows[np.where(ok)[0][i]][ni].strip()})"
          + (f"; within 60\": " + ", ".join(f"{rows[np.where(ok)[0][j]][ni].strip()} at {s[j]:.1f}\"" for j in w) if len(w) else ""))
print(f"SUMMARY: {len(B)} positions; nearest Kepler+ 2021 row to any of them {min(near) / 3600:.3f} deg; "
      f"rows within 5\" of any: {sum(x <= 5 for x in near)}")

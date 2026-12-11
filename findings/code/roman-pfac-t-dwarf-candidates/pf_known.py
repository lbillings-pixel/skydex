"""Known-object checks for PFAC T-dwarf candidates (pf/PLAN.md stage 2 item 5), coordinates only:
- SIMBAD (CfA mirror TAP), objects within 3";
- VizieR all-catalogue cone (CfA mirror), tables with a row within 2" (names listed);
- Gaia DR3 (ESA TAP), sources within 2" (with pm/parallax if any);
- Legacy Surveys DR9 (NOIRLab Data Lab TAP, ls_dr9.tractor), nearest source within 1.5": type and g/r/z/W1/W2 fluxes
  (a T dwarf at F129 ~ 22-26 is expected undetected in g and r);
- CatWISE2020 (IRSA TAP), within 3".
Raw responses cached in <outdir>. Prints one block per candidate.

Usage: python -I pf_known.py <candidates.csv with name,ra,dec> <outdir>
"""
import sys, os, re, time, urllib.parse, urllib.request
import numpy as np, pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
C = pd.read_csv(sys.argv[1])
out = sys.argv[2]
os.makedirs(out, exist_ok=True)


def get(url, data=None, timeout=300):
    # 2026-12-11 fix: VizieR reports a database outage in-band ("#INFO Error=The database is not currently reachable",
    # HTTP 200, no table); that was logged as 'none' for 9 positions. Now retried and, if it persists, a failure.
    err = None
    for k in range(4):
        try:
            req = urllib.request.Request(url, data=urllib.parse.urlencode(data).encode() if data else None,
                                         headers={"User-Agent": "python-urllib"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                t = r.read().decode("utf-8", "replace")
            m = re.search(r"^#INFO\s+Error=(.*)$", t, re.M)
            if not m:
                return t
            err = "VizieR: " + (m.group(1).strip() or "error line with no text")
        except Exception as e:
            err = e
        time.sleep(15 * (k + 1))
    return f"ERROR {err}"


def viz(url):
    # 2026-12-11: during the outage the mirror also sent BARE replies (an empty resource that does not echo the query
    # position, '#INFO -c=...'): the query was never run. Such a reply is retried and, if it persists, a failure.
    # (None of the answered all-catalogue replies of the first runs was bare; targeted cones were hit, see pf_ucd.py.)
    for k in range(3):
        t = get(url, timeout=900)
        if t.startswith("ERROR") or re.search(r"^#INFO\s+-c=", t, re.M):
            return t
        time.sleep(30 * (k + 1))
    return "ERROR VizieR: bare reply (query not processed)"


import threading
LSLOCK = threading.Lock()
SKIP = set(os.environ.get("PF_KNOWN_SKIP", "").split(","))  # e.g. PF_KNOWN_SKIP=vizier,ls for a fast pass


def tap(url, q, fmt="csv"):
    for k in range(4):  # retry server-side errors returned as VOTable QUERY_STATUS=ERROR (e.g. Data Lab pool timeouts)
        t = get(url, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": fmt, "QUERY": q})
        if 'QUERY_STATUS" value="ERROR"' not in t and not t.lstrip().startswith("<?xml"):
            return t
        time.sleep(10 * (k + 1))
    return "ERROR " + t[:300].replace("\n", " ")


def cone(ra, dec, r):
    return f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{r / 3600}))"


print(f"# known-object check, {len(C)} candidates, {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}")
def check(r):
    buf = []
    def emit(*a):
        buf.append(' '.join(str(x) for x in a))
    tag = r.name
    emit(f"\n{tag}  RA {r.ra:.6f} Dec {r.dec:+.6f}")
    t = tap("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",
            f"SELECT main_id, otype, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{r.ra},{r.dec}))*3600 AS sep FROM basic "
            f"WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},{3 / 3600}))=1", "tsv")
    open(os.path.join(out, f"simbad_{tag}.tsv"), "w", encoding="utf-8").write(t)
    rows = [l for l in t.strip().splitlines()[1:] if l.strip()] if not t.startswith("ERROR") else None
    emit(f"  SIMBAD <= 3\": {'query failed' if rows is None else (len(rows) or 'none')} " + ("; ".join(rows) if rows else ""))
    v = "ERROR skipped" if "vizier" in SKIP else viz("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(
        {"-c": f"{r.ra:.6f} {r.dec:+.6f}", "-c.rs": "2", "-out.max": "50", "-out.add": "_r"}))
    open(os.path.join(out, f"vizier_{tag}.tsv"), "w", encoding="utf-8").write(v)
    names, cur = [], None
    for l in v.splitlines():
        if l.startswith("#Name:"):
            cur = l.split(":", 1)[1].strip()
        elif cur and l and l[0].isdigit():
            names.append(cur)
            cur = None
    emit(f"  VizieR all-catalogue <= 2\": {'skipped' if v == 'ERROR skipped' else 'query failed' if v.startswith('ERROR') else (', '.join(sorted(set(names))) or 'none')}")
    g = tap("https://gea.esac.esa.int/tap-server/tap/sync",
            f"SELECT source_id, phot_g_mean_mag, pmra, pmdec, parallax, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{r.ra},{r.dec}))*3600 AS sep "
            f"FROM gaiadr3.gaia_source WHERE {cone(r.ra, r.dec, 2)}")
    open(os.path.join(out, f"gaia_{tag}.csv"), "w", encoding="utf-8").write(g)
    gl = [l for l in g.strip().splitlines()[1:] if l.strip()] if not g.startswith("ERROR") else None
    emit(f"  Gaia DR3 <= 2\": {'query failed' if gl is None else (len(gl) or 'none')} " + ("; ".join(gl) if gl else ""))
    with LSLOCK:
        ls = "ERROR skipped" if "ls" in SKIP else tap("https://datalab.noirlab.edu/tap/sync",
                 f"SELECT ra, dec, type, flux_g, flux_ivar_g, flux_r, flux_ivar_r, flux_z, flux_ivar_z, flux_w1, flux_ivar_w1, flux_w2, flux_ivar_w2 "
                 f"FROM ls_dr9.tractor WHERE ra BETWEEN {r.ra - 0.002} AND {r.ra + 0.002} AND dec BETWEEN {r.dec - 0.0006} AND {r.dec + 0.0006}")
    open(os.path.join(out, f"ls_{tag}.csv"), "w", encoding="utf-8").write(ls)
    if ls.startswith("ERROR"):
        emit("  LS DR9: " + ("skipped" if ls == "ERROR skipped" else "query failed"))
    else:
        import io
        try:
            L = pd.read_csv(io.StringIO(ls)) if ls.strip() else pd.DataFrame()
        except Exception:
            L = None
        if L is not None and len(L):
            L["sep"] = np.hypot((L.ra - r.ra) * np.cos(np.radians(r.dec)), L.dec - r.dec) * 3600
            L = L[L.sep <= 1.5].sort_values("sep")
        if L is None:
            emit('  LS DR9: unparseable response')
        elif not len(L):
            emit("  LS DR9 <= 1.5\": none")
        else:
            x = L.iloc[0]
            s = lambda b: f"{b} {x['flux_' + b]:.2f}+-{1 / np.sqrt(x['flux_ivar_' + b]) if x['flux_ivar_' + b] > 0 else np.nan:.2f}"
            emit(f"  LS DR9 <= 1.5\": {len(L)}; nearest {x.sep:.2f}\" type {x.type}; nanomaggies " + ", ".join(s(b) for b in ("g", "r", "z", "w1", "w2")))
    cw = tap("https://irsa.ipac.caltech.edu/TAP/sync",
             f"SELECT source_name, w1mpro, w2mpro, pmra, pmdec FROM catwise_2020 WHERE {cone(r.ra, r.dec, 3)}")
    open(os.path.join(out, f"catwise_{tag}.csv"), "w", encoding="utf-8").write(cw)
    cl = [l for l in cw.strip().splitlines()[1:] if l.strip()] if not cw.startswith("ERROR") else None
    emit(f"  CatWISE2020 <= 3\": {'query failed' if cl is None else (len(cl) or 'none')} " + ("; ".join(cl) if cl else ""))
    return '\n'.join(buf)

from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(4) as ex:
    for txt in ex.map(check, list(C.itertuples())):
        print(txt, flush=True)

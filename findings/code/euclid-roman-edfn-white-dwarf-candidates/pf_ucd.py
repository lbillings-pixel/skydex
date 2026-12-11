"""Targeted VizieR cones (CfA mirror, coordinates only) of the PFAC T-dwarf candidates against named ultracool-dwarf
catalogues, with a POSITIVE CONTROL per object table: the table's first row is read back with its J2000 position and
the same cone query (same radius) at that position must return a row of that table (a failed or empty query path is
otherwise indistinguishable from 'no match'). A catalogue counts as checked only if every control passes AND every
candidate query is processed. Raw replies are kept in <rawdir> so the result can be audited.

2026-12-11 fixes, found during an intermittent VizieR outage:
- In-band errors ('#INFO Error=...', HTTP 200, no table) are retried and, if they persist, a failure.
- A BARE reply is also a failure: during the outage the mirror also answered with an empty resource ('#RESOURCE=' with
  no name) that neither echoes the query position ('#INFO -c=...') nor carries the catalogue's metadata, i.e. the query
  was never run. A processed reply with no row still echoes the position and carries the catalogue's metadata.
  The first run counted bare replies as answered (10 Best+ 2018, 1 Skrzypek+ 2016 and 2 Best+ 2021 candidate replies,
  plus two controls); that output is superseded.
- Rows are counted per table from the parsed table body (the first run also counted the '----' separator line). The
  separator is recognised as a line of dashes and tabs only: a 1-character first column gives '-<tab>...'.
- Each control is centred on the table's own main position columns (see main_pos_cols): centred on VizieR's
  J2000-epoch position, the control of J/ApJS/253/7/plx missed its row (16" away at its 2015.6 epoch).
- A passing control shows that the cone path returns rows; it does not show that a table's positions are accurate.
- Resume: a processed candidate reply already saved in <rawdir> is reused; controls are always re-run. The footer line
  counts reuses and bare replies.
Usage: python -I pf_ucd.py <csv with name,ra,dec> <rawdir> [<catalogue> ...]   (default: the five catalogues below)"""
import os, re, sys, time, urllib.request, urllib.parse
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
RAW = sys.argv[2]
os.makedirs(RAW, exist_ok=True)
BASE = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
CATS = {"J/ApJS/234/1": "Best+ 2018 Pan-STARRS1 ultracool dwarfs", "J/A+A/589/A49": "Skrzypek+ 2016 UKIDSS LAS L/T dwarfs",
        "J/MNRAS/489/5301": "Carnero Rosell+ 2019 DES ultracool dwarfs", "J/ApJS/253/7": "Kirkpatrick+ 2021 20 pc L/T/Y census",
        "J/AJ/161/42": "Best+ 2021 volume-limited ultracool dwarfs"}
if len(sys.argv) > 3:
    CATS = {c: "" for c in sys.argv[3:]}
R = 5.0
N = {"reused": 0, "bare": 0}


def processed(t, kind):
    """kind 'cone': the server echoed the position and returned the catalogue's resource; 'rows': a resource;
    'meta': a non-empty title."""
    if kind == "meta":
        return bool(re.search(r"^#Title:\s*\S", t, re.M))
    ok = bool(re.search(r"^#RESOURCE=\S", t, re.M))
    return ok and (kind != "cone" or bool(re.search(r"^#INFO\s+-c=", t, re.M)))


def get(params, kind, tries=4):
    url = BASE + urllib.parse.urlencode(params, safe="/+,")
    err = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "python-urllib"}), timeout=180) as r:
                t = r.read().decode("utf-8", "replace")
            m = re.search(r"^#INFO\s+Error=(.*)$", t, re.M)
            if m:
                err = "VizieR: " + (m.group(1).strip() or "error line with no text")
            elif not processed(t, kind):
                N["bare"] += 1
                err = "VizieR: bare reply (query not processed)"
            else:
                return t
        except Exception as e:
            err = e
        time.sleep(15 * (k + 1))
    return f"ERROR {err}"


def saved_or_get(path, params):
    """A processed candidate reply saved by an earlier run is reused; otherwise query and save."""
    if os.path.exists(path):
        t = open(path, encoding="utf-8").read()
        if not t.startswith("ERROR") and not re.search(r"^#INFO\s+Error=", t, re.M) and processed(t, "cone"):
            N["reused"] += 1
            return t
    t = get(params, "cone")
    open(path, "w", encoding="utf-8").write(t)
    return t


def tables(txt):
    """{table name: (header, [data rows])} from an ASU-TSV reply; a table with no row has no entry."""
    out, name, hdr, body = {}, None, None, False
    for l in txt.splitlines():
        if l.startswith("#Name:"):
            name, hdr, body = l.split(":", 1)[1].strip(), None, False
        elif l.startswith("#") or not name:
            continue
        elif not l.strip():
            if hdr is not None:
                name = None
        elif hdr is None:
            hdr = l.split("\t")
        elif set(l.replace("\t", "")) == {"-"}:  # the separator line (a 1-character first column gives "-\t...")
            body = True
        elif body:
            out.setdefault(name, (hdr, []))[1].append(l.split("\t"))
    return out


def main_pos_cols(txt, table):
    """The table's own main position columns (ucd pos.eq.ra/dec;meta.main), or None. The cone search indexes those, at
    their stored epoch: VizieR's computed _RAJ2000/_DEJ2000 are propagated to epoch J2000 with the proper motion where
    the table has one (16" off for the first row of J/ApJS/253/7/plx), so a control is centred on the main columns
    when they are decimal, and on _RAJ2000/_DEJ2000 only for a table without them."""
    sec = txt.split(f"#Name: {table}\n", 1)
    if len(sec) < 2:
        return None
    ra = de = None
    for l in sec[1].splitlines():
        if not l.startswith("#"):
            break
        if l.startswith("#Column"):
            ra = l.split("\t")[1] if "pos.eq.ra;meta.main" in l else ra
            de = l.split("\t")[1] if "pos.eq.dec;meta.main" in l else de
    return (ra, de) if ra and de else None


B = pd.read_csv(sys.argv[1])
print(f"# Targeted VizieR cones, {R:.0f}\" around each of {len(B)} candidates (CfA mirror), {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}")
for c, label in CATS.items():
    meta = get({"-source": c, "-meta": "", "-out.max": "1"}, "meta")
    if meta.startswith("ERROR"):
        print(f"{c:18s} {label}: catalogue look-up FAILED ({meta[6:80]}); not queried", flush=True); continue
    titles = [l.split(":", 1)[1].strip() for l in meta.splitlines() if l.startswith("#Title:")]
    label = label or titles[0][:60]
    tag = c.replace("/", "_")
    one = get({"-source": c, "-out.max": "1", "-out.add": "_RAJ2000,_DEJ2000", "-oc.form": "dec"}, "rows")
    open(os.path.join(RAW, f"{tag}__control_first_row.tsv"), "w", encoding="utf-8").write(one)
    ctls, ctl_ok = [], not one.startswith("ERROR")
    first = {t: (h, rows[0]) for t, (h, rows) in tables(one).items() if "_RAJ2000" in h} if ctl_ok else {}
    if not first:
        ctl_ok = False
        ctls.append("first-row query " + ("FAILED" if one.startswith("ERROR") else "returned no positioned table"))
    for t, (h, row) in first.items():
        mc, ra = main_pos_cols(one, t), None
        if mc and mc[0] in h and mc[1] in h:
            try:
                ra, de, how = float(row[h.index(mc[0])]), float(row[h.index(mc[1])]), mc[0]
            except ValueError:
                ra = None
        if ra is None:
            ra, de, how = float(row[h.index("_RAJ2000")]), float(row[h.index("_DEJ2000")]), "_RAJ2000"
        bt = get({"-source": c, "-c": f"{ra:.6f} {de:+.6f}", "-c.rs": f"{R}", "-out.max": "5", "-out.add": "_r"}, "cone")
        open(os.path.join(RAW, f"{tag}__control_cone_{t.rsplit('/', 1)[1]}.tsv"), "w", encoding="utf-8").write(bt)
        n = len(tables(bt).get(t, (None, []))[1]) if not bt.startswith("ERROR") else -1
        ctl_ok = ctl_ok and n > 0
        ctls.append(f"{t.rsplit('/', 1)[1]} at {how} RA {ra:.4f} Dec {de:+.4f}: " + ("QUERY FAILED" if n < 0 else f"{n} row(s)"))
    hits, nok = [], 0
    for r in B.itertuples():
        t = saved_or_get(os.path.join(RAW, f"{tag}__{r.name}.tsv"),
                         {"-source": c, "-c": f"{r.ra:.6f} {r.dec:+.6f}", "-c.rs": f"{R}", "-out.max": "50", "-out.add": "_r"})
        if t.startswith("ERROR"):
            hits.append(f"{r.name}: query failed")
            continue
        nok += 1
        n = sum(len(rows) for _, rows in tables(t).values())
        if n:
            hits.append(f"{r.name}: {n} row(s)")
    verdict = "CHECKED" if (ctl_ok and nok == len(B)) else "NOT CHECKED (control failed or queries unanswered)"
    print(f"{c:18s} {label} [{titles[0][:60]}] | positive controls: {'; '.join(ctls)} | {nok} of {len(B)} queries answered | "
          f"{verdict} | " + ("; ".join(hits) if hits else f"no row within {R:.0f}\" of any candidate"), flush=True)
print(f"# replies reused from {RAW}: {N['reused']}; bare replies retried: {N['bare']}")

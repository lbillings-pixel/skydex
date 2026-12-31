"""WISE single-exposure rows for many positions in one asynchronous IRSA TAP job per table (the way IRSA asks for); raw replies kept, restartable.
usage: wise_fetch.py <tools dir> <targets.csv: name,ra,dec> <out dir>"""
import sys, csv, json, re, time, uuid
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import fetch
O = Path(sys.argv[3]); O.mkdir(parents=True, exist_ok=True); T = list(csv.DictReader(open(sys.argv[2]))); B = "https://irsa.ipac.caltech.edu/TAP/async"
vot = ('<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE><FIELD name="tid" datatype="int"/><FIELD name="tra" datatype="double"/><FIELD name="tdec" datatype="double"/><DATA><TABLEDATA>'
       + "".join(f"<TR><TD>{i}</TD><TD>{float(t['ra']):.7f}</TD><TD>{float(t['dec']):.7f}</TD></TR>" for i, t in enumerate(T)) + "</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>")
R = 3.0 / 3600
Q = {"mep": "SELECT t.tid,m.ra,m.dec,m.mjd,m.w1mpro_ep AS w1mpro,m.w1sigmpro_ep AS w1sigmpro,m.w2mpro_ep AS w2mpro,m.w2sigmpro_ep AS w2sigmpro,m.cc_flags,m.qi_fact,m.saa_sep,m.moon_masked,m.nb FROM allwise_p3as_mep m, TAP_UPLOAD.tgt t",
     "neo": "SELECT t.tid,m.ra,m.dec,m.mjd,m.w1mpro,m.w1sigmpro,m.w2mpro,m.w2sigmpro,m.w1rchi2,m.w2rchi2,m.cc_flags,m.qual_frame,m.qi_fact,m.saa_sep,m.moon_masked,m.nb FROM neowiser_p1bs_psd m, TAP_UPLOAD.tgt t"}
for k, q in Q.items():
    f, jf = O / f"{k}.csv", O / f"{k}.job"
    if f.exists():
        print(k, "here", flush=True); continue
    if not jf.exists():
        b = uuid.uuid4().hex; P = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "2000000", "PHASE": "RUN", "UPLOAD": "tgt,param:tgt", "QUERY": f"{q} WHERE CONTAINS(POINT('ICRS',m.ra,m.dec),CIRCLE('ICRS',t.tra,t.tdec,{R:.6f}))=1"}
        body = "".join(f'--{b}\r\nContent-Disposition: form-data; name="{a}"\r\n\r\n{v}\r\n' for a, v in P.items()) + f'--{b}\r\nContent-Disposition: form-data; name="tgt"; filename="tgt.xml"\r\nContent-Type: application/x-votable+xml\r\n\r\n{vot}\r\n--{b}--\r\n'
        r = fetch.get(B, data=body.encode(), headers={"Content-Type": f"multipart/form-data; boundary={b}"}, timeout=120).decode("utf-8", "replace"); (O / f"{k}_submit.xml").write_text(r, encoding="utf-8")
        m = re.search(r"<uws:jobId>\s*([^<\s]+)", r)
        if not m:
            raise SystemExit("no job id: " + r[:400])
        jf.write_text(m.group(1))
    j = jf.read_text().strip(); print(k, "job", j, flush=True); t0 = time.time(); wait = 20
    while True:
        s = fetch.get(f"{B}/{j}/phase", timeout=60).decode().strip()
        if s in ("COMPLETED", "ERROR", "ABORTED"):
            break
        if time.time() - t0 > 4 * 3600:
            raise SystemExit("4 h: still " + s)
        time.sleep(wait); wait = min(wait * 1.5, 120)
    print(k, s, round(time.time() - t0), "s", flush=True)
    if s != "COMPLETED":
        x = fetch.get(f"{B}/{j}", timeout=60).decode("utf-8", "replace"); (O / f"{k}_error.xml").write_text(x, encoding="utf-8"); jf.unlink(); raise SystemExit(re.sub(r"<[^>]+>", " ", x)[:600])
    fetch.download(f"{B}/{j}/results/result", f); print(k, f.stat().st_size, "bytes; header", f.read_text()[:120].splitlines()[0], flush=True)
(O / "targets.json").write_text(json.dumps([[i, t["name"], float(t["ra"]), float(t["dec"])] for i, t in enumerate(T)])); print("DONE", len(T))

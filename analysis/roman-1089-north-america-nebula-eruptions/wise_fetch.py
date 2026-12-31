"""IRSA rows for many positions in one asynchronous TAP job per table (the way IRSA asks for); raw replies kept, restartable.
usage: wise_fetch.py <tools dir> <targets.csv: name,ra,dec> <out dir> [tables, default mep,neo = WISE single exposures; g360 = GLIMPSE360, seip = Spitzer SEIP, awise = AllWISE means]"""
import sys, csv, json, re, time, uuid
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import fetch
O = Path(sys.argv[3]); O.mkdir(parents=True, exist_ok=True); T = list(csv.DictReader(open(sys.argv[2]))); B = "https://irsa.ipac.caltech.edu/TAP/async"
vot = ('<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE><FIELD name="tid" datatype="int"/><FIELD name="tra" datatype="double"/><FIELD name="tdec" datatype="double"/><DATA><TABLEDATA>'
       + "".join(f"<TR><TD>{i}</TD><TD>{float(t['ra']):.7f}</TD><TD>{float(t['dec']):.7f}</TD></TR>" for i, t in enumerate(T)) + "</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>")
R = {"mep": 3.0, "neo": 3.0, "g360": 1.5, "seip": 1.5, "awise": 3.0}; WANT = (sys.argv[4] if len(sys.argv) > 4 else "mep,neo").split(",")
Q = {"mep": "SELECT t.tid,m.ra,m.dec,m.mjd,m.w1mpro_ep AS w1mpro,m.w1sigmpro_ep AS w1sigmpro,m.w2mpro_ep AS w2mpro,m.w2sigmpro_ep AS w2sigmpro,m.cc_flags,m.qi_fact,m.saa_sep,m.moon_masked,m.nb FROM allwise_p3as_mep m, TAP_UPLOAD.tgt t",
     "neo": "SELECT t.tid,m.ra,m.dec,m.mjd,m.w1mpro,m.w1sigmpro,m.w2mpro,m.w2sigmpro,m.w1rchi2,m.w2rchi2,m.cc_flags,m.qual_frame,m.qi_fact,m.saa_sep,m.moon_masked,m.nb FROM neowiser_p1bs_psd m, TAP_UPLOAD.tgt t",
     "g360": "SELECT t.tid,m.ra,m.dec,m.mag_j,m.dj_m,m.mag_h,m.dh_m,m.mag_ks,m.dks_m,m.mag3_6,m.d3_6m,m.mag4_5,m.d4_5m,m.sqf_3_6,m.sqf_4_5,m.csf FROM glimpse360a m, TAP_UPLOAD.tgt t",
     "seip": "SELECT t.tid,m.ra,m.dec,m.i1_f_ap1,m.i1_df_ap1,m.i2_f_ap1,m.i2_df_ap1,m.i1_fluxflag,m.i2_fluxflag,m.i1_softsatflag,m.i2_softsatflag,m.crowded FROM slphotdr4 m, TAP_UPLOAD.tgt t",
     "awise": "SELECT t.tid,m.ra,m.dec,m.w1mpro,m.w1sigmpro,m.w2mpro,m.w2sigmpro,m.w3mpro,m.w3sigmpro,m.w4mpro,m.w4sigmpro,m.cc_flags,m.ext_flg,m.var_flg,m.ph_qual,m.nb FROM allwise_p3as_psd m, TAP_UPLOAD.tgt t"}
for k in WANT:
    q = Q[k]
    f, jf = O / f"{k}.csv", O / f"{k}.job"
    if f.exists():
        print(k, "here", flush=True); continue
    if not jf.exists():
        b = uuid.uuid4().hex; P = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "2000000", "PHASE": "RUN", "UPLOAD": "tgt,param:tgt", "QUERY": f"{q} WHERE CONTAINS(POINT('ICRS',m.ra,m.dec),CIRCLE('ICRS',t.tra,t.tdec,{R[k] / 3600:.6f}))=1"}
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

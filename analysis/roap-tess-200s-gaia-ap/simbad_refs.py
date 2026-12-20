"""SIMBAD reference lists, one object per query, with a control (3C 273 must return references) first. Prints as it goes.
usage (from the repo root): simbad_refs.py <data_dir> <out.json> (data_dir holds targets.json and types.json from targets.py and types.py)"""
import json, sys, time
sys.path.insert(0, 'loop/tools'); import tap
D, outp = sys.argv[1:3]; T = {t['tic']: t for t in json.load(open(D + '/targets.json'))}; W = [82682307, 290403072, 363650701, 372047247, 386748723, 440034683, 458559912]
S = json.load(open(D + '/types.json')); oid = {s['id']: s['simbad'][0] for s in S if s['simbad']}
Q = "SELECT h.oidref, r.bibcode, r.title FROM has_ref h JOIN ref r ON r.oidbib=h.oidbibref WHERE h.oidref = {}"
out = {}; t0 = time.time()
try:
    c = tap.query(tap.SIMBAD, "SELECT oid, nbref FROM basic WHERE main_id = '3C 273'", need=('oid', 'nbref'), raw_dir=D + '/prior_full/raw', tag='simbad_refs_ctl', timeout=40)
    print('control 3C 273', c, round(time.time() - t0), 's', flush=True)
    r = tap.query(tap.SIMBAD, Q.format(c[0]['oid']), need=('oidref', 'bibcode', 'title'), raw_dir=D + '/prior_full/raw', tag='simbad_refs_ctl_refs', timeout=40)
    print('control references', len(r), 'expected', c[0]['nbref'], round(time.time() - t0), 's', flush=True); out['control'] = dict(n=len(r), nbref=c[0]['nbref'])
except Exception as e:
    print('CONTROL FAIL', repr(e)[:200], flush=True); sys.exit(1)
for k in W:
    o = oid.get(T[k]['gaia'])
    if not o:
        print(k, 'no SIMBAD object', flush=True); out[str(k)] = None; continue
    try:
        r = tap.query(tap.SIMBAD, Q.format(o['oid']), need=('oidref', 'bibcode', 'title'), raw_dir=D + '/prior_full/raw', tag=f'simbad_refs_{k}', timeout=40)
        out[str(k)] = dict(main_id=o['main_id'], nbref=o['nbref'], refs=[(x['bibcode'], x['title']) for x in r]); print(k, o['main_id'], 'refs', len(r), 'expected', o['nbref'], flush=True)
        for b, ti in out[str(k)]['refs']:
            print('   ', b, ti[:150], flush=True)
    except Exception as e:
        print(k, 'FAIL', repr(e)[:150], flush=True); out[str(k)] = 'FAIL'
json.dump(out, open(outp, 'w'), indent=0)

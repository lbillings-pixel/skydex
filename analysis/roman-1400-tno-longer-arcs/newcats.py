"""Fetch the later Roman catalogues named in the plan, those of the control objects first; keep only the needed columns.
usage: newcats.py <loop/tools> <plan.json> <out dir> <dir with catalogues already here> [another such dir ...]
Restartable. A refused single file (403 from the store behind MAST) stops the program: the owner is told."""
import json, sys, time, urllib.error
from pathlib import Path
import pyarrow.parquet as pq
sys.path.insert(0, sys.argv[1]); import fetch
SKIP = sys.argv[-1] == "skiprefused"; sys.argv = sys.argv[:-1] if SKIP else sys.argv; RF = Path(sys.argv[3]).parent / "refused.json"; refused = json.loads(RF.read_text()) if RF.exists() else []; row = min(len(refused), 1)
URL = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product?product_name="
KEEP = ["label", "x_psf", "y_psf", "ra_psf", "dec_psf", "ra_psf_err", "dec_psf_err", "psf_flux", "psf_flux_err", "semimajor", "sharpness", "ellipticity", "is_extended", "warning_flags", "image_flags", "psf_flags", "psf_gof"]
P = json.load(open(sys.argv[2])); out = Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True); have = [out, *map(Path, sys.argv[4:])]; ctl = set(P["sel"]["known"]) | set(P["sel"]["c25"])
here = lambda n: n in refused or any((d / f"{n}.parquet").exists() for d in have)
todo = sorted((n for n in P["want"] if not here(n)), key=lambda n: (not ctl & set(P["want"][n]), n)); nc = sum(bool(ctl & set(P["want"][n])) for n in todo)
print(len(P["want"]), "catalogues planned,", len(todo), "to fetch,", nc, "of them for the controls", flush=True); t0, k, missing = time.time(), 0, []
for j, n in enumerate(todo):
    if j == nc: print("CONTROLS HERE", flush=True)
    full = out / "full" / f"{n}_cat.parquet"
    try: fetch.download(URL + n + "_cat.parquet", full)
    except fetch.HostBlocked:
        # only with the owner's permission (last argument): ONE file refused by the store behind MAST is listed and skipped; stop for good after 3 in a row or 20 in all. Any other block stops at once.
        ev = json.loads(fetch.FLAG_LOG.read_text(encoding="utf-8").splitlines()[-1]); full.with_name(full.name + ".part").unlink(missing_ok=True)
        if not SKIP or not (ev.get("event") == "403" and ev.get("host") == "mast.stsci.edu" and n in ev.get("url", "") and ev.get("code") == "AccessDenied" and "s3" in (ev.get("refused_by") or "")): raise
        refused.append(n); row += 1; RF.write_text(json.dumps(refused)); print("REFUSED", n, "in a row", row, "in all", len(refused), flush=True)
        if row >= 3 or len(refused) >= 20: raise
        (fetch.FLAGS / "blocked_mast.stsci.edu").unlink(); fetch._log_flag({"host": "mast.stsci.edu", "event": "403 flag removed: one refused file skipped, within the operator's limits", "file": n}); time.sleep(30); continue
    except urllib.error.HTTPError as e:
        if e.code != 404 or len(missing) >= 40: raise
        missing.append(n); print("404", n, flush=True); continue
    t = pq.read_table(full); tmp = out / f"{n}.tmp"; pq.write_table(t.select(KEEP), tmp, compression="zstd"); tmp.replace(out / f"{n}.parquet"); full.unlink(); k += 1; row = 0
    if k % 100 == 0: print(k, "done", round((time.time() - t0) / k, 2), "s each", flush=True)
json.dump(missing, open(out.parent / "newcats_missing.json", "w")); print("DONE", k, "missing", len(missing), "refused", len(refused))

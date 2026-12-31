"""Roman program 1089 per-detector catalogues for one filter, reduced columns, restartable; a refused file is listed and skipped, within the owner's limits
(3 refusals in a row or 20 in all, counted over every filter: refused.json beside the out dir), otherwise any refusal stops it.
usage: getcat.py <tools dir> <MAST listing json> <out dir> <filter>"""
import sys, json, time
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import fetch
import pyarrow.parquet as pq

U = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product?product_name="
K = ["label", "x_centroid", "y_centroid", "ra", "dec", "ra_psf", "dec_psf", "ra_psf_err", "dec_psf_err", "segment_area",
     "fwhm", "ellipticity", "nn_label", "nn_distance", "det_significance", "sharpness", "roundness1", "is_extended",
     "fluxfrac_radius_50", "aper_bkg_flux", "aper01_flux", "aper01_flux_err", "aper02_flux", "aper02_flux_err", "aper04_flux",
     "aper04_flux_err", "aper08_flux", "aper08_flux_err", "aper16_flux", "psf_flux", "psf_flux_err", "segment_flux",
     "kron_abmag", "warning_flags", "image_flags", "image_flags2", "psf_flags", "psf_gof", "psf_cfit"]
rows = json.load(open(sys.argv[2])); out = Path(sys.argv[3]); band = sys.argv[4]; out.mkdir(parents=True, exist_ok=True)
want = sorted((r for r in rows if r["program"] == 1089 and r["productLevel"] == "1, 2, 4" and r["optical_element"] == band),
              key=lambda r: r["fileSetName"])
print(band, len(want), "wanted", sum((out / (r["fileSetName"] + ".parquet")).exists() for r in want), "here", flush=True)
rf = out.parent / "refused.json"; refused = json.loads(rf.read_text()) if rf.exists() else []; row = 0
bad = n = 0; t0 = time.time(); size = 0
for r in want:
    s = r["fileSetName"]; red = out / (s + ".parquet")
    if red.exists() or s in refused:
        continue
    full = out / "full" / (s + "_cat.parquet")
    try:
        fetch.download(U + s + "_cat.parquet", full); t = pq.read_table(full)
    except fetch.HostBlocked as e:
        # owner, 2026-12-31: lift the block, skip a single file refused by the storage host, stop at 3 in a row or 20 in all
        ev = json.loads(fetch.FLAG_LOG.read_text(encoding="utf-8").splitlines()[-1]); full.with_name(full.name + ".part").unlink(missing_ok=True)
        if not (ev.get("event") == "403" and ev.get("host") == "mast.stsci.edu" and s in ev.get("url", "") and ev.get("code") == "AccessDenied" and "s3" in (ev.get("refused_by") or "")):
            print("STOPPED BY HOST BLOCK", s, repr(e)[:200], flush=True); raise SystemExit(3)
        refused.append(s); row += 1; rf.write_text(json.dumps(refused)); print("REFUSED", s, "in a row", row, "in all", len(refused), flush=True)
        if row >= 3 or len(refused) >= 20:
            print("STOPPED: refusal limit", flush=True); raise SystemExit(3)
        (fetch.FLAGS / "blocked_mast.stsci.edu").unlink(); fetch._log_flag({"host": "mast.stsci.edu", "event": "403 flag removed: one refused file skipped, within the owner's limits", "file": s}); time.sleep(30); continue
    except Exception as e:
        bad += 1; full.unlink(missing_ok=True); print("MISSING", s, repr(e)[:160], flush=True)
        if bad > 25:
            raise SystemExit("too many failures")
        continue
    row = 0
    miss = [c for c in K if c not in t.column_names]
    if miss:
        print("NO COLUMNS", s, miss, flush=True)
    part = red.with_suffix(".tmp")
    pq.write_table(t.select([c for c in K if c in t.column_names]).replace_schema_metadata(t.schema.metadata), part)
    size += full.stat().st_size; full.unlink(); part.replace(red); n += 1
    if n % 50 == 1:
        print(n, s, t.num_rows, "rows", round(size / 1e9, 2), "GB", round((time.time() - t0) / n, 2), "s each", flush=True)
print("DONE", band, n, "new, missing", bad, flush=True)

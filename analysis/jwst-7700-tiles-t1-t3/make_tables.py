"""positions.csv (all epochs of all links) and files.txt (the images searched). usage: make_tables.py <results.json> <out_dir> <proc_t1> <proc_t3>"""
import json
import sys

R = json.load(open(sys.argv[1])); out = sys.argv[2]
with open(f"{out}/positions.csv", "w", encoding="utf-8", newline="\n") as h:
    h.write("id,epoch,mjd_utc,ra_deg,dec_deg,ab_mag_f150w2,mag_err,exposures,detector\n")
    for l in R["links"]:
        for k in range(3):
            h.write(f"{l['id']},{k + 1},{l['mjd'][k]:.5f},{l['ra'][k]:.6f},{l['dec'][k]:.6f},{l['mag'][k]:.2f},{l['magerr'][k]:.2f},{l['exposures'][k]},{l['detectors'][k]}\n")
    for t, v in R["tiles"].items():
        for r in v["rejected"]:
            for k in range(3):
                h.write(f"{t}-rejected,{k + 1},{r['t'][k]:.5f},{r['ra'][k]:.6f},{r['dec'][k]:.6f},{r['mag'][k]:.2f},{r['magerr'][k]:.2f},{r['exposures'][k]},{r['who'][k][0]}\n")
F = sorted(f for p in sys.argv[3:] for a in "ab" for n in "1234" for f in json.load(open(f"{p}/nrc{a}{n}_meta.json"))["files"])
open(f"{out}/files.txt", "w", encoding="utf-8", newline="\n").write("\n".join(F) + "\n"); print(len(F), "files")

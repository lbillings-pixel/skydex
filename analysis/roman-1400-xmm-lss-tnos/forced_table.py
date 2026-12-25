"""forced.csv for the packet from the one run of forced.py on the objects. usage: forced_table.py <final.json> <objects.csv> <out.csv> <forced_calibration_first.json>"""
import csv
import json
import sys

FIRST = {r["id"]: r for r in json.load(open(sys.argv[4]))}  # thresholds of the first calibration, before the correction to A4
O = {r["id"]: r for r in csv.DictReader(open(sys.argv[2]))}
with open(sys.argv[3], "w", newline="\n") as f:
    w = csv.writer(f, lineterminator="\n"); w.writerow(["id", "group", "n_epochs", "mag_median", "exposures", "exposures_used", "with_template", "blank_places", "threshold_snr", "recovered_at_lowest_flux", "threshold_before_correction", "recovered_before_correction", "snr", "flux_f087_njy", "fitted_flux_f087_njy", "lowest_flux_f087_njy", "share_of_blank_places_as_high", "snr_per_exposure", "exposure_names", "in_catalogue", "verdict"])
    for r in json.load(open(sys.argv[1])):
        g = lambda k, n: "" if k not in r else round(r[k], n)
        w.writerow([r["id"], r["kind"], O[r["id"]]["n_epochs"], O[r["id"]]["mag_median"], r["exposures"], r["used"], r["with_template"], r.get("blank", ""), g("threshold", 2), g("recovered_lowest", 3), *(round(FIRST[r["id"]][k], n) if k in FIRST[r["id"]] else "" for k, n in (("threshold", 2), ("recovered_lowest", 3))), g("snr", 2), g("flux", 1), round(r["fml"], 1), round(r["flow"], 1), g("blank_as_high", 5), "; ".join(f"{v:.1f}" for v in r.get("exposure_snr", [])), "; ".join(r.get("files", [])), "; ".join(str(int(v)) for v in r.get("hits", [])), r["verdict"]])

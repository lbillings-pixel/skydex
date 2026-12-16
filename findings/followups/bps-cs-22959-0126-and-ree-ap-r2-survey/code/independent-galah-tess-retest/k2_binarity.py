"""K2 binarity flags for the four targets: GALAH allspec rows (all visits) and Gaia DR3 gaia_source via ESA TAP.
Usage: python -I k2_binarity.py <sets.json> <loop/tools> <raw reply out .csv> <out .json>"""
import csv
import io
import json
import sys
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(sys.argv[2]).resolve()))
import fetch  # noqa: E402

sets = json.load(open(sys.argv[1], encoding="utf-8"))
ids = [t["gaiadr3_source_id"] for t in sets["targets"]]
q = ("SELECT source_id, ruwe, non_single_star, radial_velocity, radial_velocity_error, rv_chisq_pvalue, "
     "rv_renormalised_gof, rv_nb_transits, rv_amplitude_robust, ipd_frac_multi_peak, phot_variable_flag "
     f"FROM gaiadr3.gaia_source WHERE source_id IN ({','.join(str(i) for i in ids)})")
url = "https://gea.esac.esa.int/tap-server/tap/sync?" + urllib.parse.urlencode(
    {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q})
raw = fetch.get(url).decode("utf-8")
Path(sys.argv[3]).write_text(raw, encoding="utf-8")
rows = {int(r["source_id"]): r for r in csv.DictReader(io.StringIO(raw))}
out = {}
for t in sets["targets"]:
    g = rows.get(t["gaiadr3_source_id"])
    flags = []
    visits = [t] + t["repeats"]
    if any(v["rv_comp_nr"] >= 2 for v in visits):
        flags.append("GALAH CCF >= 2 peaks")
    rvs = [v["rv_comp_1"] for v in visits]
    if len(rvs) > 1 and max(rvs) - min(rvs) > 5:
        flags.append("GALAH RV range > 5 km/s")
    if g is None:
        flags.append("Gaia DR3 row missing")
    else:
        f = lambda k: float(g[k]) if g[k] not in ("", None) else None
        if (f("ruwe") or 0) > 1.4:
            flags.append("RUWE > 1.4")
        if (f("non_single_star") or 0) > 0:
            flags.append("non_single_star > 0")
        if f("rv_chisq_pvalue") is not None and f("rv_chisq_pvalue") < 0.01 and (f("rv_nb_transits") or 0) >= 10:
            flags.append("Gaia RV chi2 p < 0.01")
    out[t["name"]] = {"galah_visits": len(visits), "galah_rv": rvs, "galah_ccf_peaks": [v["rv_comp_nr"] for v in visits],
                      "gaia_dr3": g, "flags": flags}
json.dump(out, open(sys.argv[4], "w"), indent=1)
for k, v in out.items():
    print(k, "visits", v["galah_visits"], "flags", v["flags"] or "none", "| ruwe", v["gaia_dr3"] and v["gaia_dr3"]["ruwe"],
          "rv_p", v["gaia_dr3"] and v["gaia_dr3"]["rv_chisq_pvalue"], "ntr", v["gaia_dr3"] and v["gaia_dr3"]["rv_nb_transits"])

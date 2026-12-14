"""verify.py - checks the Skydex entry roman-ecliptic-stare-asteroids against its attachments.

Usage: python verify.py <attachments folder> <entry .md>
Standard library only. Every expected number is read from the entry text by a pattern; every recomputed
number is read from the attached CSV / JSON / TXT files.

  PASS / FAIL            entry number against a value recomputed from catalog.csv, the detection files,
                         crossmatch_hf.csv, only_here.csv, xlists_match.csv, shuffle_runs.csv, hf_fast_pixcheck.csv
  PASS(json)/FAIL(json)  entry number against summary.json only: the attachments do not hold the data to
                         recompute it (pixels, linker intermediates, web-service replies)
Exit status is non-zero if any line is FAIL or FAIL(json).
Adapted on 2026-12-14 from a script written by an independent reviewer during an audit of this entry.
"""
import csv, json, math, re, sys, os, collections, statistics

A, ENTRY = sys.argv[1], sys.argv[2]
TXT = open(ENTRY, encoding="utf-8").read()
FM = TXT.split("\n---", 1)[0]
BODY = TXT.split("\n---", 1)[1]
S = json.load(open(os.path.join(A, "summary.json"), encoding="utf-8"))


def rd(name):
    return list(csv.DictReader(open(os.path.join(A, name), encoding="utf-8")))


CAT = rd("catalog.csv")
OK = [r for r in CAT if r["tier"] == "pixel-confirmed"]
UN = [r for r in OK if r["status"] == "unmatched"]
KN = [r for r in OK if r["status"] != "unmatched"]
DET = collections.defaultdict(list)
for fn in ("detections_unmatched.csv", "detections_known.csv"):
    for r in rd(fn):
        DET[r["oid"]].append((float(r["mjd_utc_mid"]), float(r["ra_deg"]), float(r["dec_deg"]), r["filt"]))
for d in DET.values():
    d.sort()
HF = rd("crossmatch_hf.csv")
PIX = rd("hf_fast_pixcheck.csv")
ONLY = rd("only_here.csv")
XL = rd("xlists_match.csv")
SH = rd("shuffle_runs.csv")
PT = rd("prediction_test_42.csv")

npass = nfail = 0


def out(ok, label, entry, got, kind=""):
    global npass, nfail
    tag = ("PASS" if ok else "FAIL") + kind
    if ok:
        npass += 1
    else:
        nfail += 1
    print(f"{tag:10s} {label}: entry {entry} | recomputed {got}")


def grab(pattern, text=TXT, flags=re.S):
    m = re.search(pattern, text, flags)
    return m.groups() if m else None


def num(s):
    return float(s.replace(",", "").replace("−", "-"))


def close(entry_str, value):
    """True if value rounds to the entry's number at the precision the entry quotes."""
    s = entry_str.replace(",", "")
    dec = len(s.split(".")[1]) if "." in s else 0
    return abs(value - float(s)) <= 0.5 * 10 ** (-dec) + 1e-9


def check(label, pattern, values, kind="", text=TXT):
    """pattern has one capture group per value; values are recomputed numbers (or exact strings)."""
    g = grab(pattern, text)
    if g is None:
        out(False, label, "NOT FOUND IN ENTRY", values, kind)
        return
    ok = True
    for e, v in zip(g, values):
        ok &= (e == v) if isinstance(v, str) else close(e, v)
    out(ok, label, "/".join(g), "/".join(f"{v:.4g}" if isinstance(v, float) else str(v) for v in values), kind)


def q(vals, p):
    v = sorted(vals)
    k = (len(v) - 1) * p
    lo = int(math.floor(k))
    hi = min(lo + 1, len(v) - 1)
    return v[lo] + (v[hi] - v[lo]) * (k - lo)


def polyfit(x, y, deg):
    n = deg + 1
    M = [[sum(xi ** (i + j) for xi in x) for j in range(n)] for i in range(n)]
    b = [sum(yi * xi ** i for xi, yi in zip(x, y)) for i in range(n)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(M[r][i]))
        M[i], M[p] = M[p], M[i]
        b[i], b[p] = b[p], b[i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            b[r] -= f * b[i]
            for c in range(i, n):
                M[r][c] -= f * M[i][c]
    c = [0.0] * n
    for i in range(n - 1, -1, -1):
        c[i] = (b[i] - sum(M[i][j] * c[j] for j in range(i + 1, n))) / M[i][i]
    return c  # ascending powers


def fnum(r, k):
    return float(r[k]) if r[k] != "" else None


# ---------------------------------------------------------------- per-track quantities from the detections
TR = {}
for r in OK:
    d = DET[r["oid"]]
    t = [x[0] for x in d]
    tm = sum(t) / len(t)
    th = [(x - tm) * 24 for x in t]
    dm = sum(x[2] for x in d) / len(d)
    rm = sum(x[1] for x in d) / len(d)
    X = [(x[1] - rm) * math.cos(math.radians(dm)) * 3600 for x in d]
    Y = [(x[2] - dm) * 3600 for x in d]
    span = (t[-1] - t[0]) * 24
    deg = 1 if span < 1.5 else (2 if span < 9 else 3)  # the rule in k_join.py
    cx, cy = polyfit(th, X, deg), polyfit(th, Y, deg)
    res2 = [(xx - sum(c * h ** i for i, c in enumerate(cx))) ** 2 + (yy - sum(c * h ** i for i, c in enumerate(cy))) ** 2 for h, xx, yy in zip(th, X, Y)]
    lx, ly = polyfit(th, X, 1), polyfit(th, Y, 1)
    lres2 = [(xx - lx[0] - lx[1] * h) ** 2 + (yy - ly[0] - ly[1] * h) ** 2 for h, xx, yy in zip(th, X, Y)]
    TR[r["oid"]] = dict(n=len(d), span=span, nb=len(set(x[3] for x in d)), rate=math.hypot(cx[1], cy[1]),
                        pa=math.degrees(math.atan2(cx[1], cy[1])) % 360, rms=math.sqrt(sum(res2) / len(d)),
                        lin_rms=math.sqrt(sum(lres2) / len(d)), maxres=math.sqrt(max(res2)))
U = [TR[r["oid"]] for r in UN]

print("== attachments against themselves (catalog.csv columns re-derived from the detection files)")
out(all(TR[r["oid"]]["n"] == int(r["n_det"]) for r in OK), "n_det per track", "catalog.csv", "detections", "")
out(all(TR[r["oid"]]["nb"] == int(r["n_blocks"]) for r in OK), "n_blocks per track", "catalog.csv", "detections", "")
d = max(abs(TR[r["oid"]]["rate"] - float(r["rate_arcsec_h"])) for r in OK)
out(d < 0.01, "rate_arcsec_h per track (max abs diff, arcsec/h)", "catalog.csv", f"{d:.4f}")
d = max(abs((TR[r["oid"]]["pa"] - float(r["pa_deg"]) + 180) % 360 - 180) for r in OK)
out(d < 0.5, "pa_deg per track (max abs diff, deg)", "catalog.csv", f"{d:.3f}")
d = max(abs(TR[r["oid"]]["rms"] - float(r["fit_rms_arcsec"])) for r in OK)
out(d < 0.002, "fit_rms_arcsec per track, polynomial of degree 1/2/3 by arc length (max abs diff)", "catalog.csv", f"{d:.4f}")
over = sorted((float(r["fit_rms_arcsec"]), r["oid"]) for r in OK if float(r["fit_rms_arcsec"]) > 0.20)
print(f"INFO       tracks whose published fit rms exceeds the 0.20\" acceptance figure: {[(o, v) for v, o in over]}")
big = sorted(((v["maxres"], o) for o, v in TR.items() if v["maxres"] > 1.0), reverse=True)
print(f"INFO       detections more than 1\" off their own track's fit: {[(o, round(v, 2)) for v, o in big]}")
times = sorted(set(round(x[0], 6) for d in DET.values() for x in d))
gaps = [(b - a) * 86400 for a, b in zip(times, times[1:])]
print(f"INFO       distinct detection times {len(times)}; cadence median {statistics.median(gaps):.2f} s; span {(times[-1] - times[0]) * 24:.2f} h")
first = {}
for r in OK:
    u = r["utc_first"]
    y, mo, dd = int(u[0:4]), int(u[5:7]), int(u[8:10])
    a_ = (14 - mo) // 12
    jdn = dd + (153 * (mo + 12 * a_ - 3) + 2) // 5 + 365 * (y + 4800 - a_) + (y + 4800 - a_) // 4 - (y + 4800 - a_) // 100 + (y + 4800 - a_) // 400 - 32045
    cs = (jdn - 2400001) * 86400 + int(u[11:13]) * 3600 + int(u[14:16]) * 60 + int(u[17:19])
    first[r["oid"]] = round(DET[r["oid"]][0][0] * 86400 - cs, 1)
print(f"INFO       first detection mjd_utc_mid minus catalog utc_first: {min(first.values())}..{max(first.values())} s "
      "(utc_first omits the +1.58 s half-frame term that mjd_utc_mid includes)")

NUM = r"(\d+(?:\.\d+)?)"
catst = {r["oid"]: r for r in CAT}
inhf = {r["oid"] for r in HF if r["hf_id"]}
O42 = [r for r in UN if r["oid"] not in inhf]
R91 = [r for r in UN if r["oid"] in inhf]
n42, n91 = len(O42), len(R91)
T42 = [TR[r["oid"]] for r in O42]
T91 = [TR[r["oid"]] for r in R91]
nb = collections.Counter(t["nb"] for t in T42)
one = [t["span"] for t in T42 if t["nb"] == 1]
m42 = [float(r["mag_mean"]) for r in O42]
m91 = [float(r["mag_mean"]) for r in R91]
times = sorted(set(round(x[0], 6) for d in DET.values() for x in d))
span_h = (times[-1] - times[0]) * 24

print("== the 42 / 91 split (crossmatch_hf.csv, only_here.csv, xlists_match.csv)")
out(len(HF) == len(OK) and all(r["status"] == catst[r["oid"]]["status"] for r in HF), "crossmatch_hf.csv covers the confirmed tracks with the catalog's status", len(OK), len(HF))
out(all(float(r["hf_median_sep_arcsec"]) <= 1 and int(r["hf_n_common"]) >= 5 for r in HF if r["hf_id"]), "match rule: median separation <= 1 arcsec over >= 5 shared detections", "<= 1, >= 5",
    f"max sep {max(float(r['hf_median_sep_arcsec']) for r in HF if r['hf_id'])}")
out(sorted(r["oid"] for r in ONLY) == sorted(r["oid"] for r in O42), "only_here.csv = unmatched confirmed tracks without a release id", len(ONLY), n42)
out(all(int(r["of_which_only_here"]) == 0 for r in XL), "xlists_match.csv: no list has an object on one of the only-here tracks", 0, sum(int(r["of_which_only_here"]) for r in XL))
xl = {r["list"]: r for r in XL}
out(int(xl["Pinho"]["unmatched_tracks_on_its_objects"]) == n91 and int(xl["Meneguzzo"]["unmatched_tracks_on_its_objects"]) == 1, "xlists_match.csv: tracks on rpinho1's objects; on Meneguzzo's", f"{n91}, 1",
    f"{xl['Pinho']['unmatched_tracks_on_its_objects']}, {xl['Meneguzzo']['unmatched_tracks_on_its_objects']}")
out("K0006" in inhf and catst["K0006"]["status"] == "unmatched", "K0006 is unmatched and among the recoveries", "yes", "K0006" in inhf)

print("== front matter")
check("batch_count", r"batch_count: (\d+)", [n42], text=FM)
check("name", r"name: (\d+) Faint", [n42], text=FM)
check("short_description: candidates, recoveries", r"short_description: (\d+) faint.*?plus (\d+) independent", [n42, n91], text=FM)
check("claim: count, arcs, single-block count and median arc, recoveries, known",
      rf"claim: '(\d+) candidate asteroids.*?tracked for {NUM}-{NUM} h \((\d+) of them in one filter block only, median arc {NUM} h\).*?recovers (\d+) uncatalogued.*?and (\d+) known",
      [n42, min(t["span"] for t in T42), max(t["span"] for t in T42), nb[1], q(one, .5), n91, len(KN)], text=FM)
check("tracks: confirmed / linked / rejected", r"value: (\d+) moving objects confirmed in pixels\s+dim: (\d+) linked · (\d+) rejected", [len(OK), len(CAT), len(CAT) - len(OK)], text=FM)
check("in no other list: candidates, lists", r"value: (\d+) candidates\s+dim: .*?not in (\d+) other lists", [n42, len(XL)], text=FM)
check("recovered: count, known", r"value: (\d+) uncatalogued objects released first by rpinho1\s+dim: and (\d+) known", [n91, len(KN)], text=FM)
check("the 42: brightness, motion, single-block, median arc", rf"value: {NUM}-{NUM} AB \(median {NUM}\)\s+dim: {NUM}-{NUM} arcsec/h · (\d+) seen in one filter block only \(median arc {NUM} h\)",
      [min(m42), max(m42), q(m42, .5), min(t["rate"] for t in T42), max(t["rate"] for t in T42), nb[1], q(one, .5)], text=FM)
chance = sum(int(r["chance_tracks"]) for r in SH)
west = sum(1 for r in CAT if float(r["pa_deg"]) > 180)
check("controls: tracks, runs, slow real, chance, per run, real, west", rf"value: (\d+) tracks in (\d+) time-shuffled runs, (\d+) of them slow real objects and (\d+) chance \({NUM} per run\)\s+dim: against (\d+) in the real data · (\d+) tracks moving west",
      [sum(int(r["tracks"]) for r in SH), len(SH), sum(int(r["slow_real_sources"]) for r in SH), chance, chance / len(SH), len(CAT), west], text=FM)
check("field: exposures, span h", rf"(\d+) x 294 s over {NUM} h", [len(times), span_h], text=FM)
check("export_pill", rf"export_pill: (\d+) movers in one {NUM} h Roman stare · (\d+) in no other list", [len(OK), span_h, n42], text=FM)
check("scale_label K0087 rate", rf"K0087 moves {NUM}\"/h", [TR["K0087"]["rate"]], text=FM)
vs = sorted((float(r["V_est"]), r["oid"]) for r in UN)
out(vs[0][1] == "K0087" and "K0087" in inhf, "K0087 is the brightest unmatched object and in rpinho1's release", "K0087", vs[0])
# ecliptic latitude and solar elongation of the coords (geocentric Sun, low-precision formula)
g = grab(rf"ra_deg: {NUM}\s+dec_deg: (-?\d+(?:\.\d+)?)\s+epoch_mjd: {NUM}", FM)
ra, de, ep = (math.radians(float(g[0])), math.radians(float(g[1])), float(g[2]))
eps = math.radians(23.4362)
beta = math.degrees(math.asin(math.sin(de) * math.cos(eps) - math.cos(de) * math.sin(eps) * math.sin(ra)))
lam = math.degrees(math.atan2(math.sin(ra) * math.cos(eps) + math.tan(de) * math.sin(eps), math.cos(ra))) % 360
n = ep - 51544.5
gs = math.radians((357.528 + 0.9856003 * n) % 360)
ls = (280.460 + 0.9856474 * n) % 360 + 1.915 * math.sin(gs) + 0.020 * math.sin(2 * gs)
elong = math.degrees(math.acos(math.cos(math.radians(beta)) * math.cos(math.radians(lam - ls))))
check("ecliptic latitude of coords (deg)", r"ecliptic latitude (\d+)°", [beta], text=FM)
check("solar elongation (deg)", r"at solar elongation (\d+)°", [elong], text=BODY)
# plot points
blocks = re.split(r"\n    - label: ", FM.split("series:")[1].split("\nreproduce:")[0])[1:]
for blk, rows in zip(blocks, (O42, R91, KN)):
    nlab = re.match(r".*?\((\d+)\)", blk).group(1)
    pts = [tuple(float(v) for v in m) for m in re.findall(rf"- - {NUM}\n\s+- {NUM}\n\s+- {NUM}", blk)]
    left = [(float(r["rate_arcsec_h"]), float(r["mag_mean"]), float(r["magerr_mean"])) for r in rows]
    unpaired = 0
    for p_ in pts:  # the entry rounds rates to 0.01, the catalog to 0.001
        j = next((i for i, m_ in enumerate(left) if abs(p_[0] - m_[0]) <= 0.0061 and abs(p_[1] - m_[1]) <= 0.0051 and abs(p_[2] - m_[2]) <= 0.0051), None)
        if j is None:
            unpaired += 1
        else:
            left.pop(j)
    out(len(pts) == len(rows) == int(nlab) and unpaired == 0, f"plot series '{blk.split(chr(10))[0]}' = catalog rows", f"{len(pts)} points", f"{len(rows)} rows")
ks = [float(r["known_sep_arcsec"]) for r in OK if r["status"] == "known"]
off = [float(r["known_sep_arcsec"]) for r in OK if r["status"] == "known, orbit offset"]
check("known_check result", rf"result: (\d+) tracks match a known asteroid within 5 arcsec and 1 arcsec/h \(median separation {NUM} arcsec\); (\d+) match a known short-arc asteroid in motion but (\d+)-(\d+) arcsec.*?; (\d+) is a possible match; (\d+) have no known object.*?Of those (\d+), (\d+) were released first by rpinho1 and (\d+) are in no other list",
      [len(ks), q(ks, .5), len(off), min(off), max(off), sum(1 for r in OK if r["status"] == "possibly known"), len(UN), len(UN), n91, n42], text=FM)
check("known_check: other lists", r"rpinho1 \(.*?\) holds (\d+) of the (\d+) unmatched tracks", [n91, len(UN)], text=FM)
check("L2 images", r"and (\d+) L2 \*_cal\.asdf images", [S["n_images"]], "(json)", text=FM)

print("== body")
check("summary: movers, known, unmatched", r"finds (\d+) moving objects.*?: (\d+) known asteroids and (\d+) that match no known object", [len(OK), len(KN), len(UN)], text=BODY)
check("summary: recoveries", r"\*\*(\d+) of the (\d+) were released first by rpinho1\*\*", [n91, len(UN)], text=BODY)
check("summary: only here, blocks, median arc", rf"\*\*(\d+) are in no other public list\*\*.*?: (\d+) were seen in one filter block only \(median arc {NUM} h\), (\d+) in two and (\d+) in three",
      [n42, nb[1], q(one, .5), nb[2], nb[3]], text=BODY)
check("non-stationary detections left", r"from the catalogues \(([\d,]+) detections left\)", [S["n_orphans"]], "(json)", text=BODY)
g = grab(r"was run with (\d+) seeds and gives ([\d, ]+) tracks\. (\d+) of those (\d+) are slow objects.*?The other (\d+) are chance: " + NUM + r" per run, each with (\d+)-(\d+) detections in one block\. The real data give (\d+)", BODY)
tr = [int(r["tracks"]) for r in SH]
slow = sum(int(r["slow_real_sources"]) for r in SH)
mx = [int(r["max_detections_of_chance_tracks"]) for r in SH if int(r["chance_tracks"])]
oks = g is not None and int(g[0]) == len(SH) and [int(x) for x in g[1].split(",")] == tr and int(g[2]) == slow and int(g[3]) == sum(tr) and int(g[4]) == chance and close(g[5], chance / len(SH)) \
    and int(g[6]) == min(mx) and int(g[7]) == max(mx) and int(g[8]) == len(CAT)
out(oks, "shuffled-time control (shuffle_runs.csv)", "/".join(g) if g else "NOT FOUND", f"{len(SH)} runs, {tr}, slow {slow}, chance {chance}, {chance / len(SH):.2f} per run")
sj = S["control_time_shuffle_objects"]
inl = sum(int(r["slow_sources_in_rpinho1_list"]) for r in SH)
check("slow objects in the shuffled runs that are in rpinho1's list", r"survive the shuffle; all (\d+) are in rpinho1's list", [inl], text=BODY)
out(inl == slow, "every slow object in the shuffled runs is in rpinho1's list (shuffle_runs.csv)", slow, inl)
out(tr[:3] == [sj["shuf1"], sj["shuf2"], sj["shuf3"]], "first three shuffled runs = summary.json", tr[:3], [sj["shuf1"], sj["shuf2"], sj["shuf3"]], "(json)")
check("Corrections: first three runs; per run", rf"three runs gave (\d+), (\d+), (\d+) tracks; (\d+) runs give {NUM} chance tracks per run", [sj["shuf1"], sj["shuf2"], sj["shuf3"], len(SH), chance / len(SH)], "(json)", text=BODY)
pok = [float(r["pa_deg"]) for r in OK]
check("direction control: confirmed tracks, PA range", r"All (\d+) confirmed tracks move toward position angles (\d+)°-(\d+)°", [len(OK), min(pok), max(pok)], text=BODY)
kr = S["known_recovery"]
check("known recovery", rf"Of (\d+) known asteroids predicted on a detector and moving slower than 30″/h, (\d+) were found, down to V = {NUM} \(median offset {NUM}″\)",
      [kr["slow_predicted"], kr["slow_found"], kr["slow_found_faintest_V"], q(ks, .5)], "(json)", text=BODY)
check("pixel rule: pass / all", r"(\d+) of (\d+) pass the rule", [len(OK), len(CAT)], text=BODY)
out(all(float(r["pix_Z"]) >= 5 and int(r["pix_epochs"]) >= 2 for r in OK), "every confirmed track has pix_Z >= 5 and >= 2 epochs", ">= 5, >= 2", f"min Z {min(float(r['pix_Z']) for r in OK)}")
bad = [r for r in CAT if r["tier"] != "pixel-confirmed"]
out([r["oid"] for r in bad] == ["K0182"], "the one rejected track is K0182", "K0182", [r["oid"] for r in bad])
few = sorted(r["oid"] for r in O42 if int(r["n_det"]) <= 9)
g = grab(r"(\d+) of the (\d+) \(((?:K\d+(?:, )?)+)\) have 9 or fewer detections", BODY)
out(g is not None and int(g[0]) == len(few) and int(g[1]) == n42 and sorted(g[2].split(", ")) == few, "only-here tracks with 9 or fewer detections", "/".join(g) if g else "NOT FOUND", few)
pc = S["pixel_controls"]
check("empty-sky control tracks", r"passes for (\d+) of ([\d,]+) control tracks", [pc["control_tracks_passing"], pc["control_tracks"]], "(json)", text=BODY)
nm = S["nonmember_test"]
check("prediction test: unmatched objects tested, all above 3 sigma", r"All (\d+) unmatched objects with two or more such exposures show flux there above 3σ", [nm["unmatched"]["with_2_epochs"]], "(json)", text=BODY)
out(nm["unmatched"]["with_2_epochs"] == nm["unmatched"]["Z_ge3"], "prediction test: tested = passing (summary.json)", nm["unmatched"]["with_2_epochs"], nm["unmatched"]["Z_ge3"], "(json)")
hfk = sorted(r["oid"] for r in HF if r["hf_id"] and r["status"] != "unmatched" and r["catalog_status"] == "uncataloged_roman_discovery")
check("release overlap: its objects, matched, tracks, known, unmatched", r"list of (\d+) objects, made from the same catalogues, matches (\d+) of the (\d+) tracks: (\d+) known and (\d+) unmatched",
      [int(xl["Pinho"]["objects"]), len(inhf), len(OK), sum(1 for o in inhf if catst[o]["status"] != "unmatched"), n91], text=BODY)
out(hfk == ["K0058", "K0101"] and "K0058 (2021 RB235)" in BODY and "K0101 (2021 QS12)" in BODY and "RB235" in catst["K0058"]["known_name"] and "QS12" in catst["K0101"]["known_name"],
    "known matches the release labels uncatalogued", "K0058, K0101", hfk)
near = min(XL, key=lambda r: float(r["separation_arcsec"]))
far = [r for r in XL if r["separation_arcsec_2"]]
check("other lists: number, nearest position; whole-stare test: same-motion pairs, nearest (arcsec)",
      r"No object of (\d+) lists sits on any of the (\d+); the nearest position is (\d+)″ away\. Extrapolating.*?\((\d+) pairs\) gives none closer than (\d+)″",
      [len(XL), n42, float(near["separation_arcsec"]), sum(int(r["same_motion_pairs_whole_stare"]) for r in XL), min(float(r["separation_arcsec_2"]) for r in far)], text=BODY)
out(all(int(r["of_which_same_object"]) == 0 for r in XL), "xlists_match.csv: whole-stare test finds no list object that is one of the only-here tracks", 0, sum(int(r["of_which_same_object"]) for r in XL))

check("the 42: detections, arcs, motion, brightness", rf"\*\*The (\d+):\*\* (\d+)-(\d+) detections \(median (\d+)\), arcs {NUM}-{NUM} h \(median {NUM}\), motion {NUM}-{NUM}″/h, AB {NUM}-{NUM} \(median {NUM}\)",
      [n42, min(t["n"] for t in T42), max(t["n"] for t in T42), q([t["n"] for t in T42], .5), min(t["span"] for t in T42), max(t["span"] for t in T42), q([t["span"] for t in T42], .5),
       min(t["rate"] for t in T42), max(t["rate"] for t in T42), min(m42), max(m42), q(m42, .5)], text=BODY)
check("the 91: detections, arc, brightness", rf"\*\*The (\d+):\*\* median (\d+) detections, median arc {NUM} h, AB {NUM}-{NUM} \(median {NUM}\)",
      [n91, q([t["n"] for t in T91], .5), q([t["span"] for t in T91], .5), min(m91), max(m91), q(m91, .5)], text=BODY)
rms_ok = [TR[r["oid"]]["rms"] for r in OK]
lin = [TR[r["oid"]]["lin_rms"] for r in OK]
worst = max(OK, key=lambda r: float(r["fit_rms_arcsec"]))
check("fit scatter: curved median, straight-line median, K0049 scatter and stray detection (recomputed from detections)",
      rf"median {NUM}″ for polynomial fits of degree 1 to 3, by arc length\. A straight line gives {NUM}″.*?K0049 has the largest scatter \({NUM}″\) and one detection {NUM}″ off",
      [q(rms_ok, .5), q(lin, .5), TR["K0049"]["rms"], TR["K0049"]["maxres"]], text=BODY)
out(worst["oid"] == "K0049" and sum(1 for v in TR.values() if v["maxres"] > 1.0) == 1, "K0049 has the largest scatter and the only detection more than 1 arcsec off a track", "K0049", worst["oid"])
cb = S["cat_bias_by_trail"]
check("catalogue flux bias by trail length", rf"is {NUM} for trails under 5 px and {NUM} above 20 px", [cb["(0, 5]"], cb["(20, 40]"]], "(json)", text=BODY)
vu = [float(r["V_est"]) for r in UN]
vm = S["V_minus_mag_known"]
check("predicted V of unmatched: count, range, median, scatter", rf"of the (\d+) unmatched objects: {NUM}-{NUM} \(median {NUM}; the (\d+) alone: median {NUM}\).*?\(scatter about {NUM} mag\)",
      [len(UN), min(vu), max(vu), q(vu, .5), n42, q([float(r["V_est"]) for r in O42], .5), vm["f146"]["scatter"]], text=BODY)
g = grab(rf"\({NUM} au from the Sun\), V = {NUM} means H = {NUM}, about (\d+) m across for albedo {NUM}", BODY)
check("median heliocentric distance of matched", rf"\({NUM} au from the Sun\)", [S["known_helio_au"]["0.5"]], "(json)", text=BODY)
if g is None:
    out(False, "H and size arithmetic", "NOT FOUND", "")
else:
    r_, V, H, Dm, alb = (float(x) for x in g)
    d_, ph, G = S["known_geo_au"]["0.5"], S["known_phase_deg"]["0.5"] if "known_phase_deg" in S else None, 0.15
    dia = 1329e3 / math.sqrt(alb) * 10 ** (-H / 5)
    out(abs(dia / Dm - 1) < 0.02, "diameter from the stated H and albedo (m)", f"{Dm:.0f}", f"{dia:.0f}")
    if ph is not None:
        tb = math.tan(math.radians(ph) / 2)
        Hm = V - 5 * math.log10(r_ * d_) + 2.5 * math.log10((1 - G) * math.exp(-3.33 * tb ** 0.63) + G * math.exp(-1.87 * tb ** 1.22))
        out(abs(Hm - H) <= 0.1, "H from V, distances and phase angle in summary.json (H,G law, G = 0.15)", H, f"{Hm:.2f}", "(json)")
g = grab(rf"(\d+) movers in {NUM} deg² is about (\d+) per deg²", BODY)
dens = len(OK) / float(g[1]) if g else float("nan")
out(g is not None and int(g[0]) == len(OK) and abs(dens - float(g[2])) <= 5, "sky density = movers / stated area ('about', to the nearest 10)", "/".join(g) if g else "NOT FOUND", f"{dens:.1f}")
short = [r for r in UN if r["n_blocks"] == "1" and int(r["n_det"]) <= 13]
check("short single-block unmatched tracks", r"(\d+) unmatched tracks have 13 or fewer detections in a single block, and all are among the (\d+)", [len(short), n42], text=BODY)
out(all(r["oid"] not in inhf for r in short), "all of them are among the only-here tracks", "all", sum(1 for r in short if r["oid"] not in inhf))
wk = min(O42, key=lambda r: float(r["pix_Z"]))
print("== prediction test and later exposures for the 42 (prediction_test_42.csv; made from the pipeline's full table, not recomputable here)")
out(sorted(r["oid"] for r in PT) == sorted(r["oid"] for r in O42), "prediction_test_42.csv lists exactly the only-here tracks", n42, len(PT))
pin = [r for r in PT if int(r["exposures_without_catalogue_detection"]) >= 2]
pout = sorted(r["oid"] for r in PT if int(r["exposures_without_catalogue_detection"]) < 2)
out(all(r["in_prediction_test"] == ("yes" if r in pin else "no") for r in PT) and all(float(r["signal_there_sigma"]) >= 3 for r in pin),
    "tested tracks have two or more such exposures and signal >= 3 sigma", "all", min(float(r["signal_there_sigma"]) for r in pin), "(table)")
check("prediction test: of the 42", r"including (\d+) of the (\d+) \(`prediction_test_42\.csv`\)", [len(pin), n42], "(table)", text=BODY)
g = grab(rf"It is one of (\d+) of the (\d+) not covered by the prediction test \(one such exposure, {NUM}σ\); the others are ((?:K\d+(?:, | and )?)+)\.", BODY)
pw = {r["oid"]: r for r in PT}[wk["oid"]]
out(g is not None and int(g[0]) == len(pout) and int(g[1]) == n42 and int(pw["exposures_without_catalogue_detection"]) == 1 and close(g[2], float(pw["signal_there_sigma"]))
    and sorted(re.findall(r"K\d+", g[3]) + [wk["oid"]]) == pout, "weakest track is outside the prediction test; the others outside", "/".join(g) if g else "NOT FOUND",
    f"{pout}, {pw['signal_there_sigma']}", "(table)")
more = sorted(r["oid"] for r in PT if r["more_exposures_after_first_run"] == "yes")
g = grab(r"(\d+) marginal tracks were given more exposures \(`README\.md`\); (\d+) of the (\d+) are among the (\d+) \(((?:K\d+(?:, )?)+)\)", BODY)
readme = open(os.path.join(A, "README.md"), encoding="utf-8").read()
m13 = re.search(r"for 13 tracks that\s+were marginal.*?:\s*((?:K\d+,?\s*)+)", readme, re.S)
r13 = sorted(re.findall(r"K\d+", m13.group(1))) if m13 else []
out(g is not None and int(g[0]) == int(g[2]) == len(r13) == 13 and int(g[1]) == len(more) and int(g[3]) == n42 and sorted(g[4].split(", ")) == more
    and more == sorted(o for o in r13 if o in {r["oid"] for r in O42}), "tracks given more exposures after the first run (README list) that are among the 42",
    "/".join(g) if g else "NOT FOUND", more)
g = grab(rf"\*\*Weakest track:\*\* (K\d+) \((\d+) detections over {NUM} h, pixel signal {NUM}σ in (\d+) epochs\)", BODY)
out(g is not None and g[0] == wk["oid"] and int(g[1]) == int(wk["n_det"]) and close(g[2], TR[wk["oid"]]["span"]) and close(g[3], float(wk["pix_Z"])) and int(g[4]) == int(wk["pix_epochs"])
    and float(wk["pix_Z"]) == min(float(r["pix_Z"]) for r in OK), "weakest track (lowest pixel signal of all confirmed tracks)", "/".join(g) if g else "NOT FOUND",
    f"{wk['oid']}/{wk['n_det']}/{TR[wk['oid']]['span']:.2f}/{wk['pix_Z']}/{wk['pix_epochs']}")
check("fast known: linked / predicted", r"(\d+) of (\d+) known asteroids at 30-45″/h was linked", [kr["fast_found"], kr["fast_predicted"]], "(json)", text=BODY)
rc = S["refused_tracklet_control"]
check("refused tracklets: passing, sampled", r"(\d+) of (\d+) sampled refused tracklets pass the pixel rule", [rc["sample_passing_pixel_rule"], rc["sampled"]], "(json)", text=BODY)
g = grab(r"so roughly (\d+) real tracklets", BODY)
scaled = rc["sample_passing_pixel_rule"] / rc["sampled"] * rc["refused_tracklets_n_ge_8"]
out(g is not None and abs(scaled - float(g[0])) <= 5, "scaled-up number of real refused tracklets ('roughly', +-5)", g[0] if g else "NOT FOUND", f"{scaled:.0f}", "(json)")
P = {(r["oid"][-3:], float(r["offset_px"]), r["epochs"]): r for r in PIX}
c97 = max(float(r["snr"]) for k, r in P.items() if k[0] == "097" and k[1] != 0)
c98 = max(float(r["snr"]) for k, r in P.items() if k[0] == "098" and k[1] != 0)
s97, s98 = float(P[("097", 0.0, "other")]["snr"]), float(P[("098", 0.0, "other")]["snr"])
out("shows -097 but not, by our rule, -098" in BODY and s97 > 5 and s97 > 2 * c97 and c98 > s98, "pixel check of rpinho1's fast movers: -097 stands clear of its controls, -098 does not",
    "-097 yes, -098 no", f"-097 S/N {s97:.1f} vs controls <= {c97:.1f}; -098 S/N {s98:.1f} vs a control at {c98:.1f}")
check("Corrections 2026-12-14: counts", r"now say (\d+) candidates in no other list plus (\d+) independent recoveries, in place of \"(\d+) candidates\"", [n42, n91, len(UN)], text=BODY)
check("front matter: lists compared in claim, short_description", r"short_description: .*?nor (\d+) other lists.*?claim: .*?queried 2026-12-09/10\) and in none of (\d+) other public lists", [len(XL), len(XL)], text=FM)
check("summary: lists compared", r"in no other public list\*\* found \((\d+) compared on 2026-12-14\)", [len(XL)], text=BODY)
out(FM.count("queried 2026-12-09/10") >= 4 and "as of 2026-12-14" not in TXT, "catalogue query dates are stated; no blanket 'as of 2026-12-14'", ">= 4 mentions", FM.count("queried 2026-12-09/10"))
check("Corrections 2026-12-14: other lists", r"comparison with (\d+) other lists", [len(XL)], text=BODY)
print("INFO       not checkable from the attachments: the release times of other lists, their contents (not redistributed), and the MPC replies of 2026-12-14")

print(f"\n{npass} PASS, {nfail} FAIL")
sys.exit(1 if nfail else 0)

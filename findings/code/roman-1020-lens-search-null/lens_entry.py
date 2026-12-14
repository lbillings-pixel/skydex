"""Build the Skydex entry for the Roman program-1020 lens pixel search (rounds 2 and 3), w175 and w172.
Every number is parsed from a named output file of this folder or computed here from the CSVs; nothing is typed in.
Writes <repo>/findings/<ID>.md, <repo>/findings/assets/<ID>/*.webp, <repo>/findings/code/<ID>/* and o3/entry_numbers.txt.
Usage (from the folder holding o3/ and tools/): python -I tools/lens_entry.py <repo_root> [live_recheck_dir]
Run o3_dedup_audit.py first (it writes o3/dedup_audit.txt). Version of 2026-12-14: corrections after an audit (see the page).
Writing the files publishes nothing.
"""
import math, os, re, shutil, sys
import numpy as np, pandas as pd
REPO = sys.argv[1]; ID = "roman-1020-lens-search-null"
rd = lambda p: open(p, encoding="utf-8").read()
def grab(p, pat, n=1, cast=float):
    m = re.search(pat, rd(p), re.S); assert m, (p, pat); g = [cast(x) for x in m.groups()]; return g[0] if n == 1 else g
NUM = []
def note(k, v, src): NUM.append(f"{k} = {v}    [{src}]"); return v
# ---- search size ----
c2, c3 = len(pd.read_csv("o3/cells_pick.csv")), len(pd.read_csv("o3/cells_pick3.csv")); note("cells r2, r3", (c2, c3), "o3/cells_pick*.csv")
dets = [abs(float(x)) for f in ("o3/w175_orient.txt", "o3/orient_fields.txt") for x in re.findall(r"det ([-+.\d]+)", rd(f))]
scale = note("WCS pixel scale (\"/px, sqrt|det|, median of cells)", round(float(np.median(np.sqrt(dets))), 4), f"o3/w175_orient.txt + o3/orient_fields.txt ({len(dets)} cells)")
cellarea = (5000 * scale / 3600) ** 2; a2, a3 = c2 * cellarea, c3 * cellarea; note("nominal area r2, r3, total (deg2, WCS scale)", (round(a2, 2), round(a3, 2), round(a2 + a3, 2)), "computed")
t2, k2, p2, ni2, rec2 = grab("o3/r3_stats.txt", r"round 2: targets (\d+), kept (\d+), passing arc>=16.6: (\d+) .*?injections (\d+), recall ([.\d]+)", 5)
t3, k3, p3, ni3, rec3 = grab("o3/r3_stats.txt", r"round 3: targets (\d+), kept (\d+), passing arc>=16.6: (\d+) .*?injections (\d+), recall ([.\d]+)", 5)
u3, u23 = grab("o3/r3_final.txt", r"round 3: kept \d+ rows = (\d+) unique.*?rounds 2\+3: kept \d+ rows = (\d+) unique", 2)
t2, k2, p2, ni2, t3, k3, p3, ni3, u3, u23 = (int(x) for x in (t2, k2, p2, ni2, t3, k3, p3, ni3, u3, u23))
note("targets/kept/pass r2", (t2, k2, p2), "o3/r3_stats.txt"); note("targets/kept/pass r3", (t3, k3, p3), "o3/r3_stats.txt"); note("unique kept r3, r2+3", (u3, u23), "o3/r3_final.txt")
# ---- recall ----
sr_all, sr_b, sr_f = grab("o3/r3_final.txt", r"score recall \(hosts not passing alone\): all ([.\d]+), arcs <23.5 ([.\d]+), >=23.5 ([.\d]+)", 3)
eb_k, eb_n = grab("o3/r3_unblind.txt", r"arc mag 22-23.5: (\d+)/(\d+)", 2, int); ef_k, ef_n = grab("o3/r3_unblind.txt", r"arc mag 23.5-25.5: (\d+)/(\d+)", 2, int)
ea_k, ea_n = grab("o3/r3_unblind.txt", r"eye recall \(A/B\) on viewed injections: (\d+)/(\d+)", 2, int)
cb_all, cb_b = grab("o3/r3_final.txt", r"combined \(upper bound; viewing not effectively blind\): all ([.\d]+), arcs <23.5 ([.\d]+)", 2)
te_rec = grab("o3/r3_stats.txt", r"round 3:.*?theta_E 0.5-1.0: recall ([.\d]+).*?theta_E 1.0-1.5: recall ([.\d]+).*?theta_E 1.5-2.0: recall ([.\d]+)", 3)
bor, own = grab("o3/r3_stats.txt", r"round 3:.*?borrowing cells: recall ([.\d]+).*?own-PSF cells: recall ([.\d]+)", 2)
note("score recall host-excl all/bright/faint", (sr_all, sr_b, sr_f), "o3/r3_final.txt"); note("eye recall", (ea_k, ea_n, eb_k, eb_n, ef_k, ef_n), "o3/r3_unblind.txt")
note("combined all/bright", (cb_all, cb_b), "o3/r3_final.txt"); note("theta_E recall", te_rec, "o3/r3_stats.txt")
R = pd.read_csv("o3/r3_real.csv"); I = pd.read_csv("o3/r3_inj.csv")
h = I.merge(R[["cell", "k", "arc"]].rename(columns={"arc": "host_arc"}), on=["cell", "k"]); s = h[h.host_arc < 16.6]
assert abs((s.arc >= 16.6).mean() - sr_all) < 0.0015, "host-excluded recall does not reproduce o3/r3_final.txt"
pts = []
for lo in np.arange(22.0, 25.5, 0.5):
    t = s[(s.m158_arc >= lo) & (s.m158_arc < lo + 0.5)]; p = (t.arc >= 16.6).mean(); pts.append((round(lo + 0.25, 2), round(p, 3), round(math.sqrt(p * (1 - p) / len(t)), 3), len(t)))
note("score recall bins (x, p, se, n)", pts, "computed from o3/r3_inj.csv + o3/r3_real.csv")
pd.DataFrame(pts, columns=["arc_F158_bin_centre", "score_recall", "binomial_se", "n_injections"]).to_csv("o3/entry_recall_table.csv", index=False, lineterminator="\n")
# ---- real grades ----
g3 = {g: int(n) for g, n in zip("ABCN", grab("o3/r3_unblind.txt", r"real\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)", 4, int))}
K2 = pd.read_csv("o3/view_key.csv"); K2 = K2[K2.iid.isna()].merge(pd.read_csv("o3/grades_clean.csv"), on="view_id", how="left")
g2 = K2.grade.fillna("N").value_counts().to_dict(); g2 = {g: int(g2.get(g, 0)) for g in "ABCN"}
note("real grades r2, r3", (g2, g3), "o3/view_key.csv+o3/grades_clean.csv, o3/r3_unblind.txt")
exp_rate = grab("o3/r3_final.txt", r"rough expectation: ([.\d]+) grade-A/B lenses per deg2")
e3 = exp_rate * a3; e3c = e3 * cb_all; note("expected r3 before losses, after combined recall", (round(e3), round(e3c, 1)), "computed (rate from o3/r3_final.txt, area at WCS scale)")
# ---- known-candidate recovery ----
KR = rd("o3/knownrecov.txt"); ncat = len(re.findall(r"^J/\S+\s+.+?\s+(\d+) entries", KR, re.M)); nent = sum(int(x) for x in re.findall(r"(\d+) entries", KR))
nin = grab("o3/knownrecov.txt", r"hits inside searched cells: (\d+)", 1, int); ng, nnear = grab("o3/knownrecov.txt", r"A/B/C-graded reals \(both rounds\): (\d+); within 3\" of any catalogue entry: (\d+)", 2, int)
covf = sorted(set(re.findall(r"'(\d{3}[mp]\d{2})'", KR)))
jr, jd = grab("o3/knownrecov.txt", r"'label': '\d+', 'ra': ([.\d]+), 'dec': ([-.\d]+)", 2); jsep = grab("o3/knownrecov.txt", r"'nearest_target_sep': np.float64\(([.\d]+)\)")
jm, joff = grab("o3/knownrecov_why.txt", r"327m50x34y72: sep 0.25\" m158 ([.\d]+).*?f087: nearest source ([.\d]+) px", 2)
cl_n, cl_lost, cl_pct = grab("o3/colourloss.txt", r"cuts: (\d+) .*?lost to the 3 px match: (\d+) \(([.\d]+)%\)", 3); cl_n, cl_lost = int(cl_n), int(cl_lost)
note("lens catalogues, entries, inside cells, graded reals, near", (ncat, nent, nin, ng, nnear), "o3/knownrecov.txt"); note("fields with an entry within 1 deg", covf, "o3/knownrecov.txt")
note("Jacobs hit ra dec sep m158 f087 offset", (jr, jd, jsep, jm, joff), "o3/knownrecov*.txt"); note("colour-match loss", (cl_n, cl_lost, cl_pct), "o3/colourloss.txt")
LC = rd("o3/lenscov.txt"); hdr = LC.splitlines()[0].split()[3:11]
covrows = {m.group(1): [tuple(map(int, x.split("/"))) for x in m.group(3).split()] for m in re.finditer(r"^(\d{3}[mp]\d{2})\s+(\d+)\s+\([^)]*\)\s+(.+)$", LC, re.M)}
none6, nc6 = re.search(r"no entry of any list within 6 deg: (\d+) of \d+: .*?their cells: (\d+) of", LC).groups()
desish = [i for i, h in enumerate(hdr) if not h.startswith("J_ApJ_894") and not h.startswith("J_ApJ_909")]
desf = sorted(f for f, v in covrows.items() if any(v[i][1] > 0 for i in desish)); nfield = len(covrows)
note("lens-list coverage: fields none within 6 deg (n, cells), DES/DELVE-list fields, n fields", (none6, nc6, desf, nfield), "o3/lenscov.txt")
R2V = {}
for blk in re.split(r"\n(?=v\d{3}:)", rd("o3/r2_vet.txt")):
    m = re.match(r"(v\d{3}):", blk)
    if m: R2V[m.group(1)] = ("WARNING" in blk, re.search(r"sagitta ([.\d]+)\".*?would give ([.\d]+)\"", blk).groups())
v204s, v204c = map(float, R2V["v204"][1]); assert not R2V["v204"][0] and R2V["v112"][0] and R2V["v395"][0]
note("round-2 vet (last block: warning, sagitta, circle)", R2V, "o3/r2_vet.txt")
TT = pd.read_csv("o3/targets.csv", usecols=["k", "ra", "dec"]).astype({"k": str}).drop_duplicates("k").set_index("k")
K3b = pd.read_csv("o3/r3view_key.csv").astype({"k": str}).merge(pd.read_csv("o3/r3_grades_full.csv"), on="view_id"); K3b = K3b[(K3b.kind != "inj") & (K3b.grade == "B")]
bk = [TT.loc[k] for k in list(K2[K2.grade == "B"].k.astype(str)) + list(K3b.k)]
bxy = np.array([(r.ra * math.cos(math.radians(r.dec)), r.dec) for r in bk]) * 3600
nBgal = len(bk) - sum(1 for i in range(len(bk)) for j in range(i) if np.hypot(*(bxy[i] - bxy[j])) < 1.0)
note("B panels, B galaxies", (len(bk), nBgal), "o3/view_key.csv + o3/r3view_key.csv + grades")
# ---- w175 ----
W = pd.read_csv("o3/r3_zoomlist.csv"); w = W[W.view_id == "w175"].iloc[0]; wra, wdec, wm = round(w.ra, 6), round(w.dec, 6), round(w.lens_mag, 2)
T3 = rd("o3/w175_test3.txt")
def sedrow(lab):
    m = re.search(re.escape(lab) + r"\s+(.+)", T3); v = re.findall(r"([\d.]+)(?:\(([-+][\d.]+)(?:\+-([\d.]+))?\))?", m.group(1))
    return [(float(a), float(b) if b else 0.0, float(c) if c else None) for a, b, c in v]
F = ["F062", "F087", "F106", "F129", "F158", "F184", "F213"]; arc, hook, gal = sedrow("arc (grow 2px, 4 rot)"), sedrow("hook (grow 2px, 2 rot)"), sedrow("galaxy r<1\"")
tot158 = -2.5 * math.log10(10 ** (-arc[4][0] / 2.5) + 10 ** (-hook[4][0] / 2.5)); note("w175 arc/hook/total F158", (arc[4][0], hook[4][0], round(tot158, 2)), "o3/w175_test3.txt")
floor = grab("o3/w175_test3.txt", r"PSF/aperture floor: .*? = ([.\d]+) mag")
vsg = dict(re.findall(r"(f\d{3}): ([-+.\d]+) \([-+.\d]+sig\)", re.search(r"vs galaxy r<1\"(.+)", T3).group(1))); sg = dict(re.findall(r"(f\d{3}): [-+.\d]+ \(([-+.\d]+)sig\)", re.search(r"vs galaxy r<1\"(.+)", T3).group(1)))
note("w175 arc minus galaxy colour (mag, sig)", (vsg, sg), "o3/w175_test3.txt")
gap, gctl, gcse = grab("o3/w175_tests12.txt", r"mean residual S/N ([.\d]+) \(control at the same radii elsewhere ([-.\d]+) \+- ([.\d]+)\)", 3)
q = grab("o3/w175_tests12.txt", r"axis ratio ([.\d]+)")
ci = re.findall(r"test 2 \[(\w+) mask, arc F158 [.\d]+, r ([.\d]+)\", AR ([.\d]+) \(measured\)\]: beta [.\d]+\", theta_E ([.\d]+)\", counter-image at r ([.\d]+)\".*?predicted/limit ([.\d]+) sigma", rd("o3/w175_tests12.txt"))
note("test1 gap, ctl, se, q", (gap, gctl, gcse, q), "o3/w175_tests12.txt"); note("test2 measured-AR rows", ci, "o3/w175_tests12.txt")
RG = rd("o3/w175_ridge.txt"); run = re.search(r"bins ([-+\d]+)\.\.([-+\d]+) deg \((\d+) deg\), ridge r ([.\d]+)-([.\d]+)\" \(median [.\d]+\)\s*$", RG.strip(), re.M)
a0, a1, span, rmin, rmax = int(run.group(1)), int(run.group(2)), int(run.group(3)), float(run.group(4)), float(run.group(5))
rows = [(int(a), float(r), float(sn)) for a, r, sn in re.findall(r"^\s+([-+\d]+)\.\.\s*[-+\d]+ \| ([.\d]+) \|\s+([-.\d]+) \| \*", RG, re.M) if float(r) > 0.9]   # drop bins whose peak sits at the 0.8-0.9" inner edge of the range (model residual)
fa0, fa1 = min(a for a, _, _ in rows), max(a for a, _, _ in rows) + 10; r_start, r_end = rows[0][1], rows[-1][1]
sc = scale / 0.056; note("ridge: masked azimuths, radius start/end (0.056 conv), scaled", (fa0, fa1, r_start, r_end, round(r_start * sc, 2), round(r_end * sc, 2)), "o3/w175_ridge.txt")
se = re.search(r"bins ([-+\d]+)\.\.([-+\d]+) deg \((\d+) deg\), ridge r ([.\d]+)-([.\d]+)\"", RG); se_r0, se_r1 = float(se.group(4)) * sc, float(se.group(5)) * sc
se_sn = max(float(x) for a, x in re.findall(r"^\s+([-+\d]+)\.\.\s*[-+\d]+ \| [.\d]+ \|\s+([-.\d]+) \|\s*$", RG, re.M) if int(se.group(1)) <= int(a) < int(se.group(2)))
note("SE run radii (scaled), max S/N", (round(se_r0, 2), round(se_r1, 2), se_sn), "o3/w175_ridge.txt")
sigs = lambda lab: [abs(float(x)) for x in re.findall(r"\(([-+.\d]+)sig\)", re.search(re.escape(lab) + r"(.+)", T3).group(1))]
mx_hook, mx_out = max(sigs("vs hook")), max(sigs("vs outskirts")); note("test3 max |sig| vs hook, outskirts", (mx_hook, mx_out), "o3/w175_test3.txt")
pa_of = lambda a: round(math.degrees(math.atan2(-math.cos(math.radians(a)), math.sin(math.radians(a)))) % 360)   # array frame -> PA east of north (o3/w175_orient.txt)
pa0, pa1 = pa_of(fa0), pa_of(fa1); note("ridge PA range", (pa0, pa1), "computed")
VZ = rd("o3/w175_test4_viz.txt"); des = re.search(r"_r=([.\d]+); DES=(DES J[\d.+-]+); ClCoad=\d+; gmag=([.\d]+); rmag=([.\d]+); imag=([.\d]+); zmag=([.\d]+); Ymag=([.\d]+)", VZ)
zp, zpe, lsid = re.search(r"zphot=([.\d]+); e_zphot=([.\d]+)", VZ).group(1), re.search(r"zphot=([.\d]+); e_zphot=([.\d]+)", VZ).group(2), re.search(r"; id=(\d+);", VZ).group(1)
PL = rd("o3/w175_test4_plaus.txt"); sig_te = re.search(r"z_l 0.651, z_s 1.5: sigma_SIS = (\d+), (\d+), (\d+), (\d+)", PL).groups(); sig_te2 = re.search(r"z_l 0.651, z_s 2.5: sigma_SIS = (\d+), (\d+), (\d+), (\d+)", PL).groups()
nb_in, nb_exp = grab("o3/w175_test4_plaus.txt", r"(\d+) within 30\", \d+ at 30-120\" -> expected within 30\" from the outer density ([.\d]+)", 2)
note("DES host", des.groups(), "o3/w175_test4_viz.txt"); note("LS DR8 photo-z", (zp, zpe, lsid), "o3/w175_test4_viz.txt"); note("sigma_SIS zl .651 zs 1.5/2.5", (sig_te, sig_te2), "o3/w175_test4_plaus.txt")
note("photo-z neighbours", (nb_in, nb_exp), "o3/w175_test4_plaus.txt")
ned_n, ned_ctl = grab("o3/w175_test4_ned.txt", r"target within 30\": (\d+) NED", 1, int), grab("o3/w175_test4_ned.txt", r"M31 within 30\": (\d+)", 1, int)
ned_near, ned_sep = re.search(r"^\s+(WISEA J\S+)\s+type -\s+z -\s+sep\s+([.\d]+)\"", rd("o3/w175_test4_ned.txt"), re.M).groups()
assert len(re.findall(r"^\s+WISEA J", rd("o3/w175_test4_ned.txt"), re.M)) == ned_n, "a non-WISE NED object: rewrite the NED sentence"
note("NED TAP n, control, nearest", (ned_n, ned_ctl, ned_near, ned_sep), "o3/w175_test4_ned.txt")
nlc = len(re.findall(r"known to VizieR: yes", rd("o3/w175_test4_lenscats.txt"))); assert "rows within 10\": 0" in rd("o3/w175_test4_lenscats.txt")
# ---- vetted round-3 features other than w175 (last block per label in o3/r3_vet.txt), round-2 v006, unsearched cells, transfer ----
VT = {}
for blk in re.split(r"\n(?=w\d{3}:)", rd("o3/r3_vet.txt")):
    m = re.match(r"(w\d{3}):", blk)
    if m and m.group(1) != "w175":
        f, g = map(float, re.search(r"feature ([.\d]+)\s+galaxy\(<1\"\) ([.\d]+)", blk).groups()); sa, ci_ = map(float, re.search(r"sagitta ([.\d]+)\".*?would give ([.\d]+)\"", blk).groups())
        VT[m.group(1)] = (g - f, sa, ci_)
dcol = [v[0] for v in VT.values()]; sag = [v[1] for v in VT.values()]; circ = [v[2] for v in VT.values()]
v6s, v6c = grab("o3/v006b_numbers.txt", r"sagitta ([.\d]+)\".*?centred on the lens over this length: ([.\d]+)\"", 2)
note("vetted r3 (bluer by, sagitta, circle)", VT, "o3/r3_vet.txt"); note("v006 sagitta, circle", (v6s, v6c), "o3/v006b_numbers.txt")
Call = pd.read_csv("o3/cells.csv"); n_uns = len(set(Call.cell) - set(pd.read_csv("o3/cells_pick.csv").cell) - set(pd.read_csv("o3/cells_pick3.csv").cell)); note("cells total, unsearched", (len(Call), n_uns), "o3/cells.csv")
gb2 = grab("o3/round2_summary.md", r"Transfer: ([.\d]+) GB"); gb3 = grab("o3/round3_summary.md", r"Transfer: ([.\d]+) GB"); note("streamed GB r2, r3", (gb2, gb3), "o3/round*_summary.md")
K3 = pd.read_csv("o3/r3view_key.csv"); finj = (K3.kind == "inj").mean(); note("round-3 injection panel fraction", (int((K3.kind == "inj").sum()), len(K3), round(finj, 3)), "o3/r3view_key.csv")
# ---- 2026-12-14 corrections: area and never-scored fraction (o3/dedup_audit.txt), intervals, w172, 1020_A, re-dated checks ----
DA = "o3/dedup_audit.txt"
ua, ua2, ua3, ua3add = grab(DA, r"union of all searched cells: ([.\d]+) deg2"), grab(DA, r"union of round-2 cells ([.\d]+) deg2"), grab(DA, r"union of round-3 cells ([.\d]+) deg2"), grab(DA, r"round 3 adds ([.\d]+) deg2")
nom = grab(DA, r"nominal area, cells x cell area at [.\d]+ arcsec/px: ([.\d]+) deg2"); assert abs(nom - (a2 + a3)) < 0.01, "nominal area differs between the builder and the audit"
ns_hi, n_sc, ns_hi_pct = grab(DA, r"UPPER estimate \(geometry\): (\d+) / \(\d+ \+ (\d+)\) = ([.\d]+)%", 3); ns_lo, ns_lo_pct = grab(DA, r"LOWER bound: .*? = (\d+) galaxies never scored = ([.\d]+)%", 2)
ns_hi, ns_lo, n_sc = int(ns_hi), int(ns_lo), int(n_sc); assert n_sc == t2 + t3, "scored galaxies in the audit differ from the target rows"
ns_m, sc_m = grab(DA, r"net never scored: median F158 ([.\d]+) \(scored ([.\d]+)\)", 2); ns_fields, all_fields = grab(DA, r"fields with any (\d+) of (\d+)", 2, int)
note("unique area all, r2, r3, r3 adds; nominal", (ua, ua2, ua3, ua3add, nom), DA); note("never scored lower n, %, upper n, %", (ns_lo, ns_lo_pct, ns_hi, ns_hi_pct), DA)
def wilson(k, n, z=1.959964):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; hw = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d; return c - hw, c + hw
eb_lo, eb_hi = wilson(eb_k, eb_n); ef_hi = wilson(ef_k, ef_n)[1]; cb_pt, cb_hi = sr_b * eb_k / eb_n, sr_b * eb_hi
assert abs(cb_pt - cb_b) < 0.001, "combined recall does not reproduce o3/r3_final.txt"
note("eye recall bright Wilson 95%, faint upper; combined bright point, upper", (round(eb_lo, 3), round(eb_hi, 3), round(ef_hi, 3), round(cb_pt, 3), round(cb_hi, 3)), "computed")
te_x = [float((s[(s.theta_e >= lo) & (s.theta_e < lo + 0.5)].arc >= 16.6).mean()) for lo in (0.5, 1.0, 1.5)]
brc = set(pd.read_csv("o3/r3_psf_borrow.csv").cell); bor_x, own_x = float((s[s.cell.isin(brc)].arc >= 16.6).mean()), float((s[~s.cell.isin(brc)].arc >= 16.6).mean())
note("host-excluded recall by theta_E; borrowed, own PSF", ([round(v, 3) for v in te_x], round(bor_x, 3), round(own_x, 3)), "computed from o3/r3_inj.csv + o3/r3_real.csv + o3/r3_psf_borrow.csv")
e3 = exp_rate * ua3; e3lo, e3hi = e3 * cb_all * (1 - ns_hi_pct / 100), e3 * cb_all * (1 - ns_lo_pct / 100)
note("expected r3 (union area) before losses; after combined recall and never-scored range", (round(e3, 1), round(e3lo, 2), round(e3hi, 2)), "computed")
# w172 = Roman J162850.04+750754.6 (macrogrants/skydex roman-j162850-750754)
K3a = pd.read_csv("o3/r3view_key.csv").astype({"k": str}).merge(pd.read_csv("o3/r3_grades_full.csv"), on="view_id"); x172 = K3a[K3a.view_id == "w172"].iloc[0]
assert x172.grade == "C" and x172.kind != "inj" and "w172" not in set(W.view_id)
kept3 = R[R.veto.isna()]; assert len(kept3) == k3; rank172 = int((kept3.arc > x172.arc).sum()) + 1
t172 = pd.read_csv("o3/targets.csv").astype({"k": str}); t172 = t172[t172.k == x172.k].iloc[0]; assert t172.cell == x172.cell
ncz, nc3 = int((W.grade == "C").sum()), g3["C"]
FT = pd.read_csv("o3/audit/w172_features.csv").set_index("feature"); WM = rd("o3/audit/w172_measure.txt")
d062 = {f: [float(v) for v in re.search(rf"{f} minus outskirts: f062 -([.\d]+) \(-([.\d]+)sig\)  f087 -([.\d]+)", WM).groups()] for f in ("f1", "f2", "f3")}
pn = {f: [int(v) for v in re.findall(r"f\d{3} (\d+)", re.search(rf"^{f}: .*?S/N from pixel noise alone: ([^;]+);", WM, re.S | re.M).group(1))] for f in ("f1", "f2", "f3")}
assert all(len(v) == 7 and min(v) >= 20 for v in pn.values()), "a w172 feature is below S/N 20 in some band on pixel noise"
sagr = [float(v) for v in re.findall(r"-> ratio ([.\d]+)", rd("o3/audit/w172_sagcheck.txt"))]; assert len(sagr) >= 16
vr = {k: v[1] / v[2] for k, v in VT.items()}; vr2 = {"v006": v6s / v6c, "v204": v204s / v204c}; soft = sorted(k for k, v in {**vr, **vr2}.items() if v >= min(sagr)); assert soft == ["w123"], soft
hard = max(v for k, v in {**vr, **vr2}.items() if k not in soft)
note("w172: cell, k, arc, rank of kept r3, grade, F158, ra, dec", (x172.cell, x172.k, round(x172.arc, 1), rank172, x172.grade, round(t172.m158, 2), round(t172.ra, 6), round(t172.dec, 6)), "o3/r3view_key.csv, o3/r3_grades_full.csv, o3/r3_real.csv, o3/targets.csv")
note("w172 features r, F062-F158 bluer (mag, sig), F087-F158 bluer; min pixel-noise S/N", ({f: (FT.r_mean[f], d062[f]) for f in d062}, min(min(v) for v in pn.values())), "o3/audit/w172_features.csv, w172_measure.txt")
note("sagitta estimator on synthetic concentric arcs: ratio min, max, n; vetted ratios", (min(sagr), max(sagr), len(sagr), {k: round(v, 2) for k, v in {**vr, **vr2}.items()}), "o3/audit/w172_sagcheck.txt, o3/r3_vet.txt")
hA = re.search(r"1020_A \(roman-wfi-lens-candidates-hendrik\): \[\('(\S+?)', 'round 2'\), \('(\S+?)', 'round 3'\)\]; nearest list galaxy \S+ at ([.\d]+) arcsec", rd(DA)); assert hA
m172 = re.search(r"J162850\+750754 \(roman-j162850-750754\): \[\('(\S+?)', 'round 2'\), \('(\S+?)', 'round 3'\)\]; nearest list galaxy (\S+) at ([.\d]+) arcsec", rd(DA)); assert m172 and m172.group(3) == x172.k and m172.group(2) == x172.cell
o172 = dict(re.findall(r"orientation (\S+): .*? east is ([-+]x)", rd(DA))); assert o172 == {"248p76x51y44": "-x", "248p76x42y47": "+x"}, o172   # w172's cell: north up, east left with y up
jac = re.search(r"Jacobs\+2019 table 5: \[\('(\S+?)', 'round 2'\)\]", rd(DA)); assert jac
if len(sys.argv) > 2:   # live prior-work re-check of 2026-12-14 (kept outside o3/): write the short extract that is attached
    import json
    V = json.load(open(os.path.join(sys.argv[2], "out_viz_lens.json"), encoding="utf-8")); SB = json.load(open(os.path.join(sys.argv[2], "out_simbad.json"), encoding="utf-8"))
    chk = sorted(t for t, v in V["tables"].items() if v.get("checked", True) is not False); nchk = sorted(t for t, v in V["tables"].items() if v.get("checked", True) is False)
    L = [f"Prior-work re-check, 2026-12-14 (VizieR and SIMBAD, CfA mirrors; client name skydex-analysis)", f"VizieR cone radius {V['radius_arcsec']:.0f} arcsec; catalogues {len(V['catalogues'])}; tables checked {len(chk)}; tables without positions, not checked {len(nchk)}"]
    L += [f"target {t}: RA {v['ra']} Dec {v['dec']} answered {v['answered']} hits {len(v['hits'])}" for t, v in V["targets"].items()]
    L += [f"SIMBAD cone 30 arcsec, control returned rows: {SB['control_ok']}; lens targets with an object inside: {len(SB['hits_within_finding_radius']['lens'])}", "tables checked: " + ", ".join(chk), "not checked: " + ", ".join(nchk)]
    open("o3/known_recheck_20261214.txt", "w", encoding="utf-8", newline="\n").write("\n".join(L) + "\n")
KC = rd("o3/known_recheck_20261214.txt"); kc_cat, kc_tab = grab("o3/known_recheck_20261214.txt", r"catalogues (\d+); tables checked (\d+)", 2, int)
assert len(re.findall(r"^target w17[25]: .* answered True hits 0$", KC, re.M)) == 2 and "lens targets with an object inside: 0" in KC and "control returned rows: True" in KC
# ---- write files ----
A = f"findings/assets/{ID}"; C = f"findings/code/{ID}"
os.makedirs(os.path.join(REPO, A), exist_ok=True); os.makedirs(os.path.join(REPO, C), exist_ok=True)
for nm in ("cutout_colour.webp", "cutout_residual.webp"): shutil.copy(f"o3/entry_assets/{nm}", os.path.join(REPO, A, nm))
def w172_cutout(dst):   # F158/F106/F087 colour of the saved w172 stamp, central 5.0 arcsec, same stretch recipe as lens_assets.py; no annotations
    from scipy import ndimage as nd
    from PIL import Image
    D = np.load("o3/audit/w172_0000_stamps.npz", allow_pickle=True); fl = [str(f) for f in D["filters"]]; Z = np.nan_to_num(D["c0000"]).astype(float)
    cube = np.dstack([Z[..., fl.index(b)] for b in ("f158", "f106", "f087")]); n = cube.shape[0]; c = n // 2; yy, xx = np.mgrid[:n, :n]; rr = np.hypot(xx - c, yy - c) * 0.055
    cube -= np.array([np.median(cube[..., i][rr > 4.0]) for i in range(3)]); noise = np.mean([1.4826 * np.median(np.abs(cube[..., i][rr > 4.0])) for i in range(3)])
    img = nd.gaussian_filter(cube, (0.6, 0.6, 0)); m = np.clip(img.mean(axis=2), 1e-12, None); top = np.percentile(cube.mean(axis=2), 99.9)
    rgb = (np.clip(np.nan_to_num(img * (np.arcsinh(m / (2 * noise)) / np.arcsinh(top / (2 * noise)) / m)[..., None]), 0, 1) * 255).astype(np.uint8)[::-1]
    h = 45; Image.fromarray(rgb[c - h:c + h + 1, c - h:c + h + 1], "RGB").resize((512, 512), Image.LANCZOS).save(dst, "WEBP", quality=82, method=6); return (2 * h + 1) * 0.055
fov172 = w172_cutout(os.path.join(REPO, A, "cutout_w172.webp"))
def put(src, name):   # attachments are stored with LF line endings whatever the local copy has
    b = open(src, "rb").read(); open(os.path.join(REPO, C, name), "wb").write(b.replace(b"\r\n", b"\n"))
CODE = [("o3_targets.py", "Target list: bright smooth galaxies, F158 16.5-20.5, with an F087 colour"),
        ("o3_cells.py", "Round-2 cell choice (depth and linear-feature rule, fixed before looking)"), ("o3_cells2.py", "Round-3 cell list (remaining cells passing the same rule)"),
        ("o3_score.py", "Blue-excess residual, arc/ring/pair scores, star vetoes, PSF borrowing, SIS injections"),
        ("o3_viewlist.py", "Blind view list: passing reals plus ~10% passing injections, one per host"), ("o3_unblind.py", "Unblinding: eye recall and real grades"),
        ("o3_hostcheck.py", "Injection recall at the cut, host-excluded"), ("o3_r3_final.py", "Round-3 totals, combined recall, expected yield (nominal area; superseded on this page)"),
        ("o3_vet.py", "Curvature (sagitta) and colour vetting of zoomed features"), ("o3_lenscov.py", "Lens-list coverage of each searched field"), ("o3_knownrecov.py", "Published lens catalogues matched to every searched cell"),
        ("o3_colourloss.py", "Targets lost to the 3 px colour match"), ("o3_orient.py", "Pixel scale and sky orientation from the catalogue WCS"),
        ("w175_model.py", "w175 tests 1-2: galaxy-model subtraction, SIS counter-image"), ("w175_sed.py", "w175 test 3: seven-band SED"),
        ("w175_ridge.py", "w175 ridge radius against azimuth (descriptive, added after the rule)"), ("w175_plaus.py", "w175 SIS velocity dispersion and photo-z neighbours"),
        ("o3_dedup_audit.py", "2026-12-14 audit: unique searched area and galaxies never scored"),
        ("lens_entry.py", "Builds this page; every quoted number is parsed or computed here"), ("verify.py", "Re-checks the page's numbers against the files attached here (standard library only)")]
for f, _ in CODE: put(f"tools/{f}", f)
OUTS = [("entry_recall_table.csv", "Score recall by lensed-arc magnitude (plotted)"), ("entry_numbers.txt", "Every number on this page with its source file"),
        ("dedup_audit.txt", "Audit output: unique area, never-scored bounds, published positions"), ("dedup_audit_fields.csv", "Audit output by field"),
        ("w175_followup_rule.md", "w175 decision rule, written before tests 1-4, and its log"),
        ("w175_test3.txt", "w175 SED output"), ("w175_tests12.txt", "w175 tests 1-2 output"), ("w175_ridge.txt", "w175 ridge output"),
        ("knownrecov.txt", "Known-candidate recovery output"), ("lenscov.txt", "Lens-list coverage output"), ("r2_vet.txt", "Round-2 B vetting output"), ("r3_stats.txt", "Round 2/3 recall output"),
        ("r3_final.txt", "Round 3 totals output (nominal area)"), ("known_recheck_20261214.txt", "Prior-work re-check of 2026-12-14"),
        ("r3_real_min.csv", "Round 3: arc score and veto of every target (columns of r3_real.csv)"), ("r3_inj_min.csv", "Round 3: every injected lens and its arc score (columns of r3_inj.csv)"), ("r3_psf_borrow.csv", "Round 3: cells that borrowed a PSF"),
        ("r3view_key.csv", "Round 3: key to the blind view list"), ("r3_grades_full.csv", "Round 3: grades and notes as given"), ("r3_unblind.txt", "Round 3: unblinding output"),
        ("r3_zoomlist.csv", "Round 3: targets zoomed after grading"), ("r3_vet.txt", "Round-3 B vetting output"), ("v006b_numbers.txt", "Round-2 v006 vetting output"),
        ("view_key.csv", "Round 2: key to the view list"), ("grades_clean.csv", "Round 2: grades"), ("colourloss.txt", "Colour-match loss output")]
W172 = [("w172_verdict.txt", "w172 re-vet of 2026-12-14: summary (its sky position angles are mirrored east-west; array angles stand)"), ("w172_measure.txt", "w172 re-vet: measurements (same caveat)"), ("w172_features.csv", "w172 re-vet: the three features"),
        ("w172_sagcheck.txt", "Sagitta estimator on synthetic concentric arcs"), ("w172_measure.py", "w172 re-vet: measurement script"), ("w172_sagcheck.py", "Synthetic-arc test of the sagitta estimator")]
_FA = pd.read_csv("o3/dedup_audit_fields.csv"); nfl, nf0, nfm = len(_FA), int((_FA.never_scored == 0).sum()), int((_FA.never_scored > _FA.scored).sum())
note("fields; with none never scored; with more never scored than scored (upper count)", (nfl, nf0, nfm), "o3/dedup_audit_fields.csv")
_G3 = pd.read_csv("o3/r3_grades_full.csv"); _K3 = pd.read_csv("o3/r3view_key.csv"); _VET = rd("o3/r3_vet.txt")
_UN = ["w063", "w068", "w355"]
for _u in _UN: assert _G3.set_index(_G3.columns[0]).loc[_u].iloc[0] == "B" and _u + ":" not in _VET, _u
unm = f"{_UN[0]}, {_UN[1]} and {_UN[2]}"
note("round-3 B's zoomed but not measured (grade notes: thin, straight)", _UN, "o3/r3_grades_full.csv, o3/r3_vet.txt, o3/r3_zoomlist.csv")
open("o3/entry_numbers.txt", "w", encoding="utf-8", newline="\n").write("\n".join(NUM) + "\n")
R[["cell", "k", "arc", "veto"]].to_csv("o3/r3_real_min.csv", index=False, lineterminator="\n", float_format="%.10g")   # the full tables exceed the repository's 500 KB file limit
I[["cell", "k", "theta_e", "m158_arc", "arc"]].to_csv("o3/r3_inj_min.csv", index=False, lineterminator="\n", float_format="%.10g")
for f, _ in OUTS: put(f"o3/{f}", f)
for f, _ in W172: put(f"o3/audit/{f}", f)
for f in ("w172_verdict.txt", "w172_measure.txt"):   # caveat added at the top of the attached copies; the working outputs are left as written
    q = os.path.join(REPO, C, f); b = open(q, "rb").read()
    open(q, "wb").write(b"NOTE added 2026-12-14: this cell has east at -x, so every SKY position angle below is mirrored east-west (true PA = 360 - printed PA). Array-frame angles, radii and colours stand.\n" + b)
CODE += OUTS + W172
gcol = lambda b: [a for f, a in zip(F, gal) if f == b][0][1]
Y = []
Y.append(f"""---
id: {ID}
name: "Roman program 1020 strong-lens search: none claimed; two later candidates missed"
short_description: "Lens search around {u23:,} galaxies in early Roman images claimed none; it missed a candidate @montnyc later published"
claim: "A pixel search of {c2 + c3} Roman WFI program-1020 sky cells ({ua:.1f} deg2) around {u23:,} bright smooth galaxies claimed no galaxy-scale strong lens. It is not a clean null: one galaxy it scored highly and graded C (w172) was published independently as the strong-lens candidate Roman J162850.04+750754.6 by @montnyc, and Hendrik's candidate 1020_A lies in searched cells but outside the search's design. Injected lenses put round-3 recall at {cb_pt:.2f} (optimistic; at most {cb_hi:.2f}) for lensed arcs brighter than F158 23.5 and near zero for fainter ones, among scored galaxies; {ns_lo_pct:.0f}-{ns_hi_pct:.0f}% of eligible galaxies in the searched cells were never scored. w175 remains a weak, unconfirmed candidate."
claim_type: null-result
kind: strong-lens-search-null-result
moving: false
discoverer: '@lbillings-pixel with Claude (Anthropic)'
discovered_date: '2026-12-10'
viewer: data-plot
images:
  cutouts:
    - src: {A}/cutout_colour.webp
      label: "w175 (weak candidate, not claimed) · Roman F158/F106/F087"
    - src: {A}/cutout_residual.webp
      label: "w175 after subtracting a smooth elliptical galaxy model"
    - src: {A}/cutout_w172.webp
      label: "w172 = Roman J162850.04+750754.6 (candidate published by @montnyc; graded C here) · F158/F106/F087 · {fov172:.1f}\\" across"
  fov_arcsec: {215 * scale:.1f}
  scale_label: 'w175 frames {215 * scale:.1f}" across, w172 frame {fov172:.1f}" across; all north up, east left'
coords:
  ra_deg: {wra}
  dec_deg: {wdec}
identifiers:
  - "{des.group(2)}"
  - "{ned_near}"
  - "Legacy Surveys DR8 {lsid}"
  - "w175 (this search's label for the weak candidate; the designations above are its host galaxy)"
summary_rows:
  - label: searched
    value: "{c2 + c3} sky cells, {ua:.2f} deg2"
    dim: "{u23:,} unique galaxies kept of {t2 + t3:,} rows scored · F158 16.5-20.5 · {ns_lo_pct:.0f}-{ns_hi_pct:.0f}% of eligible galaxies never scored"
  - label: score recall
    value: "{sr_b:.2f} (arcs < 23.5) · {sr_f:.2f} (fainter)"
    dim: "round 3, {ni3:,} injected SIS lenses, theta_E 0.5-2.0\\""
  - label: eye recall
    value: "{eb_k}/{eb_n} bright · {ef_k}/{ef_n} faint"
    dim: "95% interval {eb_lo:.2f}-{eb_hi:.2f} bright; optimistic (injections recognisable)"
  - label: combined recall
    value: "{cb_pt:.2f}, at most {cb_hi:.2f} (arcs < 23.5)"
    dim: "round 3, scored galaxies only; {cb_all:.2f} over all injected arcs"
  - label: real grades
    value: "0 A · {len(bk)} B · {g2['C'] + g3['C']} C"
    dim: "rounds 2 + 3 (B: {nBgal} galaxies); no lens claimed"
  - label: w172
    value: "missed: graded C, re-vet B"
    dim: "= Roman J162850.04+750754.6 (@montnyc); arc score {x172.arc:.1f} against a cut of 16.6"
  - label: w175
    value: "weak candidate"
    dim: "rule written before 4 tests: 0 for; 0 or 1 against by reading"
viewer_data:
  export_pill: "Roman 1020 lens search · none claimed, one published candidate passed over · round-3 recall {cb_pt:.2f} (<= {cb_hi:.2f}) for arcs brighter than 23.5"
  plot:
    mode: scatter
    x_label: "Injected lensed-arc brightness, F158 AB (approximate calibration)"
    y_label: "Fraction recovered"
    y_min: 0
    y_max: 1
    legend_pos: top-right
    highlight_x: {tot158:.2f}
    annotations:
      - x: {tot158:.2f}
        y: 0.92
        text: "w175 feature F158 {tot158:.1f} (colour outside the injected range)"
        align: left
        color: '#b45309'
    series:
      - label: "Score recall at the frozen cut (round 3, host-excluded, binomial errors)"
        color: '#0f766e'
        style: line+points
        points:""")
Y += [f"          - [{x}, {p}, {e}]" for x, p, e, _ in pts]
Y.append(f"""      - label: "Eye recall, A/B grades in blind viewing ({eb_k}/{eb_n} bright, {ef_k}/{ef_n} faint; optimistic)"
        color: '#7c3aed'
        style: points
        points:
          - [22.75, {eb_k / eb_n:.3f}, {math.sqrt(eb_k / eb_n * (1 - eb_k / eb_n) / eb_n):.3f}]
          - [24.5, {ef_k / ef_n:.3f}]
reproduce:
  command: "python verify.py   # in the attachment folder: re-checks this page against the attached outputs. The page itself: python -I tools/lens_entry.py <repo_root>, in a folder holding o3/ (outputs) and tools/ (scripts); see data_inputs"
  files:""")
for f, lab in CODE: Y += [f"    - path: {C}/{f}", f"      label: \"{lab}\""]
Y.append(f"""  repo: null
  data_inputs: "Roman WFI program 1020 L3 sky-cell coadds (F087, F158; F062-F213 for w175 and w172) and L4 source catalogues from the public STScI open-data bucket (https://stpubdata.s3.amazonaws.com/roman/public/1020/), read with HTTP range requests; about {gb2 + gb3:.0f} GB of arrays streamed and not kept. Gaia DR3 for star vetoes. VizieR (CfA mirror) for the catalogue checks."
credit:
  observed_by: "NASA Nancy Grace Roman Space Telescope, Wide Field Instrument, commissioning program 1020"
  measured_by: "Roman Science Operations Center pipeline at STScI (L3 coadds, L4 catalogues); target selection, scoring, injections, blind grading and follow-up by Claude (Anthropic)"
  found_by: "Search by Claude (Anthropic), in Claude Code sessions directed by @lbillings-pixel. Roman J162850.04+750754.6 (w172) was found and published as a lens candidate by Andrew Montague (@montnyc), and 1020_A by Hendrik (@Ginandstocks); neither is this entry's discovery"
data:
  survey: "Roman WFI commissioning, program 1020"
  release: "Public files on the STScI/AWS open-data bucket as served on 2026-12-09 and 2026-12-10"
  usage_rules: "Public, no proprietary period. Commissioning data; STScI notes the catalogue parameters are not tuned for flight data."
known_check:
  date: "2026-12-14"
  sources:
    - "Skydex (macrogrants/skydex main, 2026-12-14): roman-j162850-750754 (@montnyc, PR #226) is this search's w172; roman-wfi-lens-candidates-hendrik (@Ginandstocks, PR #338) lists 1020_A inside two searched cells. No entry at w175"
    - "VizieR (CfA mirror), 2026-12-14: {kc_tab} tables of {kc_cat} lens and lens-candidate catalogues, 10\\" cones at w175 and w172: no rows"
    - "SIMBAD TAP (CfA mirror), 2026-12-14: nothing within 30\\" of w175 or w172"
    - "2026-12-10: {ncat} lens-candidate catalogues (Diehl+2017, Jacobs+2019 x2, Huang+2020, Huang+2021, Rojas+2022, O'Donnell+2022, Zaborowski+2023), {nent:,} entries, downloaded whole from VizieR and matched to every searched cell: {nin} entry inside a searched cell (not on a target); none within 3\\" of the {ng} A/B/C-graded galaxies. Coverage is partial: the DES/DELVE lists reach {len(desf)} of the {nfield} searched fields; {none6} fields ({nc6} cells) have no entry of any list within 6 deg"
    - "2026-12-10, at w175: DES DR2 and Legacy Surveys DR8 photo-z (host found); NED TAP, {ned_n} objects within 30\\", all WISE sources without redshift (host {ned_near}, {ned_sep}\\")"
  result: "w172 is a published lens candidate (Roman J162850.04+750754.6, @montnyc), found independently of this search. No known or candidate lens at w175. Two other published candidates lie inside the searched area on galaxies that were not targets: 1020_A (Hendrik) and Jacobs+2019 table 5"
reported_to: "not yet"
---
""")
B = f"""
## Evidence

**Search.** One pixel search in two rounds over Roman WFI program-1020 L3 sky cells: round 2 ({c2} cells picked by a depth and linear-feature rule; the development round) and round 3 (the other {c3} cells passing that rule). Unique area {ua:.2f} deg2; round 3 adds {ua3add:.2f}. Targets are smooth galaxies with F158 16.5-20.5, half-light radius 0.25-1.5", ellipticity < 0.45 and an F087 match: {t2 + t3:,} target rows scored, {u23:,} unique galaxies kept after star and edge vetoes.

**Method.** F087 is PSF-matched to F158 and a scaled F158 subtracted; blue excess at 0.45-3.0" is scored for arcs. The cut (arc score >= 16.6) was set in round 2 and frozen for round 3. Claude graded passing targets A/B/C/N on shuffled sheets that also held injected lenses; B's were zoomed.

**Recall** (round 3; {ni3:,} injected SIS lenses, theta_E 0.5-2.0", arcs F158 22-25.5; hosts that pass alone excluded). Score recall is {sr_b:.3f} for arcs brighter than 23.5 and {sr_f:.3f} fainter. Eye recall is {eb_k}/{eb_n} for bright arcs (95% interval {eb_lo:.2f}-{eb_hi:.2f}) and {ef_k}/{ef_n} for faint (upper limit {ef_hi:.2f}); every A grade went to an injection, so the viewing was not effectively blind and eye recall is optimistic. Combined recall for bright arcs: {cb_pt:.2f}, at most {cb_hi:.2f}; {cb_all:.2f} over all injected arcs.

**Never scored.** Recall covers scored galaxies only. `o3_targets.py` kept one row per galaxy over all cells before the cells were chosen, so a galaxy in a searched cell could be assigned to an overlapping cell that was never fetched. That lost {ns_lo_pct:.0f}-{ns_hi_pct:.0f}% of eligible galaxies inside searched cells ({ns_lo:,}-{ns_hi:,}; bounds in `dedup_audit.txt`). The loss is uneven: {nf0} of {nfl} fields have none, and at the upper count {nfm} have more never scored than scored (`dedup_audit_fields.csv`).

## Measured

**Grades.** {g2['A'] + g3['A']} A, {len(bk)} B ({nBgal} galaxies), {g2['C'] + g3['C']} C; no B was vetted as a lens. Measured B features other than w175 are bluer than their galaxies but bow only {min(list(vr.values()) + list(vr2.values())):.2f}-{max(vr.values()):.2f} as much as a galaxy-centred arc would. The estimator reads low ({min(sagr):.2f}-{max(sagr):.2f} on synthetic centred arcs modelled on w172's, `w172_sagcheck.txt`), so {soft[0]} ({vr[soft[0]]:.2f}) is not securely straight; the others (at most {hard:.2f}) fall below that range, which was not tested at their radii and spans. v112 and v395 could not be measured; {unm} were zoomed and set aside by eye as edge-on galaxies, unmeasured (a zoom-stage judgment not in the attached notes, which say "straight" for all three and "likely an edge-on galaxy" for w355 only). Round 2 also noted v054, a C, as weak: a knotty ring at about 0.6" centred on its galaxy, which a curvature test cannot separate from an Einstein ring (judgment: a star-forming ring; zoom description, the attached note says only "partial ring above the core"). Only {ncz} of round 3's {nc3} C's were zoomed.

**w172, passed over.** The galaxy at RA {t172.ra:.5f}, Dec +{t172.dec:.5f} (F158 {t172.m158:.2f}) scored {x172.arc:.1f} (rank {rank172} of {k3:,} kept round-3 targets), was graded C ("{x172.note}") and so never zoomed. It is Roman J162850.04+750754.6, published independently as a strong-lens candidate by @montnyc (`roman-j162850-750754`) about six hours after this entry. A re-vet from the saved stamps on 2026-12-14 grades it B: three blue tangential features at {FT.r_mean['f3']:.2f}", {FT.r_mean['f1']:.2f}" and {FT.r_mean['f2']:.2f}", {min(v[0] for v in d062.values()):.1f}-{max(v[0] for v in d062.values()):.1f} mag bluer than the galaxy in F062-F158. Neither an SIS lens nor a plain ring or spiral fits them; @montnyc's lens model was not tested here. Their page puts our miss down to the colour match in cell {m172.group(1)}; the galaxy was scored in the overlapping cell {x172.cell} and lost at grading.

**w175, weak candidate** (coordinates above). A curved tangential band north of its galaxy over {fa1 - fa0} deg, ridge radius falling from {r_start * sc:.2f}" to {r_end * sc:.2f}"; F158 {tot158:.2f}; {abs(float(vsg['f062'])):.2f} mag bluer than the galaxy in F062-F158 ({sg['f062'].lstrip('-')} sigma), outside the injected colour range. Four tests under a rule written first were logged as neither for nor against: no closed ring after model subtraction; a predicted SIS counter-image too faint to test ({ci[0][5]}-{ci[1][5]} sigma, 5 needed); an SED within {mx_hook:.1f} sigma of the hook that continues the arc and {mx_out:.1f} of the galaxy's outskirts; no catalogue listing. Read literally, test 3 counts against, because the arc matches the hook; a note logged before the test set that comparison aside. One against still leaves it weak (two are needed). A second curved residual on the SE side suggests a two-armed spiral (judgment).

## Inferred

**Expected number.** Euclid Q1 found about {exp_rate} grade-A/B lenses per deg2: about {round(e3)} in round 3's {ua3:.2f} deg2, and about {e3lo:.0f} after combined recall and the never-scored fraction, fewer once lens galaxies outside the target cuts are counted. Finding none is not evidence of a deficit.

## Confidence

Counts, areas and recall are computed; recall holds for this injection model only (symmetric SIS, smooth source, F087-F158 -0.3 to +0.3, no added noise). Verdicts on features are judgments. Whether w172 or w175 is a lens is open.

## Left out

- **1020_A** (Hendrik, `roman-wfi-lens-candidates-hendrik`; RA 141.13832, Dec +26.75652) lies in searched cells {hA.group(1)} and {hA.group(2)}. Its galaxy was not a target (nearest target {float(hA.group(3)):.1f}" away; the cut that removed it was not checked), and its red arc at 3.5" is outside the scorer's design (blue excess within 3.0").
- **Colour match.** {cl_lost:,} of {cl_n:,} catalogue rows ({cl_pct}%) passing the other cuts had no F087 source within 3 px. One is Jacobs+2019 table 5 (RA {jr}, Dec {jd}), the only entry of {ncat} lens catalogues inside a searched cell.
- **Also unseen:** arcs fainter than F158 23.5; lens galaxies fainter than 20.5, elongated or within 20" of a bright star; the {n_uns:,} of {len(Call):,} cells not searched. Round 2's recall is not quoted (its score was developed on its own cells).
- **Pixel scale.** Scripts assumed 0.056"/px, the WCS gives {scale}: radii other than w175's and w172's are about 2% large.

## Open questions

- Spectra of w172 and w175.
- Score the never-scored and colour-match-lost galaxies; zoom the remaining C's; test the sagitta estimator at each feature's radius.
- Injections with clumpy sources and a wider colour range.

## Reproduce

`python verify.py` in `{C}/` re-checks this page against the attached outputs; `lens_entry.py` builds it.

## Corrections

**2026-12-14**, after an audit. The page was also shortened; the first version is in the repository history.
1. **w172.** The first version said no credible lens was found; w172, graded C and never zoomed, is @montnyc's published candidate. Title and claim changed.
2. **Never scored** galaxies ({ns_lo_pct:.0f}-{ns_hi_pct:.0f}%) were not disclosed.
3. **Area** was {nom:.2f} deg2, counting overlapping cells more than once; it is {ua:.2f}.
4. **Combined recall** "at most {cb_b:.2f}" was the point estimate; the limit is {cb_hi:.2f}. Faint eye recall "zero" is {ef_k}/{ef_n}. Expected lenses after losses: about {e3lo:.0f}, not {exp_rate * a3 * cb_all:.0f}.
5. **Recall splits** by theta_E ({te_rec[0]:.3f} / {te_rec[1]:.3f} / {te_rec[2]:.3f} for 0.5-1.0 / 1.0-1.5 / 1.5-2.0") and PSF ({bor:.3f} borrowed against {own:.3f} own) included hosts that pass alone. Host-excluded: {te_x[0]:.3f} / {te_x[1]:.3f} / {te_x[2]:.3f} and {bor_x:.3f} against {own_x:.3f}.
6. **w175:** "0 against" depends on the reading of test 3. **Sagitta:** the estimator's bias was unknown; "straight" is withdrawn for {soft[0]} and is less secure for the rest. **1020_A** added; prior-work check re-run.
"""
txt = "\n".join(Y) + B
assert "{" not in txt and "}" not in txt, "unfilled template brace"
open(os.path.join(REPO, "findings", ID + ".md"), "w", encoding="utf-8", newline="\n").write(txt)
print("wrote", os.path.join("findings", ID + ".md"), len(txt), "chars;", len(B.split()), "body words;", len(CODE), "attachments; numbers log o3/entry_numbers.txt")

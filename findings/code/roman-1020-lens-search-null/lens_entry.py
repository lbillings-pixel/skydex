"""Build the DRAFT Skydex null-result entry for the Roman program-1020 lens pixel search (rounds 2 and 3) and w175.
Every number is parsed from a named output file of this folder or computed here from the CSVs; nothing is typed in.
Writes <repo>/findings/<ID>.md, <repo>/findings/assets/<ID>/*.webp, <repo>/findings/code/<ID>/* and o3/entry_numbers.txt.
Usage (from _work/roman-survey): python -I tools/lens_entry.py <repo_root>
DRAFT ONLY: writing the files publishes nothing; a PR needs the user's explicit go-ahead.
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
pd.DataFrame(pts, columns=["arc_F158_bin_centre", "score_recall", "binomial_se", "n_injections"]).to_csv("o3/entry_recall_table.csv", index=False)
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
# ---- write files ----
A = f"findings/assets/{ID}"; C = f"findings/code/{ID}"
os.makedirs(os.path.join(REPO, A), exist_ok=True); os.makedirs(os.path.join(REPO, C), exist_ok=True)
for nm in ("cutout_colour.webp", "cutout_residual.webp"): shutil.copy(f"o3/entry_assets/{nm}", os.path.join(REPO, A, nm))
CODE = [("o3_targets.py", "Target list: bright smooth galaxies, F158 16.5-20.5, with an F087 colour"),
        ("o3_cells.py", "Round-2 cell choice (depth and linear-feature rule, fixed before looking)"), ("o3_cells2.py", "Round-3 cell list (remaining cells passing the same rule)"),
        ("o3_score.py", "Blue-excess residual, arc/ring/pair scores, star vetoes, PSF borrowing, SIS injections"),
        ("o3_viewlist.py", "Blind view list: passing reals plus ~10% passing injections, one per host"), ("o3_unblind.py", "Unblinding: eye recall and real grades"),
        ("o3_hostcheck.py", "Injection recall at the cut, host-excluded"), ("o3_r3_final.py", "Round-3 totals, combined recall, expected yield"),
        ("o3_vet.py", "Curvature (sagitta) and colour vetting of zoomed features"), ("o3_lenscov.py", "Lens-list coverage of each searched field"), ("o3_knownrecov.py", "Published lens catalogues matched to every searched cell"),
        ("o3_colourloss.py", "Targets lost to the 3 px colour match"), ("o3_orient.py", "Pixel scale and sky orientation from the catalogue WCS"),
        ("w175_model.py", "w175 tests 1-2: galaxy-model subtraction, SIS counter-image"), ("w175_sed.py", "w175 test 3: seven-band SED"),
        ("w175_ridge.py", "w175 ridge radius against azimuth (descriptive, added after the rule)"), ("w175_plaus.py", "w175 SIS velocity dispersion and photo-z neighbours"),
        ("lens_entry.py", "Builds this page; every quoted number is parsed or computed here")]
for f, _ in CODE: shutil.copy(f"tools/{f}", os.path.join(REPO, C, f))
for f in ("entry_recall_table.csv", "w175_followup_rule.md", "lenscov.txt", "r2_vet.txt", "w175_test3.txt", "w175_tests12.txt", "w175_ridge.txt", "knownrecov.txt", "r3_stats.txt", "r3_final.txt"):
    shutil.copy(f"o3/{f}", os.path.join(REPO, C, f))
CODE += [("entry_recall_table.csv", "Score recall by lensed-arc magnitude (plotted)"), ("w175_followup_rule.md", "w175 decision rule, written before tests 1-4, and its log"),
         ("w175_test3.txt", "w175 SED output"), ("w175_tests12.txt", "w175 tests 1-2 output"), ("w175_ridge.txt", "w175 ridge output"),
         ("knownrecov.txt", "Known-candidate recovery output"), ("lenscov.txt", "Lens-list coverage output"), ("r2_vet.txt", "Round-2 B vetting output"), ("r3_stats.txt", "Round 2/3 recall output"), ("r3_final.txt", "Round 3 totals output")]
cols = "; ".join(f"{b} {a[1]:+.2f}" for b, a in zip(F, arc) if b != "F158"); gcols = "; ".join(f"{b} {a[1]:+.2f}" for b, a in zip(F, gal) if b != "F158")
Y = []
Y.append(f"""---
id: {ID}
name: "Roman program 1020 strong-lens search: no credible lens (one weak candidate)"
short_description: "No strong lens found around {u23:,} galaxies in early Roman images; one weak arc candidate"
claim: "A pixel search of {c2 + c3} Roman WFI program-1020 sky cells (about {a2 + a3:.1f} deg2 nominal) around {u23:,} bright smooth galaxies found no credible galaxy-scale strong lens. In round 3, injected lenses put the search's recall at no more than {cb_b:.2f} for lensed arcs brighter than F158 23.5 and near zero for fainter ones. The most lens-like feature, w175, remains a weak, unconfirmed candidate."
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
  fov_arcsec: {215 * scale:.1f}
  scale_label: '{215 * scale:.1f}" across, north up, east left; centred on the w175 host galaxy'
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
    value: "{c2 + c3} sky cells, ~{a2 + a3:.1f} deg2"
    dim: "{u23:,} unique galaxies scored · F158 16.5-20.5"
  - label: score recall
    value: "{sr_b:.2f} (arcs < 23.5) · {sr_f:.2f} (fainter)"
    dim: "round 3, {ni3:,} injected SIS lenses, theta_E 0.5-2.0\\""
  - label: eye recall
    value: "{eb_k}/{eb_n} bright · {ef_k}/{ef_n} faint"
    dim: "blind viewing; an upper bound (injections recognisable)"
  - label: combined recall
    value: "<= {cb_b:.2f} (arcs < 23.5)"
    dim: "round 3; <= {cb_all:.2f} over all injected arcs"
  - label: real grades
    value: "0 A · {len(bk)} B · {g2['C'] + g3['C']} C"
    dim: "rounds 2 + 3 (B: {nBgal} galaxies); none vetted as a lens; w175 stays weak"
  - label: w175
    value: "weak candidate"
    dim: "4 pre-registered tests: 0 for, 0 against"
viewer_data:
  export_pill: "Roman 1020 lens search · no credible lens · round-3 recall <= {cb_b:.2f} for arcs brighter than 23.5"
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
Y.append(f"""      - label: "Eye recall, A/B grades in blind viewing ({eb_k}/{eb_n} bright, {ef_k}/{ef_n} faint; upper bound)"
        color: '#7c3aed'
        style: points
        points:
          - [22.75, {eb_k / eb_n:.3f}, {math.sqrt(eb_k / eb_n * (1 - eb_k / eb_n) / eb_n):.3f}]
          - [24.5, {ef_k / ef_n:.3f}]
reproduce:
  command: "python -I tools/lens_entry.py <repo_root>   # run in a folder holding o3/ (outputs) and tools/ (the scripts attached here); see data_inputs"
  files:""")
for f, lab in CODE: Y += [f"    - path: {C}/{f}", f"      label: \"{lab}\""]
Y.append(f"""  repo: null
  data_inputs: "Roman WFI program 1020 L3 sky-cell coadds (F087, F158; F062-F213 for w175) and L4 source catalogues from the public STScI open-data bucket (https://stpubdata.s3.amazonaws.com/roman/public/1020/), read with HTTP range requests; about {gb2 + gb3:.0f} GB of arrays streamed and not kept. Gaia DR3 for star vetoes. VizieR (CfA mirror) for the catalogue checks."
credit:
  observed_by: "NASA Nancy Grace Roman Space Telescope, Wide Field Instrument, commissioning program 1020"
  measured_by: "Roman Science Operations Center pipeline at STScI (L3 coadds, L4 catalogues); target selection, scoring, injections, blind grading and the w175 follow-up by Claude (Anthropic)"
  found_by: "Claude (Anthropic), in a Claude Code session directed by @lbillings-pixel"
data:
  survey: "Roman WFI commissioning, program 1020"
  release: "Public files on the STScI/AWS open-data bucket as served on 2026-12-09 and 2026-12-10"
  usage_rules: "Public, no proprietary period. Commissioning data; STScI notes the catalogue parameters are not tuned for flight data."
known_check:
  date: "2026-12-10"
  sources:
    - "{ncat} published lens-candidate catalogues (Diehl+2017, Jacobs+2019 x2, Huang+2020, Huang+2021, Rojas+2022, O'Donnell+2022, Zaborowski+2023), {nent:,} entries, downloaded whole from VizieR and matched to every searched cell. Coverage is partial: the DES/DELVE lists reach only {len(desf)} of the {nfield} searched fields ({', '.join(desf)}); {none6} fields ({nc6} cells) have no entry of any list within 6 deg; the rest are covered at most by the DECaLS/DESI lists (Huang+2020/2021). {nin} entry inside a searched cell (not on a target; see Left out); none within 3\\" of any of the {ng} A/B/C-graded galaxies"
    - "SIMBAD TAP (CfA mirror; the CDS host returned 404; mirror verified at M31): nothing within 30\\" of w175; no lens-type object in the program-1020 footprint"
    - "VizieR, targeted tables at w175: DES DR2 (host found, 0.16\\"), Legacy Surveys DR8 south photo-z (host found), DESI DR1, Galaxy Zoo DESI and LS DR10 photo-z (no rows within 30\\": not covered)"
    - "NED TAP (the objsearch service returned 503 all day; TAP verified at M31, {ned_ctl} objects): {ned_n} objects within 30\\" of w175, all WISE sources without redshift; the host is {ned_near} ({ned_sep}\\")"
  result: "No known or candidate lens at w175; one CNN-selected candidate (Jacobs+2019 table 5) lies inside the searched area but its galaxy was not on the target list"
reported_to: "not yet"
---
""")
B = f"""
## Evidence

**What was searched.** Two rounds of the same pixel search over Roman WFI program-1020 L3 sky cells: round 2, {c2} cells chosen by a depth and linear-feature rule fixed before looking (the development round), and round 3, the remaining {c3} cells passing that rule. Nominal area {a2:.2f} + {a3:.2f} = {a2 + a3:.2f} deg2 at the catalogue WCS scale of {scale}"/px (cells overlap slightly). Targets are bright, smooth, round-ish galaxies: F158 16.5-20.5, half-light radius 0.25-1.5", ellipticity < 0.45, with an F087 colour; {t2 + t3:,} target rows, {k2 + k3:,} kept after star, spike, edge and masked-core vetoes ({u23:,} unique galaxies).

**How.** For each target, F087 is PSF-matched to F158 and a scaled F158 is subtracted, leaving blue excess; the azimuthally symmetric part is removed and tangential arcs, rings and pairs are scored. The cut (arc score >= 16.6) was set in round 2 and frozen for round 3. Cells without enough PSF stars borrow the PSF of the nearest cell in the same field.

**Recall, measured with injections through the whole pipeline.** Singular-isothermal-sphere lenses of an exponential source (theta_E 0.5-2.0", lensed F158 22-25.5, F087-F158 -0.3 to +0.3) were added to real targets before scoring, {ni3:,} in round 3. Score recall at the frozen cut, on hosts that do not pass by themselves: {sr_all:.3f} overall, {sr_b:.3f} for arcs brighter than 23.5, {sr_f:.3f} fainter. By Einstein radius (all injections): {te_rec[0]:.3f} / {te_rec[1]:.3f} / {te_rec[2]:.3f} for theta_E 0.5-1.0 / 1.0-1.5 / 1.5-2.0". Cells with borrowed PSFs recover {bor:.3f} against {own:.3f}.

**Blind viewing.** Every passing real target was graded A/B/C/N on shuffled contact sheets that also held injected lenses ({finj:.0%} of round-3 panels), before the key was read, by Claude against a rubric written beforehand. Eye recall on the injections: {eb_k}/{eb_n} for arcs brighter than 23.5 and {ef_k}/{ef_n} fainter. All A grades went to injections in both rounds, so the idealised injections are recognisable as a class: the viewing was not effectively blind and eye recall is an upper bound. Combined recall (score x eye) is at most {cb_b:.2f} for arcs brighter than 23.5, {cb_all:.2f} over all injected arcs, and zero for fainter arcs.

**Known-candidate check over the whole area.** The {ncat} lens-candidate catalogues listed under known_check were downloaded whole and matched to every searched cell. Their coverage is partial: the DES and DELVE lists reach only {len(desf)} of the {nfield} searched fields, and {none6} fields ({nc6} of {c2 + c3} cells) have no entry of any list within 6 deg. Only one entry falls inside a searched cell, and its galaxy was not a target (Left out). So recall rests on injections alone; no known lens was available to recover.

## Measured

**Real grades.** Round 2: {g2['A']} A, {g2['B']} B, {g2['C']} C. Round 3: {g3['A']} A, {g3['B']} B, {g3['C']} C. Every B was zoomed. Round 3: edge-on galaxies were rejected on sight and the rest measured (w325 had already been measured in round 2 as v006). The {len(VT)} measured round-3 features other than w175 are {min(dcol):.1f}-{max(dcol):.1f} mag bluer (F087-F158) than their galaxies, but straight or bulging toward the galaxy: ridge sagittas {min(sag):.3f}-{max(sag):.3f}" where an arc centred on the galaxy would bow by {min(circ):.3f}-{max(circ):.3f}". They read as background galaxies seen edge-on, disks, rings or spiral structure. Round 2's four B's: v006 (sagitta {v6s:.3f}" against {v6c:.3f}") and v204 ({v204s:.3f}" against {v204c:.3f}") are straight; for v112 and v395 the vetting mask merges with the galaxy's own residual, so they could not be measured (judgment: a streak in the outskirts of a bright galaxy, and the blue rim of an inclined disk). Round 2 also noted v054, a C, as weak: a knotty ring at about 0.6" centred on its galaxy, which a curvature test cannot separate from an Einstein ring (judgment: a star-forming ring).

**w175, the one weak candidate.** RA {wra}, Dec {wdec}; host F158 {wm} (catalogue), {des.group(2)} (g {des.group(3)}, r {des.group(4)}, i {des.group(5)}, z {des.group(6)}, Y {des.group(7)}).
- Feature: a tangential curved band north of the galaxy spanning PA ~{pa0} deg through north to ~{pa1} deg ({fa1 - fa0} deg of azimuth). Its ridge radius falls from {r_start * sc:.2f}" to {r_end * sc:.2f}" across it, so it does not sit at one radius about the galaxy.
- Brightness from the seven-band residual (calibration checked against the catalogue's 0.8" apertures): F158 {arc[4][0]:.2f} for the main arc and {hook[4][0]:.2f} for the hook that continues down its west side, {tot158:.2f} together (both about 0.04 mag bright from the pixel-scale convention). Arc colours m - m(F158): {cols}. Galaxy (r < 1"): {gcols}. PSF/aperture floor {floor:.2f} mag.
- The arc is bluer than the galaxy by {abs(float(vsg['f062'])):.2f} mag in F062-F158 ({sg['f062'].lstrip('-')} sigma) and {abs(float(vsg['f087'])):.2f} in F087-F158 ({sg['f087'].lstrip('-')} sigma). Its largest colour step falls at F062->F087, where the galaxy's does (consistent with a similar redshift, not proof). Arc F087-F158 is {arc[1][1]:+.2f}, outside the injected colour range, so the measured recall does not strictly cover a feature like this.

**w175 tests, outcome rule written before running them** (2+ against and none for: probably not a lens; 2+ for and none against: candidate; otherwise weak). All four landed in neither column:
1. Model subtraction: residual S/N in the gap between galaxy and arc {gap:.2f} against {gctl:.2f} +- {gcse:.2f} elsewhere at the same radii; no closed ring.
2. SIS counter-image at the measured tangential stretch: the predicted counter-image would stand {ci[0][5]} sigma (clipped mask) or {ci[1][5]} sigma (wide mask) above the noise and is not seen; "against" needed 5 sigma.
3. SED: arc against hook at most {mx_hook:.1f} sigma in any colour; arc against the galaxy's outskirts at most {mx_out:.1f} sigma.
4. Catalogues: not listed anywhere; host photo-z {zp} +- {zpe} (Legacy Surveys DR8). An SIS needs {sig_te2[0]}-{sig_te[1]} km/s for the Einstein radii of test 2 at that redshift (z_s 2.5-1.5), a massive but possible galaxy; {int(nb_in)} photo-z neighbours within 30" against {nb_exp} expected.

Outcome: weak candidate. After the rule was applied, a galaxy-model residual (second cutout frame) showed a second curved residual on the SE side at {se_r0:.2f}-{se_r1:.2f}" (peak S/N {se_sn:.1f}), wrapping the core opposite the arc. Together they look like a two-armed spiral; this is a judgment call made after the tests and does not change the outcome.

## Inferred

**Expected number.** Euclid Q1 found about {exp_rate} grade-A/B lenses per deg2. Over round 3's {a3:.2f} deg2 that is about {round(e3)} before losses, and about {e3c:.0f} after the combined recall. This ignores lenses whose deflector is not on the target list, which is not quantified, so it is an upper figure. Finding none is therefore not evidence of a lens deficit; the result bounds what this search could see, not the sky.

## Confidence

The recall numbers are computed. They hold for this injection model only: a symmetric SIS, a smooth source, the stated colour range and no added noise. Eye recall is an upper bound. The verdicts on individual features (straight, spiral, ring) are judgment calls supported by the sagitta and colour measurements. Whether w175 is a lens is open.

## Left out

- **Galaxies not on the target list.** The F087 colour match needs a source within 3 px; it dropped {cl_lost:,} of {cl_n:,} catalogue rows ({cl_pct}%; rows, before removing repeats in overlapping cells) that passed every other cut. The one published candidate inside the searched area, Jacobs+2019 table 5 (CNN-selected, not visually graded) at RA {jr}, Dec {jd}, is one of them (F158 {jm}, F087 centroid {joff} px away). A non-blind look at the Roman stamp shows a face-on disk with spiral or ring structure and no clear arc.
- **Faint arcs.** The search is effectively blind to lensed arcs fainter than F158 23.5, and to lens galaxies outside the target cuts: fainter than 20.5, elongated, or within 20" of a bright star.
- **Unsearched cells.** {n_uns:,} of the {len(Call):,} program-1020 sky cells with catalogues were not fetched: they fail the depth and linear-feature rule or hold no target.
- **Round 2 recall.** Not quoted as a result: round 2's score was developed on its own cells while looking at top scorers. Round 3 used the frozen cut.
- **An earlier catalogue-only pass** (round 1) is not part of this entry.
- **Pixel scale.** The scripts assumed 0.056"/px; the catalogue WCS gives {scale}"/px. Areas, the w175 ridge radii and the SE-residual radii on this page use the WCS scale; other radii, sagittas and Einstein radii are as the scripts give them (about 2% large), and stamp fluxes are about 0.04 mag bright. Colours, S/N values and test outcomes are unaffected.

## Open questions

- A spectrum of w175's arc and host (lens and source redshifts) would settle it; so would deeper or sharper imaging of the SE residual and the hook.
- Score the galaxies lost to the colour match ({cl_lost:,} rows), the Jacobs+2019 candidate among them.
- Injections with realistic, clumpy sources and a wider colour range would make the recall less idealised.

## Reproduce

Scripts and outputs are under `{C}/`. Run from a working folder that holds the `o3/` outputs: `o3_cells.py` / `o3_cells2.py` (cells), `o3_targets.py` (targets), `o3_score.py` (score, injections), `o3_viewlist.py` and `o3_unblind.py` (blind viewing), `o3_vet.py` (vetting), the `w175_*.py` scripts (follow-up), `o3_knownrecov.py` (catalogue check), and `lens_entry.py` (this page). Pixel data are streamed from the public bucket with HTTP range requests; see data_inputs.

## Corrections

None yet.
"""
txt = "\n".join(Y) + B
assert "{" not in txt and "}" not in txt, "unfilled template brace"
open(os.path.join(REPO, "findings", ID + ".md"), "w", encoding="utf-8", newline="\n").write(txt)
open("o3/entry_numbers.txt", "w", encoding="utf-8").write("\n".join(NUM) + "\n")
print("wrote", os.path.join(REPO, "findings", ID + ".md"), len(txt), "chars;", len(CODE), "attachments; numbers log o3/entry_numbers.txt")

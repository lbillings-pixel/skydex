# Dataset K data map, volumes and staged plan

Checked 2026-12-11 against STScI's commissioning pages and against MAST and the S3 bucket themselves.
Every number below is in `outputs/phaseB/` (`geometry.txt`, `volumes.txt`, `exposures_K.csv`, `depth.json`)
or is quoted from the page named.

## 1. What Dataset K is (verified)

Sources:
- **[HC]** STScI "High-Cadence Time Series Datasets", roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets
- **[OV]** the commissioning datasets overview page
- **[CDC]** "Commissioning data considerations"
- **[MA]** the WFI imaging MultiAccum tables page
- **visits_K.csv**: identical copies linked from [HC] and [OV]; sha256 in `data/inputs.sha256`

| item | brief said | verified | source |
|---|---|---|---|
| program | PID 1083, shared with Dataset C (Orion); 3 of 43 visits | **confirmed** | [HC] |
| visits | 3 | `r0108301001001001001` (CAR-916.1), `r0108301002001001001` (CAR-916.2), `r0108301003001001001` (CAR-916.3) | visits_K.csv, MAST |
| field centre | RA 303.12, Dec −19.93 | 303.122787, −19.925675 (all three rows); PA_V3 250.038 | visits_K.csv |
| CAR-916.1 | Sep 30, F146, ~2.0 h | F146 × 24; 2026-09-30 16:20:28 – 18:24:10 UTC; **span 2.06 h**, exposure sum 1.96 h | MAST exposure times |
| CAR-916.2 | Sep 30–Oct 1, F106, ~3.9 h | F106 × 48; 20:12:56 – 00:20:32; **span 4.13 h**, exposure sum 3.92 h | MAST |
| CAR-916.3 | Oct 1, F158, ~3.9 h | F158 × 48; 02:03:53 – 06:11:29; **span 4.13 h**, exposure sum 3.92 h | MAST |
| total | 120 × 294 s | 120 exposures × 18 detectors = 2,160 detector-exposures; 294.10974 s each; **13.85 h** first start to last end; cadence 310 s; gaps 108 and 114 min between blocks | MAST |
| dithering | none | none: "obtained at the same observatory attitude without dithering"; detector corners move < 0.06″ from the first exposure to the last | [HC], MAST `s_region` |
| focus | before final focus | "before the first telescope focus adjustment and before the start of payload focus and alignment activities" | [HC] |
| attitude | 0.1 Hz, ≤ 15 mas | "a 0.1 Hz attitude oscillation with an amplitude of up to 15 mas"; negligible only "by the beginning of December" | [HC], [CDC] |
| MA table | — | **IM_294_16, number 1018** (L2 header `ma_table_id: SCI1018`) | L2 header |

**Discrepancies.**

- **Durations.** The [HC] table's 2.0 / 3.9 / 3.9 h are exposure sums. The prose's 2.1 / 4.1 / 4.1 h are
  spans. Actual spans from the exposure times are 2.06 / 4.13 / 4.13 h.
- **Alignment timing.** [HC] says all three executions came before payload alignment began. [OV] dates
  alignment to "October 1–23", and CAR-916.3 started 2026-10-01 02:04 UTC. Either way, this is pre-focus
  data.
- **Resultants (open item).** MAST and the L2 header both say `nresultants: 16`. The `read_pattern` in the
  same header lists **15** resultants (93 reads: 1,1,2,4,6,8,12,12,12,10,10,8,4,2,1), as does [MA] for table
  1018. The L1 file size (547 MB) fits 16 frames of 4096² × 2 bytes plus the reference-pixel array better
  than 15. The L1 pilot (stage 2) must read the array shape before any resultant differencing.

**Commissioning caveats** (these apply to every product, and are repeated in the README):

- taken before final focus: a sharp core (profile FWHM ≈ 0.15″) with broad wings (64–73% of the light
  within r = 2 px; noise-equivalent area 12–17 px). The catalogue `fwhm` column (0.44–0.48″) is inflated by
  the wings (`outputs/phaseB/noise_check.json`);
- the 0.1 Hz attitude oscillation;
- an ice film on the detectors;
- prompt products only (romancal 1.2.0, reprocessed);
- an engineering-style program: one pointing, no dithers;
- ramp fitting moves much of a fast mover's signal into `dumo`: the "overly aggressive jump detection"
  of [CDC], seen directly in the earlier Dataset K photometry. [CDC]'s own suggested mitigation is to use
  `data + dumo`.

## 2. Where the files are

All products are **PUBLIC**.

| product | where | files | size | notes |
|---|---|---|---|---|
| L1 ramps `_uncal.asdf` | **MAST only** | 2,160 | **1,182 GB** (547 MB each) | not on S3 |
| L2 `_cal.asdf` | S3 `roman/public/1083/L2/` and MAST | 2,160 | **463 GB** (214 MB each) | data, err, dq, `dumo`, jump indices |
| L2 `_wcs.asdf` | S3, MAST | 2,160 | 0.1 GB | header only; the first 14 KB holds all metadata |
| L4 `_cat.parquet` | S3 `.../L4/`, MAST | 2,160 (+166 skycell) | 7.8 GB | range-readable by column |
| L4 `_segm.asdf` | S3, MAST | 2,160 (+166) | 149 GB | segmentation maps |
| L3 skycell coadds | S3 `.../L3/` | 166 coadds | 53 GB | **F146 visit only**; none for F106 or F158 |
| guide-window `_gw.asdf` | **MAST only** | 54 (3 visits × 18) | 6.1 GB (128 MB each) | one per visit and detector |
| FACE `_face.asdf` | **MAST only** | 3 (one per visit) | 22 MB | attitude estimate at ~5 Hz for the whole visit |
| CRDS reference files | MAST (and CRDS) | 325 distinct | 50 GB | needed only to re-run romancal on L1 |

- **Totals:** MAST lists 15,502 files (1.86 TB); S3 holds 13,956 Dataset K keys (690 GB, last modified
  2026-12-09).
- **Per-exposure jitter in the L2 header:** `meta.guide_star` records `jitter_major` / `jitter_minor` (mas)
  and the position angle for each exposure, e.g. 11.3 / 5.7 mas for F106 exposure 6. This is cheap to
  tabulate for all 120 with range reads.
- **Tools:** `tools/mast_products.py` (MAST query, product list and S3 listing) and `tools/volumes.py`,
  both using `analyses/_common/romankit`.

## 3. Staged plan

| stage | what | data moved | disk at peak | compute | needs |
|---|---|---|---|---|---|
| 0 (done) | inventory, headers, catalogue depth, geometry, known objects | < 0.2 GB | — | minutes | — |
| 1: pilot, one detector | 120 L2 `cal` for one detector (data, dq, err, `dumo` kept, the rest dropped); FACE × 3; per-exposure jitter from headers. Template and difference images; **injections before the template is built**; recover the known objects on that detector; KBO shift-and-stack on the Phase C grid with the false-alarm controls; trail photometry of the asteroids on it | 26 GB downloaded | ~12 GB | hours, local CPU | Phase C committed first |
| 2: L1 ramp pilot | `uncal` of the pilot detector for the exposures where its brightest asteroids are, plus that detector's reference files; resultant differencing for sub-exposure positions and fluxes | ~5–10 GB + ~3 GB refs | ~13 GB | hours | romancal 1.2.0 in WSL (**not yet installed**) |
| 3: full L2 search | the other 17 detectors, one at a time, streamed and deleted after their stacks and light curves are saved | 437 GB streamed | ~26 GB | ~1–2 days local CPU (estimate below) | stage 1 passes its checks |
| 4: L1 for selected asteroids | ramps only for asteroids whose L2 light curves need them (fast-rotator candidates); about 0.55 GB per exposure | tens–hundreds of GB | — | — | stage 2 works; best done on the Roman Research Nexus or a cloud machine in us-east-1, next to the data |
| 5: follow-up | colours, distances, vetting; MPC questions | — | — | — | user's go-ahead before anything is posted |

**Compute estimate for the KBO stacks** (the dominant cost), done hierarchically:
1. **Per-block stacks** on a coarse velocity grid. One 4.1 h block needs about 0.06″/h steps, so about
   400 velocities over 0.1–1.5″/h and PA 220–300° (more for the bound-orbit controls). That is
   400 × 48 images × 16.7 Mpix ≈ 3×10¹¹ pixel-adds per detector.
2. **Combine the three block stacks** on the fine 13.8 h grid (about 0.017″/h, ~4,000 velocities):
   3 images per velocity, ≈ 2×10¹¹ per detector.

For 18 detectors this is ~10¹³ pixel-adds: hours on a GPU, about a day of local CPU. The data volume
(463 GB of L2) is the larger cost, so stage 3 streams one detector at a time.

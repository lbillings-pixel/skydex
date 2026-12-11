# Environment and calibration context

Recorded 2026-12-11. `uv.lock` pins every package; `pyproject.toml` lists the direct dependencies.

## Python stack (Windows 10, uv-managed CPython 3.12.15)

The pins listed below, plus the
shared helpers in `analyses/_common/romankit` as an editable path dependency.

| package | version |
|---|---|
| roman_datamodels / rad | 1.2.0 / 1.2.1 |
| asdf | 6.0.0 |
| astropy | 8.0.3 |
| astroquery | 0.4.12 (STScI's minimum for `MastMissions`) |
| photutils | 3.1.1 |
| crds | 14.1.1 |
| numpy / scipy / pandas / pyarrow | 2.5.5 / 1.18.1 / 3.1.2 / 26.0.1 |
| romankit | 0.1.0 (`../_common`) |

**romancal 1.2.0 and stcal are pinned for Linux only and are not installed anywhere yet.** On Windows they
need MSVC (`galsim`, `stsci-stimage`). Phase B does not need them. Stage 2 (L1 ramps) does: install uv in
WSL Ubuntu and `uv sync` this lock there.

Run everything as `uv run --no-sync python -I tools/<script>.py ...` from this folder.

## Calibration context of the Dataset K files

From the L2 `_cal.asdf` header (`r0108301002001001001_0006_wfi02_f106`) and MAST:

| item | value |
|---|---|
| calibration software | romancal **1.2.0** (file date 2026-12-05) |
| CRDS context | **roman_0104.pmap** (CRDS 14.0.6 in the pipeline) |
| SDF software / PRD | 2026.4.2 / PRDOPSRSOC-017-003 |
| MA table | IM_294_16, number 1018 (`SCI1018`); `nresultants: 16` but `read_pattern` lists 15 (see `docs/02_data_map.md`) |
| ramp fit | `likely` algorithm, jump rejection threshold 4.5 |
| reference files (WFI02 example) | gain_0067, readnoise_0059, mask_0075, distortion_0122, inverselinearity_0079, integralnonlinearity_0012, darkdecaysignal_0001 (others vary by detector; the per-detector list is in each header) |
| guide mode | WIM; guide windows on WFI02–WFI18 (not WFI01) |

# analyses/_common: shared Roman helpers (`romankit`)

Small, dependency-light helpers used by more than one analysis on this branch:

| module | what |
|---|---|
| `romankit/s3.py` | anonymous HTTPS listing, range reads, remote parquet columns and ASDF headers on `s3://stpubdata/roman/public/` |
| `romankit/mast.py` | `MastMissions(mission="roman")` exposure queries and product lists (L1 `_uncal`, `_gw`, `_face` are MAST-only) |
| `romankit/face.py` | read L1 FACE attitude files; jitter rms and the strongest 0.05–0.5 Hz term (the 0.1 Hz oscillation) |
| `romankit/horizons.py` | Horizons vectors/observer tables and JPL SB Identification with Roman (-211) as the observer |

An analysis uses it as a path dependency in its own `pyproject.toml`:

```toml
[tool.uv.sources]
romankit = { path = "../_common", editable = true }
```

Guide-window (`_gw.asdf`) pixel readers are not written yet:
no analysis has needed them.

"""romankit: small shared helpers for Roman commissioning-data analyses in skydex/analyses/.

Modules
- s3:        anonymous HTTPS access to s3://stpubdata/roman/public/ (listing, range reads, parquet columns, ASDF headers)
- mast:      MAST MastMissions(mission="roman") queries and product lists (L1 uncal, guide-window, FACE: MAST-only)
- face:      readers for L1 FACE (attitude) files and a jitter summary
- horizons:  JPL Horizons / SB Identification helpers using Roman (-211) as the observer
"""
__all__ = ["s3", "mast", "face", "horizons"]

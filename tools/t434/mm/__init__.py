# (Written by Claude for Max 2026-12-01)
"""mm: the measurement model (imputation head) version 2 as code (sprint 24, line spec).

  mm.params     per-track parameter schema (TrackParams, COLUMNS, fill_defaults)            numpy-free
  mm.head       training-time rendering in torch: core (mean, NB size) + track parameters -> NB of the
                observed overlap counts; the loss; MeasurementHead, a drop-in post-processing of a count network
  mm.render     prediction-time rendering in numpy: counts, pileup, fold enrichment, p-value (via mmlib)
  mm.calibrate  the calibrated predictive distribution: fit and application (via mmlib)

Design and evidence: notes/measurement_model_v2.md. How to plug it into miniCANDI or a scaled-up model:
scripts/mm/INTEGRATION.md. Tests: python scripts/mm/test_mm.py. Only `params` is imported here, so the numpy parts
work without torch and the torch part without scipy.
"""
from . import params  # noqa: F401
from .params import COLUMNS, TrackParams, fill_defaults  # noqa: F401

"""Epi4D build: catalogue, view recipes, reads, counts and checks (crux task t405).

Torch-free; runs on python 3.10 and 3.11 with the standard library, numpy, pandas and h5py.
Run a verb with `PYTHONPATH=tools python -m epi4d <verb> ...` (see `epi4d.__main__`).
No cluster path, account or node name belongs in this package; those live in
`configs/epi4d/<cluster>.json` (read by `epi4d.config.load`).
"""

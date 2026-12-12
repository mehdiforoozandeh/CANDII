# Runs frozen for the t399 EIC blind pass (extension counts)

Written 2026-12-03 by the t399 session, under the PI approval of 2026-12-02 (one blind prediction pass per model, two models).
Eval set: /scratch/mforooz/t399/blind/eval_tv/evalset_blind.json, a copy of /project/def-maxwl/mforooz/ONION/eval/eic_v1_2_blind_tv/evalset_blind.json retargeted onto tables /scratch/mforooz/t399/blind/tables/eic_v1_3_blind_t399.
Average: /scratch/mforooz/onion/aux/eic_v1_3_blind_t399_average.h5 (sha256 480678b83ec94e1b9c66f2fb3d594e4ef918d0c88368a1bad7773b78b5e811a7); eic_v1_3_average.h5 with its DNase-seq group rebuilt over 25 of 34 cells.

Frozen runs (the only runs that may read blind data from this eval set):
- /project/def-maxwl/mforooz/ONION/runs_t399_blind/anchor_seed0_blindavg
- resolved: /project/6014832/mforooz/ONION/runs_t399_blind/anchor_seed0_blindavg
- ckpt.pt sha256: 3d1ace0136217a56710ff03c92ad54fc6a5614ab93c21c236467fc8c0efaf42d
- Model: Average-anchored miniCANDI (avg_anchor, avg_dropout 0.3), seed 0, trained on tables eic_v1_3 training tracks (Fir runs_t399/rcp_combo_w2x_unet_ext_anchor/seed0).
- /project/def-maxwl/mforooz/ONION/runs_t399_blind/t401_seed0_blindavg
- resolved: /project/6014832/mforooz/ONION/runs_t399_blind/t401_seed0_blindavg
- ckpt.pt sha256: ca347cf39d13996ceb0c9fdb7b924b327490ca54e3269c5109b8374270da7ce7
- Model: the plain extension-count retrain (t401), seed 0 (Fir runs_t401/rcp_combo_w2x_unet_ext/seed0).

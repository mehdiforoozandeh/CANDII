# CANDII update, 2026-12-04 (artifact mirror)

Artifact: https://claude.ai/artifact/5bqe4opFmuGwBETzzyt73p
Source HTML: scratchpad copy; content summarized here.

1. ENCODE counting convention. All 2,740 EIC rows were rebuilt as table eic_v1_3 (174 GB). Each read is extended to fragment length and the MACS2 treat_pileup is read at the bin centre. Reads per bin rose from about 2.4 to about 6. The MACS2 gate gave 0 differing bins on 14 tracks. Source: results/t400/REPORT.md.
2. EIC blind. The overlap-count model predicted 59% of the observed blind signal (31% in the top 1% of bins). The extended-count model reached 86% (50%) and placed 17 of 26 (original truth) and 18 of 26 (normalized truth). Our observed blind reads, scored as an entry, also placed 17 of 26. Cause: the 2019 processing capped merged datasets at 50 M reads. With the 50 M cap, the observed-read entry placed 1 of 26 on both boards (median nMSE 3.06 to 0.535). Sources: results/t399 (exp/t399-average-anchor), results/t404/DIGEST.md.
3. Epi4D. 330 cell types, 15 assays + control, 5,420 measurements; 2-week build on Solar + Fir + Nibi; about 8,100 job-h; 30-40 TB downloads. Sources: INSTRUCTIONS/BigDataSet-Dec01.

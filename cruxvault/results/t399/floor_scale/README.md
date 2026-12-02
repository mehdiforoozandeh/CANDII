# Why the extension-count floor has a scale error on 8 validation tracks

Probe: `floor_scale_probe.py`, Fir jobs 8039695 (11 tracks, chr21) and 8040084 (C25M21, every chromosome but chr21 and chrY).
Files: `probe_chr21.tsv` and `c25_<chrom>.tsv`. The series are as follows:
- truth: the 2019 bigWig.
- pipeline_signal: our ENCODE pipeline's MACS2 signal.h5.
- ext_f64: the extended conversion of the observed extension counts.
- ext_f16_board: the same conversion on the float16 copy that the board read.
- overlap: the old conversion of the overlap counts.

Result: the conversion reproduces our pipeline's own signal track. Both differ from the truth in scale on these tracks, so the gap is in the reprocessing, upstream of count-to-p. C25M21's treatment (ENCSR806XIU) has about 3 times the read density on chr1-chr10.

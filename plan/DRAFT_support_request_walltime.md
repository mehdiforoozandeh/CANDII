# Draft support request: one-job time-limit extension on Fir

Drafted for the PI to send. Nothing has been sent. Everything below the line is drafted prose,
marked as such. Edit freely; the facts in it are measured and are listed under "Evidence" so you
can check any of them before sending.

Send to: support@tech.alliancecan.ca

---

==Subject: Request for a walltime extension above 7 days for a single long-running alignment job
on Fir (account def-maxwl)==

==Hello,==

==I would like to ask whether you can raise the time limit above the 7-day cap for one job on
Fir, under account def-maxwl, user mforooz.==

==The job is a single-threaded genome alignment step. It is one process using one core and about
150 GB of memory. We have measured its rate directly on its own input data: it needs
approximately 189 hours, and up to 206 hours if we allow for the error in our measurement method.
The 7-day cap gives us 168 hours, so we are short by roughly one day.==

==We cannot work around this, and I want to be clear that we looked before asking:==

==- The step is `bwa sampe` at version 0.7.12, which the ENCODE DNase-seq pipeline pins. That
  version has no threading option, so allocating more cores does not speed it up. We measured it
  running at 99.5% of a single core while 38 were allocated.==
==- We cannot split the input across jobs. The aligner seeds its random number generator once per
  process and consumes the stream sequentially, so changing where the input is divided changes
  which repeat copy each multi-mapping read is assigned to. The output would no longer match the
  standard pipeline, which is the point of the exercise.==
==- We cannot checkpoint and resume. Our workflow engine caches completed steps, and we have
  verified that works, but this is a single step, so an interruption restarts it from zero.==
==- The `cpupreempt` partition's 122-day limit is not reachable: submission is refused with "This
  job exceeds the maximum walltime of 7.0 days on fir". Preemption there would also prevent
  completion, since jobs on the equivalent partition survive a median of about 20 minutes.==

==A limit of 9 days would give us comfortable margin. This is one job, not a recurring need. We
are reproducing one ENCODE experiment that our project requires in order to match the training
data used by other entrants in a published benchmark, and it happens to be the single largest
sequencing library in that set.==

==I note that jobs with a 34-day limit are currently running on Fir on `cpubase_bycore_b5` under
ordinary accounts, so I believe extensions of this kind are possible. Please let me know if you
need anything further, or if there is a better way to run this.==

==Thank you,==
==Mehdi Foroozandeh==
==SFU, def-maxwl==

---

## Evidence behind each number, so you can check before sending

| Claim in the draft | Where it was measured |
|---|---|
| 189 hours needed | 1,752.1 s per million pairs over 387,382,517 pairs, measured on this library's own reads with the pipeline's own trimming tool, container, adapters and parameters. Spread 1,644 to 1,988, sd 7.9%. Total across batches agrees with the per-interval mean to 0.02%. |
| 206 hours if corrected | The same probe on a library whose true pipeline rate is known read 8.4% low, so the corrected figure is 1,913 s per million. |
| Single core of 38 | The aligner's own accounting line: `Real time: 2475.783 sec; CPU: 2460.051 sec`, 99.4–99.5% of one core. |
| No threading option | `bwa sampe` 0.7.12-r1039 has no thread flag. |
| Splitting changes the output | `srand48(bns->seed)` is called once per process and the stream is consumed sequentially in `bwa_aln2seq_core`. |
| Resumption works but does not help | Job killed at its time limit, resumed with 8 cache hits and 7 misses; a second case resumed 15 of 15. The in-flight step came back a miss, which establishes that an interruption loses that whole step. |
| 122-day limit unreachable | Dry-run submission refused at 168:01:00 and above; 168:00:00 accepted. |
| Preemption survival | All 25 preemption events in 30 days on the equivalent partition: 16 min 45 s to 1 h 13 min 51 s, median about 20 min. |
| 34-day jobs on Fir today | 444 jobs running on `cpubase_bycore_b5`, partition limit 7 days, two ordinary accounts, longest at 30 days 15 hours with zero restarts. |

## Why this matters to the project

The PI ruled that the final dataset must match exactly what other challenge entrants trained,
validated and tested on. That makes this experiment mandatory rather than optional. It is the
only one of the 34 accessibility training experiments with no route to being built under the
current limit, and every other route has been closed with a measurement rather than an
assumption.

# Precompile item 10: startup timing

Julia 1.12.6 on SGE; master host: ranhpc01-n86.ny.frbres.org. Workers ran on ranhpc01 64-CPU nodes.
Each setup had its own writable depot and the same shared dependency fallback.
All timings are seconds. Startup rows show the median of three fresh Julia processes;
the individual measurements appear below. Saving = A minus B.

| Stage | A: current main, precompile off | B: deletions, precompile on | Saving |
| --- | ---: | ---: | ---: |
| (i) `using DSGE` | 22.89 | 5.74 | +17.15 |
| (ii) `Model1002("ss104")` | 36.88 | 35.90 | +0.98 |
| (iii) 96 workers: addprocs through model build | 121.62 | 61.08 | +60.54 |
| B's one-time `Pkg.precompile()` | — | 25.50 | — |

Likelihood at the same fixed θ: bitwise identical (A=-293.84620506073134, B=-293.84620506073134).

The 96-worker median saving is at the stated roughly one-minute decision point. Paired savings were 37.31, 66.18, 60.57 s; the intervals include SGE worker allocation.

## Repeats

| Stage | A (seconds) | B (seconds) |
| --- | --- | --- |
| (i) `using DSGE` | 22.80, 22.92, 22.89 | 5.64, 5.77, 5.74 |
| (ii) `Model1002("ss104")` | 36.88, 36.36, 37.72 | 35.87, 36.71, 35.90 |
| (iii) 96 workers: addprocs through model build | 101.41, 127.26, 121.62 | 64.10, 61.08, 61.05 |

## Setup

A dependency precompile warmup: 4.30 s. B's measured one-time precompile also warms its dependencies. The worker timings include SGE worker allocation from `addprocs_frbny(96)`; workers use `--compiled-modules=existing`, as in the SMC scripts.

| Package | Commit |
| --- | --- |
| DSGE | `31c43ff3eb95c87987bf0dac0ff28f7fffcae7b8` |
| SMC | `383f64acc948edae0448fc06b35eedce035310c5` |
| ModelConstructors | `b477bd776de70c9d785b8f2230bccb7cf41abded` |
| StateSpaceRoutines | `26929eaf5f64a4fb110f1650ac2e3a41cc7706a0` |

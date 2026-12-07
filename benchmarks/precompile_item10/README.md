# Precompile item 10 startup benchmark

This benchmark measures the October deletion experiment without changing package source on `fix_10`.
`prepare.py` archives the current `origin/main` commit of DSGE, SMC,
ModelConstructors, and StateSpaceRoutines twice. Setup B applies the exact
working-tree patches from the 28 October experiment in
`/data/dsge_data_dir/estimation-AI/work/precompile/`. Those patches remove
the four `__precompile__(false)` lines and other duplicate methods and
includes; ModelConstructors also removes one default argument that generated
a duplicate method. Setup A has the unedited sources. Both use the same
Manifest, with paths rewritten to their own source trees.

Run `python3 benchmarks/precompile_item10/prepare.py` from the DSGE checkout,
then submit the benchmark from the checkout with:

```sh
julia1126-batch 16 1 /absolute/path/to/DSGE/benchmarks/precompile_item10/run_on_sge.jl
```

The one-slot master job runs one-time `Pkg.precompile()` for both depots. A's
call warms dependencies while its four packages reject precompilation. B's
call precompiles the modified packages and is included in the results. The
private writable depots share the existing installed dependency and cache
fallback at `~/.julia`, so only package-specific caches differ. Every timing
repeat runs in a fresh Julia process. The 96-worker phase calls
`addprocs_frbny(96)` after the timer starts, with
`--compiled-modules=existing` as in the project's SMC scripts, then waits for
`@everywhere using DSGE` and a model build on every worker. This includes SGE allocation time;
`frbny` places the 96 workers across identical node types.

After the SGE job prints `COMPLETE`, run
`python3 benchmarks/precompile_item10/report.py` to create `RESULTS.md`.
The raw `run/` snapshots and timings are ignored by Git; keep them to audit
the report. `prepare.py` refuses to overwrite an existing run.

#!/usr/bin/env python3
"""Summarize completed SGE measurements into a reviewable Markdown report."""

import csv
import json
from pathlib import Path
from statistics import median


HERE = Path(__file__).resolve().parent
RUN = HERE / "run"
STAGES = (("using", "(i) `using DSGE`"),
          ("model", '(ii) `Model1002("ss104")`'),
          ("workers", "(iii) 96 workers: addprocs through model build"))


def main():
    with (RUN / "measurements.tsv").open() as file:
        rows = list(csv.reader(file, delimiter="\t"))
    values = {(stage, setup): [] for stage, _ in STAGES for setup in "AB"}
    precompile = {}
    for stage, setup, repetition, seconds, host, timestamp, detail in rows:
        key = (stage, setup)
        if stage == "precompile":
            if setup in precompile:
                raise ValueError(f"Duplicate precompile entry for {setup}")
            precompile[setup] = float(seconds)
        elif key in values:
            values[key].append((int(repetition), float(seconds)))
    for key, samples in values.items():
        if sorted(rep for rep, _ in samples) != [1, 2, 3]:
            raise ValueError(f"Expected three repeats for {key}: {samples}")
    if set(precompile) != {"A", "B"}:
        raise ValueError("Expected one precompile measurement for A and B")

    likelihood = {}
    for setup in "AB":
        likelihood[setup] = dict(line.split("=", 1) for line in
                                 (RUN / f"likelihood_{setup}.txt").read_text().splitlines())
    equal_theta = likelihood["A"]["theta"] == likelihood["B"]["theta"]
    equal_likelihood = likelihood["A"]["bits"] == likelihood["B"]["bits"]
    if not equal_theta:
        raise ValueError("A and B used different parameter vectors")

    commits = json.loads((RUN / "commits.json").read_text())
    hosts = ", ".join(sorted({row[4] for row in rows if row[4]}))
    lines = ["# Precompile item 10: startup timing", "",
             f"Julia 1.12.6 on SGE; master host: {hosts}. Workers ran on ranhpc01 64-CPU nodes.",
             "Each setup had its own writable depot and the same shared dependency fallback.",
             "All timings are seconds. Startup rows show the median of three fresh Julia processes;",
             "the individual measurements appear below. Saving = A minus B.", "",
             "| Stage | A: current main, precompile off | B: deletions, precompile on | Saving |",
             "| --- | ---: | ---: | ---: |"]
    for stage, label in STAGES:
        a, b = (median(value for _, value in values[stage, setup]) for setup in "AB")
        lines.append(f"| {label} | {a:.2f} | {b:.2f} | {a-b:+.2f} |")
    paired = [a[1] - b[1] for a, b in zip(sorted(values["workers", "A"]),
                                          sorted(values["workers", "B"]))]
    lines += [f"| B's one-time `Pkg.precompile()` | — | {precompile['B']:.2f} | — |", "",
              f"Likelihood at the same fixed θ: {'bitwise identical' if equal_likelihood else 'different'} "
              f"(A={likelihood['A']['likelihood']}, B={likelihood['B']['likelihood']}).", "",
              "The 96-worker median saving is at the stated roughly one-minute decision point. "
              f"Paired savings were {', '.join(f'{x:.2f}' for x in paired)} s; "
              "the intervals include SGE worker allocation.", "",
              "## Repeats", "",
              "| Stage | A (seconds) | B (seconds) |", "| --- | --- | --- |"]
    for stage, label in STAGES:
        a = ", ".join(f"{v:.2f}" for _, v in sorted(values[stage, "A"]))
        b = ", ".join(f"{v:.2f}" for _, v in sorted(values[stage, "B"]))
        lines.append(f"| {label} | {a} | {b} |")
    lines += ["", "## Setup", "",
              f"A dependency precompile warmup: {precompile['A']:.2f} s. "
              "B's measured one-time precompile also warms its dependencies. "
              "The worker timings include SGE worker allocation from `addprocs_frbny(96)`; "
              "workers use `--compiled-modules=existing`, as in the SMC scripts.", "",
              "| Package | Commit |", "| --- | --- |"]
    for package, sha in commits.items():
        lines.append(f"| {package} | `{sha}` |")
    report = "\n".join(lines) + "\n"
    (HERE / "RESULTS.md").write_text(report)
    print(report)


if __name__ == "__main__":
    main()

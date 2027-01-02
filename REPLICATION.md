<!--
 Copyright 2026 Simone Coniglio

 This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
 International License. To view a copy of this license, visit
 http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
 Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

# Replication of the results of the paper

This page explains how to reproduce the tables and figures of the paper
*Box subdivision for multimodal design optimization: outer approximation with
cuts fitted to values and gradients* (version 2.0.0 of
`gemseo-box-subdivision`), as well as the historical studies retained from
version 1.1.0.

The manuscript lives in its own repository (`gemseo-box-subdivision-paper`).
Clone it into `paper/` (not versioned here) to regenerate its tables and
figures in place:

```bash
git clone https://github.com/SimoneConiglio/gemseo-box-subdivision-paper.git paper
```

## 1. Main study (version 2.0.0, fitted cuts)

The problems, the drivers (including `run_test2.py`, `pilots.py`, and
`dome_trial.py`, together with the standalone surrogate driver in
`benchmarks/release/`), the protocols written before the runs and the raw runs
(`*.jsonl.gz`) are in `benchmarks/integrated/` on the branch
`feat/integrated-cuts` (commit `706dfab`). They are not in the 2.0.0 release. The
protocols are `PROTOCOL3.md` for the comparison on the 32 problems, `PROTOCOL4.md`
for the ablation study, the numbers of intervals and the iterations,
`PROTOCOL.md` and `PROTOCOL2.md` for the earlier tests (Section 6.8), and
`DOMES.md` for the domes. `NOTES.md` reports the development.

| Results | Location |
|---------|----------|
| 32-problem main test, common-frame pilots, ablations, intervals, and iteration budget | `benchmarks/integrated/{families_main,families_pilots,families_origin,intervals_coarse,intervals_fine,iterations}.jsonl.gz` |
| Development ablations and package-vs-script comparison | `benchmarks/integrated/{ablation,ablation2,package,scaled_master}.jsonl.gz` |
| 52-bar dome constrained trials | `benchmarks/integrated/{domes_development,domes_test}.jsonl.gz`, `benchmarks/integrated/DOMES.md` |
| Earlier 12-function comparison (Appendix G) | `benchmarks/shards/{masters,surrogate,shifted}/` |
| Short cantilever topology optimization (Section 6.7) | `benchmarks/shards/ggp-cantilever-mna/` |

### Regenerating tables and figures from the recorded runs

The scripts are in the manuscript repository. From its root (`paper/`), with
`<study>` a checkout of this repository at `706dfab` and `<package>` a checkout of
version 2.0.0, in an environment with the package and `matplotlib`:

```bash
python scripts/families.py <study>/benchmarks/integrated
python scripts/fitted_cut.py <study>/benchmarks/integrated <package>/src
OPENBLAS_NUM_THREADS=1 python scripts/spline_cost.py <package>/src
```

| Script | Results |
|--------|---------|
| `families.py` | Tables 1, 2, 4, 5, 6 and 9, Figures 4 and 5, `data/families.json` |
| `fitted_cut.py` | Figure 3 |
| `spline_cost.py` | Table 7, `data/spline_cost.json`; the times depend on the machine |

The table of the earlier comparison on twelve functions (Table 12, Appendix G) is
written from the root of this repository:

```bash
PYTHONPATH=src:. python benchmarks/shards/masters/paper_tables.py paper/tables
```

Its numbers are those of the paper, where three methods have another name:
"outer approximation" is "OA, sensitivity cuts", "random, trust region" is "random
box near the best" and "random" is "random box". The command also writes tables
which the paper no longer includes.

## 2. Historical studies (version 1.1.0, analytic and GGP cantilever)

Two independent environments were used for the earlier 12-function analytic
studies and the short cantilever topology optimization:

- the **analytic environment**, for the analytic test problems (Rastrigin,
  Ackley, Styblinski-Tang, Griewank and the partly multimodal problem) in 2 to
  100 variables;
- the **GGP environment**, for the short cantilever, which needs FEniCS 2019.1.0
  and the code of the generalized geometry projection (GGP).

Every script resumes: each run is appended to a file as soon as it ends, so
that a job killed, or submitted again, makes only its missing runs.

| Results | Location |
|---------|----------|
| Summaries of the analytic studies | `docs/_static/*.json` |
| Runs in 10, 20 and 100 variables | `benchmarks/shards/scaled-*.jsonl` |
| Cantilever runs, one file per method | `benchmarks/shards/ggp-cantilever-mna/` |
| Masters compared: protocol, runs, reports | `benchmarks/shards/masters/` |
| Surrogate master: global methods, cantilever | `benchmarks/shards/surrogate/` |
| Shifted bounds, 10 and 20 variables | `benchmarks/shards/shifted/` |

```bash
reproduce/install-analytic.sh          # once
source .venv-paper/bin/activate
reproduce/analytic.sh figures          # LaTeX tables and analytic figures
```

```bash
reproduce/install-ggp.sh ../generalized_geometry_projection   # once
conda activate ggp-paper
reproduce/cantilever.sh ../generalized_geometry_projection figures
```

The protocols `benchmarks/shards/{masters,surrogate}/PROTOCOL.md` give the
criteria written before the runs, their outcomes and the commands.

## 3. Environments

### Analytic environment

Python 3.12 on Linux. `reproduce/requirements-analytic.txt` pins every package
of the runs, among them:

| Package | Version |
|---------|---------|
| gemseo | 6.3.3 |
| gemseo-bilevel-outer-approximation | 0.1.1 |
| gemseo-benchmark | 4.0.1 |
| ortools (CBC) | 9.15.6755 |
| scipy (HiGHS, DIRECT, SLSQP) | 1.15.2 |
| numpy | 2.3.3 |
| cma | 4.6.0 |
| egobox | 0.38.1 |

```bash
PYTHON=python3.12 reproduce/install-analytic.sh
```

creates `.venv-paper`, installs the pinned packages and this package, and runs
the unit tests.

### GGP environment

Python 3.10 with FEniCS 2019.1.0 from conda-forge, the GGP repository at commit
`c03c4c9`, which defines the preset `short_cantilever_mna`, and the packages of
`reproduce/ggp-pip-freeze.txt`. The script needs `conda`, `mamba` or
`micromamba`:

```bash
reproduce/install-ggp.sh ../generalized_geometry_projection
```

It clones the GGP repository if needed, checks out the commit, creates the conda
environment `ggp-paper` from its `environment.yml` unless it exists, and
installs into it the packages of `reproduce/ggp-pip-freeze.txt` at their
versions, over those of conda, then the GGP code and this package. The packages
matter to the last digit: with the NumPy of conda-forge instead of its wheel,
the designs differ at the twelfth digit from the second one, and the run of the
box subdivision, the same for some ten thousand designs, then reaches other
boxes and ends at $C = 82.37$ instead of $82.07$. In the environment of the
script, the designs of the run of the paper are reproduced to the last digit.

## 4. Running the historical experiments (version 1.1.0)

All the commands below apply to the historical version 1.1.0 studies (Section 2)
and are run from the root of this repository, in the environment of Section 3.
The analytic runs use every processor, one thread per run. The cantilever runs
are sequential, one process per method, four for the tunneling method.

### Analytic problems

```bash
source .venv-paper/bin/activate
reproduce/analytic.sh <step> [<step> ...]     # or: reproduce/analytic.sh all
```

| Step | Paper | Main outputs |
|------|-------|--------------|
| `baselines` | Tables of the comparison with the baselines (`tab:baselines`, `tab:tests`, `tab:profiles`), Fig. of the data profiles | `docs/_static/statistics.json` |
| `variants` | `tab:variants`, `tab:variants-all`, Fig. of the variants, and the targets of the data profiles | `docs/_static/statistics.json`, `data_profiles.json`, `confirmation_2_probes_16.json` |
| `tables` | `tab:enum`, `tab:density`, `tab:sweep`, `tab:margin`, `tab:margin-ackley`, `tab:constant`, `tab:metric`, `tab:radius`, `tab:partial`, `tab:multires`, `tab:hierarchies`, `tab:budget` | `docs/_static/paper_tables.json` |
| `review` | `tab:ablation` in two and five dimensions; reads the runs of `baselines` | `docs/_static/review.json` |
| `corrections` | the comparison of the corrections of the cuts and of the stalls (Online Resource 1, *Correction of the cuts*) | `docs/_static/corrections.json` |
| `round2` | the seeded initial design and the scaled Rastrigin functions, in the text | `docs/_static/round2.json` |
| `problems` | the comparison by class of problems (Tables 3 and 4, Online Resource 1, Section S10) | `docs/_static/problems.json` |
| `round4` | the comparison on the ten problems in two to twenty dimensions, the ablations of the master problem (`tab:ablation`) and the shifted bounds (Section 4.2, Appendix C) | `docs/_static/round4.json`, `benchmarks/shards/problems/` |
| `small` | The comparison at 500 evaluations | `docs/_static/small_budget.json` |
| `dimensions` | `tab:dimensions`, `tab:dimensions-scaled`, the screening in twenty dimensions, Fig. of the dimensions | `docs/_static/dimensions*.json`, `configurations_by_dimension.json`, `benchmarks/shards/screen-20.json`, `benchmarks/shards/scaled-*` |
| `diagnostics` | the criteria ending the runs and the validity of the repaired cuts | `docs/_static/termination_reasons.json`, `repair_diagnostics.json` |
| `figures` | The LaTeX tables and the figures from the outputs above | `paper/tables/`, `paper/figures/` |

The steps can be run in any order, except `review`, which reads the runs of
`baselines`, and `figures`, which reads the outputs of the others. Every run
records its wall-clock and processor times (`time_s`, `cpu_s`), from which the
table of the times per method is made. The per-run files are kept in
`benchmarks/.statistics/`, which is
not versioned; deleting it reruns everything from scratch. The `dimensions`
step is by far the longest, the 100-variable runs being stopped at their own
time and memory limits.

These historical version 1.1.0 analytic runs were obtained with the version
1.1.0 defaults (`adaptive_correction = "hamming"`, `stall_before_shrink = 6`,
`stall_before_stop = 20`); for the version 2.0.0 fitted-cuts study of the
current paper (where `BoxSubdivisionScenario` defaults to
`adaptive_correction = "fitted"` without a trust region), see Section 1. In one
hundred dimensions, the master problem is solved by HiGHS with at most 1000
nodes and ten minutes per solve (`benchmarks.variants.MASTER_TIME_LIMIT`); a
solve stopped at the time limit is logged with a warning. The steps were run in
four parts on separate machines
with `reproduce/run_part.sh`; the per-run files of these parts, which are not
versioned on the branch of the paper, are kept on the branches `runs/r7-a` to
`runs/r7-d`, the runs in twenty dimensions of the scaled problems being
compressed there (`scaled-20.jsonl.gz`, to be decompressed into
`benchmarks/.statistics/` before a summary is recomputed).

### Short cantilever

```bash
conda activate ggp-paper
reproduce/cantilever.sh ../generalized_geometry_projection [<method> ...]
```

| Method | Paper |
|--------|-------|
| `mma` | MMA from the initial design of the preset |
| `multistart` | MMA from the initial design, then from random poses |
| `box_low` | Box subdivision, ten intervals per pose variable |
| `box_high` | Box subdivision, two intervals per pose variable |
| `cmaes` | CMA-ES and IPOP-CMA-ES (the two runs are identical, no restart occurs) |
| `ipop_cmaes` | Same as `cmaes`, with restarts doubling the population |
| `tunneling` | Classic tunneling method, four searches at once |
| `figures` | `tab:cantilever` summary, Fig. of the designs, Figs. of the local solves run at once |

Each method stops at 56 000 designs, a design being one finite-element solve
for the compliance and its gradient. A run writes
`benchmarks/shards/ggp-cantilever-mna/<method>.json`, its log in `logs/`, written
afresh by each run, and every analysis in `<method>.cache.bin`. If a run is
interrupted, submitting it again replays the analyses already made from the
cache, with identical results, and continues. The methods are independent and
can be submitted as separate jobs. The figures need all of them.

Running a method overwrites its committed result. `git diff
benchmarks/shards/ggp-cantilever-mna` then compares the new run with the one of
the paper.

## 5. Submitting to a cluster

The scripts are plain Bash and need no scheduler. With SLURM, for example, one
job per cantilever method:

```bash
for m in mma multistart box_low box_high cmaes ipop_cmaes; do
  sbatch --job-name="$m" --cpus-per-task=1 --time=7-00:00:00 \
    --wrap="conda run -n ggp-paper reproduce/cantilever.sh $GGP_DIR $m"
done
sbatch --job-name=tunneling --cpus-per-task=4 --time=7-00:00:00 \
  --wrap="conda run -n ggp-paper reproduce/cantilever.sh $GGP_DIR tunneling"
```

and one job per analytic step, on a node of many processors:

```bash
for s in baselines variants tables review round2 round4 small dimensions diagnostics; do
  sbatch --job-name="$s" --exclusive --time=7-00:00:00 \
    --wrap="source .venv-paper/bin/activate && reproduce/analytic.sh $s"
done
```

Since every step resumes, a job that reaches its time limit is simply
submitted again.

## 6. Determinism

- **Analytic problems.** Each run is fixed by its seed: the twenty seeds of
  `benchmarks.run_statistics.SEEDS` for the analytic problems, and the seeds of
  each driver elsewhere. The master problems of the high-dimensional runs are
  solved by HiGHS with a node limit, so that their search does not depend on
  the speed of the machine, and in one hundred dimensions also with a time
  limit of ten minutes per solve, which depends on it: in the runs of the
  paper, it stopped two solves, both on the Griewank function from the starting
  point of seed 1313, each with a feasible box.
- **Cantilever.** The runs are deterministic in the GGP environment above. A
  replay from the cache reproduced each run exactly.

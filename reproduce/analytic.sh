#!/usr/bin/env bash
# Run the analytic experiments of the paper, step by step, in the analytic
# environment (reproduce/install-analytic.sh), from the root of the repository.
#
# Usage: reproduce/analytic.sh <step> [<step> ...]
#        reproduce/analytic.sh all
#
# The step dimensions can also be run in parts, on separate machines:
# dimensions-main, dimensions-scaled, screen1 to screen9 and hundred1 to
# hundred4; the summaries of its last lines then read the runs of all of them.
#
# Every step keeps its runs in benchmarks/.statistics/ or benchmarks/shards/ as
# soon as each ends, so that a step interrupted, or submitted again, resumes.
# The runs are spread over all the processors, one thread each.
set -euo pipefail
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
export PYTHONPATH=src:.

step() {
  case "$1" in
    baselines)   # Tables 6 to 8 (tab:baselines, tab:tests, tab:profiles), Fig. profiles
      python -m benchmarks.run_statistics
      python -m benchmarks.run_tunneling
      python -m benchmarks.statistics ;;
    variants)    # tab:variants, tab:variants-all, Fig. variants, and the targets
                 # of the profiles, from the five first starting points
      python -m benchmarks.run_statistics --variants
      python -m benchmarks.data_profiles
      python -m benchmarks.confirm_challenger 2 probes_16
      python -m benchmarks.statistics ;;
    tables)      # tab:enum, density, sweep, margin, margin-ackley, constant,
                 # metric, radius, partial, multires, hierarchies, budget
      python -m benchmarks.paper_tables ;;
    review)      # tab:ablation in two and five dimensions; reads the runs of the
                 # step baselines, to be run first
      python -m benchmarks.run_review ;;
    corrections) # the comparison of the two corrections of the cuts and of the
                 # stalls (Online Resource 1, Correction of the cuts)
      BENCHMARK_COMPACT_HISTORY=1 python -m benchmarks.compare_corrections ;;
    round2)      # the seeded initial design and the scaled Rastrigin functions
      python -m benchmarks.run_round2 ;;
    problems)    # the comparison by class of problems, on the added problems
      BENCHMARK_COMPACT_HISTORY=1 python -m benchmarks.run_problems ;;
    round4)      # the comparison on the ten problems, the ablations in two to
                 # twenty dimensions and the shifted bounds (Tables 1 to 3, App. C)
      BENCHMARK_COMPACT_HISTORY=1 python -m benchmarks.run_round4 ;;
    small)       # the comparison at 500 evaluations (tables/small.tex)
      python -m benchmarks.small_budget_statistics ;;
    dimensions)  # tab:dimensions, tab:dimensions-scaled, Fig. dimensions
      python -m benchmarks.run_dimensions
      for group in 1 2 3 4 5 6 7 8 9; do
        python -m benchmarks.run_screening run --group "$group"
      done
      python -m benchmarks.run_screening summary
      python -m benchmarks.run_dimensions_scaled
      for group in 1 2 3 4; do
        python -m benchmarks.run_dimension_100 run --group "$group"
      done
      python -m benchmarks.run_dimension_100 summary
      python -m benchmarks.configurations_by_dimension ;;
    dimensions-main)  # the part of the step dimensions in ten and twenty dimensions
      python -m benchmarks.run_dimensions ;;
    dimensions-scaled)  # the part on the scaled functions, in ten and twenty
      python -m benchmarks.run_dimensions_scaled ;;
    screen[1-9])  # one group of the screening in twenty dimensions
      python -m benchmarks.run_screening run --group "${1#screen}" ;;
    hundred[1-4])  # one group of the study in one hundred dimensions
      python -m benchmarks.run_dimension_100 run --group "${1#hundred}" ;;
    diagnostics) # the criteria ending the runs and the validity of the repaired cuts
      python -m benchmarks.termination_reasons
      python -m benchmarks.repair_diagnostics ;;
    figures)     # the LaTeX tables and the figures of the analytic problems
      mkdir -p paper/figures paper/tables
      python -m benchmarks.paper_baselines
      python docs/figures.py --paper
      python benchmarks/exploration_path.py \
        --json benchmarks/shards/figures/exploration-rastrigin.json \
        --out paper/figures/exploration.pdf
      python benchmarks/exploration_path.py --master surrogate \
        --json benchmarks/shards/figures/exploration-surrogate-rastrigin.json \
        --out paper/figures/exploration_surrogate.pdf
      python -m benchmarks.subdivision_figure paper/figures/subdivision.pdf ;;
    all)
      for s in baselines variants tables review corrections round2 round4 small dimensions diagnostics figures; do step "$s"; done ;;
    *)
      echo "unknown step $1" >&2; exit 2 ;;
  esac
}

[ $# -gt 0 ] || { sed -n 2,11p "$0"; exit 2; }
for s in "$@"; do echo "== $s"; step "$s"; done

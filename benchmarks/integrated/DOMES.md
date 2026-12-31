# Trial of the current outer approximation on the domes

Written before the runs which count. An earlier outer approximation was already compared on these
domes (`benchmarks/release/PROTOCOL.md`) and was not better than the multistart. This trial asks
the same of the version of the package tested by `PROTOCOL2.md` (`fix/scaled-master`), unchanged.

- Minimum mass with limits on the natural frequencies; 16, 28, 45 and 91 variables (`dome_4`,
  `dome_2m`, `dome_2`, `dome_1`); 5000, 7500, 18 000 and 31 000 analyses.
- Three ways to give the constraints: `oa_main`, `oa_sub`, `oa_elastic` (`dome_trial.py`). One is
  chosen on seeds 7001 to 7004 of the two smaller domes: the one with the lowest sum of the two
  median penalized masses. Nothing else is chosen.
- The one retained is run on seeds 9201 to 9220. The other methods are not run again: their runs
  are in `benchmarks/release/dome-confirmation.jsonl`, same seeds, budget and score.
- Two-sided Wilcoxon signed-rank test paired by seed, ties below 0.001 kg, Holm over the domes,
  5 %. It beats the multistart if it is better on at least two domes and worse on none.
- If the larger domes need more than 1500 s a run, they are left out and this is reported; Holm is
  then over the domes run.

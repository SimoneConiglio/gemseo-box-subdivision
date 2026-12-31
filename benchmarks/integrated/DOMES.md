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

## Choice, before the runs which count

`oa_elastic`. The development runs were stopped after 14 of 24, one more having passed 1500 s
(`oa_main`, `dome_2m`, seed 7002): the choice could no longer change. On `dome_4` three of the
four seeds give 161.30, 161.30 and 161.44 kg for `oa_elastic`, and 173.04 three times for
`oa_main` and `oa_sub`. On `dome_2m`, 159.91, 159.91 and 160.59 for `oa_elastic`, 160.42 and
160.34 for `oa_sub`. The lightest design known of `dome_2m`, 155.34 kg, is too close for the
missing runs to make up for the 11.6 kg of `dome_4`.

`oa_main`, the constraints in the master, is the slowest and leaves 5 to 25 feasible boxes of
about 350 on `dome_4`.

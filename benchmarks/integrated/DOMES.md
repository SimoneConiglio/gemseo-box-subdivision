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

## Outcome

40 runs of `oa_elastic`, none failed. **The criterion fails: it is better than the multistart on no
dome, and worse on none.** Worse than DIRMIN on `dome_2m`, better than CMA-ES on both, no
difference with the Gaussian process, the random boxes or the earlier outer approximation.

`dome_2` was tried once, seed 7001, and stopped at 1500 s: it and `dome_1` are left out.

DIRMIN gives one design per dome whatever the seed, so its 20 runs are one trial. On `dome_2m`
all its designs exceed the limits by 0.05 %, which the score counts as a penalty.

A run takes 108 and 457 s, against 15 and 23 s for the multistart, for the same analyses.

```text
dome_4 lightest known 161.30
  oa_elastic     20 median  161.30 mean  163.65 best  161.30 worst  173.04 within1% 16 infeasible>1e-6 0 maxviol 9e-08 t 108 cost 5000
  multistart     20 median  161.30 mean  163.06 best  161.30 worst  173.04 within1% 17 infeasible>1e-6 0 maxviol 6e-11 t 15 cost 5000
  dirmin_paired  20 median  161.30 mean  161.30 best  161.30 worst  161.30 within1% 20 infeasible>1e-6 0 maxviol 7e-12 t 16 cost 5000
  gp,frac=125    20 median  161.30 mean  162.87 best  161.30 worst  173.04 within1% 17 infeasible>1e-6 1 maxviol 2e-05 t 20 cost 4841
  tr,frac=125    20 median  161.30 mean  164.24 best  161.30 worst  173.04 within1% 15 infeasible>1e-6 0 maxviol 2e-11 t 14 cost 4841
  oa,frac=125    20 median  161.30 mean  163.65 best  161.30 worst  173.04 within1% 16 infeasible>1e-6 0 maxviol 2e-11 t 20 cost 4841
  ipop_cmaes     20 median  189.95 mean  186.36 best  162.51 worst  206.38 within1%  1 infeasible>1e-6 4 maxviol 1e-02 t 16 cost 5000
dome_2m lightest known 155.34
  oa_elastic     20 median  160.16 mean  162.14 best  155.54 worst  190.37 within1%  1 infeasible>1e-6 6 maxviol 2e-03 t 457 cost 7500
  multistart     20 median  159.91 mean  160.09 best  155.34 worst  175.40 within1%  3 infeasible>1e-6 2 maxviol 1e-03 t 23 cost 7500
  dirmin_paired  20 median  159.71 mean  159.71 best  159.71 worst  159.71 within1%  0 infeasible>1e-6 20 maxviol 5e-04 t 23 cost 7500
  gp,frac=125    20 median  159.91 mean  160.75 best  155.48 worst  175.40 within1%  1 infeasible>1e-6 4 maxviol 5e-03 t 30 cost 7221
  tr,frac=125    20 median  160.16 mean  163.82 best  157.72 worst  190.37 within1%  0 infeasible>1e-6 2 maxviol 2e-03 t 23 cost 7221
  oa,frac=125    20 median  160.16 mean  163.82 best  157.72 worst  190.37 within1%  0 infeasible>1e-6 2 maxviol 2e-03 t 32 cost 7221
  ipop_cmaes     20 median  178.57 mean  200.97 best  176.43 worst  251.81 within1%  0 infeasible>1e-6 5 maxviol 5e-05 t 23 cost 7500
multistart     dome_4: lighter 3 heavier 4 tie 13 median diff +0.00 p 0.219 | dome_2m: lighter 5 heavier 10 tie 5 median diff +0.26 p 0.167 |
dirmin_paired  dome_4: lighter 0 heavier 4 tie 16 median diff +0.00 p 0.125 | dome_2m: lighter 1 heavier 19 tie 0 median diff +0.45 p 0.001 |
gp,frac=125    dome_4: lighter 2 heavier 4 tie 14 median diff +0.00 p 0.625 | dome_2m: lighter 7 heavier 8 tie 5 median diff +0.00 p 1.000 |
tr,frac=125    dome_4: lighter 4 heavier 3 tie 13 median diff +0.00 p 1.000 | dome_2m: lighter 7 heavier 7 tie 6 median diff +0.00 p 1.000 |
oa,frac=125    dome_4: lighter 3 heavier 3 tie 14 median diff +0.00 p 0.875 | dome_2m: lighter 7 heavier 7 tie 6 median diff +0.00 p 0.875 |
ipop_cmaes     dome_4: lighter 18 heavier 2 tie 0 median diff -28.00 p 0.000 | dome_2m: lighter 20 heavier 0 tie 0 median diff -20.79 p 0.000 |
```

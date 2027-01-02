# Test of the regions chosen by the profiles, on new problems

**Status: agreed by the author on 2027-01-02, as written**, before any code or run of these problems. The
proposals of section 10 stand: H1 against `profile`, H3 against `fitted`, 20 functions in A, no problem
added. Changes since then are in section 11, dated.

## 1. Claims

The method finds directions in a few Hessians, fits a profile along each of them, places planes at the barriers of the
profiles and explores the region of the least point of the profiles, found by annealing. Since sections 12 and 13 of
`PROTOCOL3.md`, no cut nor mixed-integer master is used where the profiles predict. **A success of this test
is therefore not one of the outer approximation**, and would not be written as one.

- **H1, class A, the main claim.** The regions bring something beyond the directions and the
  profiles: the method beats `profile`, which descends from the same point without any region.
- **H2, class A.** It beats `coordinate`, a search along one direction at a time, given the same directions.
- **H3, class B.** Without the structure it looks for, it does not lose to the original algorithm
  `fitted`, whose cuts follow the axes.
- **H4, class A.** The two changes of sections 12 and 13 are an improvement: it beats the method as it was before them.

Each claim is judged and reported alone.

## 2. What is known already, all on used problems

Areas, `test3_analysis_variants.txt`. The changes were chosen after the losses on these problems were seen: the
numbers suggest the claims, are probably too favourable, and prove none.

| difference of area, 98.3 % interval | class A | class B |
| --- | --- | --- |
| to `profile` | +2.9 [+0.5, +5.6] | +0.3 [-4.0, +5.2] |
| to `coordinate-10` | +11.6 [+2.9, +20.6] | +4.2 [-12.0, +15.4] |
| to `fitted` | +63.1 [+45.2, +79.3] | +1.6 [-2.4, +5.6] |
| to `multistart`, plain | +59.6 [+39.0, +77.6] | -1.7 [-9.2, +5.3] |

The superiority on class A over the methods which do not know the directions was shown by `PROTOCOL3.md` (+44 to
+63) for the former method. It is not claimed again; their runs are made and given.

## 3. The method

`oriented-full` of `run_test3.py` at commit `4ec680e`. No setting is changed, none is tried.

The former method, for H4, is the same one at commit `82f6679`: both defects of `PROTOCOL3.md`, section 10,
fixed, without the cold sweeps nor the removal of the cuts.

## 4. Problems, none used before

10 and 20 variables. An instance draws the rotation, the shifts and the coefficients. Instances 1 to
10, generator seed 20290107, seeds 9601 to 9610 for the methods. All the methods receive the same instance and
the same first point.

### Class A: 20 sums along orthogonal directions drawn at random

Built like those of `families.py`: a shift for each direction, the optimum in the middle 80 % of the domain, a smooth
extension out of the interval which never goes below the optimum.

A1, the function along every direction:

| | | function of t | interval |
| --- | --- | --- | --- |
| 1 | `hump` | -t sin t | [0, 10] |
| 2 | `pair` | 2 cos t + cos 2t, two equal minima | [-pi/2, 2 pi] |
| 3 | `cubic` | exp(-3t) - sin^3 t, minima nearly equal | [0, 20] |
| 4 | `rational` | (t^2 - 5t + 6) / (t^2 + 1), one minimum | [-5, 5] |
| 5 | `packet` | -cos(5t) exp(-t^2 / 4) | [-5, 5] |
| 6 | `rings` | -sin(4t) / (4t) | [-5, 5] |
| 7 | `logs` | cos(6 ln t) + t / 10 | [0.5, 10] |
| 8 | `crests` | -ln(1.05 + sin 4t) + t^2 / 10, sharp barriers | [-4, 4] |
| 9 | `slits` | ln(1.05 + sin 4t) + t^2 / 10, sharp wells | [-4, 4] |
| 10 | `washboard` | sin 3t + 0.15 t | [0, 10] |
| 11 | `lorentz` | minus 6 Lorentzians: places in [0, 1], half widths in [0.01, 0.06], depths in [0.3, 1], drawn | [0, 1] |
| 12 | `knots` | natural cubic spline through 9 equidistant heights drawn in [0, 1] | [0, 1] |

A2, half of the directions, drawn at random, being convex quadratics with curvatures drawn:

| | | function of t | interval |
| --- | --- | --- | --- |
| 13 | `quartic` | (t^2 - 1)^2 + c t, c drawn in [-0.5, 0.5] | [-1.8, 1.8] |
| 14 | `stairs` | (t - 0.24 sin 4t)^2, one minimum and flat steps | [-4, 4] |
| 15 | `barriers` | t^2 plus 4 Gaussians: places in [-1, 1], widths in [0.03, 0.12], heights in [0.2, 1], drawn | [-1, 1] |
| 16 | `inverse` | sin(8 / t) + 0.2 t | [0.4, 3] |
| 17 | `adsorb` | t^-12 - 2 t^-6 + 0.3 cos 6t, a high wall at one end | [0.85, 4] |
| 18 | `steps` | t^2 / 10 plus 5 terms h tanh(8 (t - c)): c in [-3, 3], h in [-1, 1], drawn | [-4, 4] |
| 19 | `bessel` | J0(t) | [0, 25] |
| 20 | `fresnel` | minus the integral of sin(pi u^2 / 2) from 0 to t | [0, 5] |

`rational` and `stairs` have a single minimum along a direction: nothing is to be gained there from regions, and they
are kept on purpose. `adsorb` has a wall, the kind of range which misled the annealing before section 12.

### Class B: 10 problems which are not such sums

B1, mathematical:

1. `mixture`: the centers of 5 and 10 Gaussians in the plane, fitted by likelihood to 200 points.
2. `sensors`: the places of 5 and 10 sensors in the plane, from exact distances between near ones and to 4 anchors.
3. `phase`: a signal of 10 and 20 values, from the modulus of its Fourier transform at 4 times as many frequencies.
4. `charges`: 5 and 10 equal charges on a sphere, two angles each (Thomson). Expected to be easy, and kept.

B2, from engineering, analytic gradients:

5. `laminate`: the angles of the 10 and 20 plies of half a laminate, the smoothed least buckling load over several modes.
6. `dampers`: the stiffness and damping of 5 and 10 tuned masses on a beam, the smoothed maximum of the response over a band.
7. `arm`: the angles of a planar arm of 10 and 20 links which reaches a point between obstacles.
8. `path`: a path by 5 and 10 points between smooth obstacles, its length plus their cost.
9. `packing`: 5 and 10 unequal disks, the smoothed side of a square around them plus their overlaps.
10. `ladder`: the inductances and capacitances of a ladder filter, the mean error to a wanted response.

The data of each are drawn by instance. A function of B is divided by its standard deviation over 1000
random points, so that one tolerance can be used.

### Class C: coupled sums, no verdict

`hump` and `lorentz`, plus products of neighbouring rotated variables which carry 5 and 20 % of the variance.

### Checks, before any method is run

A problem is discarded only if its gradient disagrees with finite differences by more than 1e-4, relative, or if its
optimal value is wrong; never for a result, nor for being easy or hard. What this section leaves
open (loads, obstacles, band, weights) are fixed in the code of the problems, committed before any run and not
changed after.

Optimal values: for A, one variable at a time on a fine grid; zero for `sensors` and `phase`, whose data are exact; for
`charges`, the published energies, reached by local searches. Otherwise the best value found by any method or by a multistart of
100 000 calls made *after* all the runs. No global optimum is claimed for these.

## 5. Methods

2500 calls, one for a value and one for a gradient, those which find the directions included.

| method | directions | use |
| --- | --- | --- |
| the method of section 3 | found | |
| `profile`, with the same cold sweeps | found, the same | H1 |
| `coordinate`, 10, 20 and 40 samples per side | found, the same | H2 |
| `fitted`, the original algorithm | axes | H3 |
| the former method | found, the same | H4 |
| the former method with the cold sweeps only (`e7d08ae`) | found, the same | no verdict: which change acts |
| the method, the true directions given, class A | given | no verdict: the cost of finding them |
| `multistart`, `dirmin_paired`, plain and scaled SLSQP; `ipop_cmaes` | none | no verdict |

`coordinate` is compared in the version with the largest area **on the test**, which favours it. `gpseq` is
left out: it is the most expensive, and was 51 points behind on class A.

Information: the method, `fitted` and `profile` use every value and every gradient they paid for. The
rivals of H1, H2 and H4 have the same directions as the method.

## 6. Criteria

A run is solved within 1e-4 max(1, |f*|) of the optimal value where it is known, and within 0.01 of the best
value known otherwise (a hundredth of the standard deviation of the function). The main measure is the area
under the data profile, linear in the calls (`analyse_test3.measure`); the second one is the share of runs solved.

Differences are paired by instance. The interval comes from a bootstrap over the *functions* (20 in A, 10 in B), their
dimensions and instances together, at 98.75 % since four claims are made.

- **H1, H2 and H4** hold if the interval of the area excludes 0 in favour of the method, the area is larger on at least 14
  functions of 20, and the lower end for the runs solved is above -5 points.
- **H3** holds if the lower end of the interval of the area is above -5 points.

A claim is *refuted* if an interval lies wholly on the wrong side (of 0 for the area in H1, H2 and H4; of -5 for the
runs solved, and for the area in H3), and *inconclusive* otherwise. Inconclusive is not a success and is not written as one.

Chances that a claim holds, drawn again from the runs of section 2 with the sizes of this test (500 draws):

| | effect as seen | half of it | none |
| --- | --- | --- | --- |
| H1, 20 functions | 76 % | 22 % | 1 % |
| H1, 30 functions | 87 % | 25 % | 0 % |
| H2, 20 functions | 74 % | 39 % | 1 % |
| H3, 10 functions | 77 % | | |
| H4, 20 functions | 97 % | 1 % | 0 % |

The effects seen being chosen after the fact, the middle column is not pessimistic: **H1 may well end inconclusive**.
Non-inferiority to a plain multistart on class B would hold with a chance of 14 % only. It is not claimed, but its interval
is given next to H3 and in any summary: if the multistart is the better one there, it is said.

Always reported: a table by function and dimension for every method; A1, A2, B1 and B2 apart; the share of calls spent in
regions and in full descents; how often the directions were kept, how far from the true ones and at what cost; the
computing times.

## 7. What each outcome would mean

- H1 holds: the regions are worth keeping, as regions of the profiles, not as cuts.
- H1 is inconclusive or refuted: `profile`, the simpler method, is the one to propose. No further change is then tried on these
  problems to save the regions.
- H2 fails: the profiles themselves bring nothing beyond the directions.
- H3 fails: the method is to be used only where the structure was found.
- H4 fails: the two changes cured the functions on which they were found, and no more.

## 8. Safeguards

- The code, the problems, the analysis and the checks of section 4 are committed before the first run. The analysis is
  tried on invented rows only.
- No score is read before all the runs are done. Every run spends its budget or reaches a known optimum; this is checked
  first. A run that stops early is counted as it is, and reported.
- A run over 1800 s is repeated once, then counted as not solved. A crash is counted as not solved.
- A defect found during the runs is written in section 11 before any score is read. A defect found
  afterwards leaves the verdict as it is; the corrected scores are given apart.
- Runs are written to a file and resumed from it, one thread each, on frozen copies of the code.
- Where the profiles do not predict, the masters have a limit of time, so that two runs of the same code may differ (seen on
  `chirp_skewed`). All the methods run on the same machine at the same load, four runs at a time, and the
  masters stopped by their limit are counted.

## 9. Cost, and what the test will not say

400 runs per method in A, 200 in B, 80 in C. From the times of the former test on 4 cores (method: 5 to 15 s in A, about
50 s in B; `fitted` 8 s; the others 5 s or less), about 2 to 3 h for all the methods, then the long multistarts. The
times of the problems of B are not known.

- Class A has, by construction, the structure the method looks for. Nothing here says how often it is met. Class
  B2 is too small to say it.
- The one-variable functions were chosen by the one who wrote the method, knowing what it does. Two without
  any gain to expect and one with a wall are there for this reason, which lessens the bias and does not remove it.
- No statement is made beyond 20 variables, nor for topology optimization.

## 10. For the author to decide, before the protocol binds

1. The main claim: H1 against `profile`, as proposed.
2. H3 against `fitted`, with the multistart given without a verdict; or against both, with little chance to hold.
3. The number of functions in A: 20, or 30, for a slightly better chance on H1.
4. Problems to add to B2, or to put in their place, closer to the author's applications.

## 11. Amendments

2027-01-02, 19:43 CET, before any run of the test:

- Files: `families4.py` (problems), `check_families4.py` (checks), `run_test4.py` (runs), `reference4.py` (long
  multistarts), `analyse_test4.py` (analysis, tried on invented rows). What section 4 left open is in the first file.
- Each version of the method is the file `axes/oriented.py` of its commit: nothing else differs between them.
- `knots`: heights are drawn again when the least point is an end of the interval, where the function has no
  smooth extension above its minimum.
- `charges`: an instance changes the seed of the methods only. `sensors`: one without neighbour is tied to the closest anchor.
- The functions of class C are divided by their standard deviation too, for the same tolerance.
- In A, a function of one variable has the same formula in every direction except `lorentz`, `knots`, `quartic`, `barriers`
  and `steps`, whose coefficients are drawn for each direction.
- Checks of section 4 passed by every problem: gradients within 2e-5 of finite differences, known optima attained and
  nothing lower found. The energies of `charges` are reached by local searches, 6.474691 and 32.716949.
- Seen during these checks: local searches often reach the best value on `phase`, `charges`, `laminate` and `stairs`. They are
  easy, and kept as section 4 says.
- All the methods were started on an instance which is not in the test (number 11), to see that they run; no
  score was read.
- Seen on that instance, on the times and the calls only: where the problem is not solved, the method now explores one region at
  a time, each for about 8 calls and one annealing of 1 s or more, so that a run can take several minutes. It
  is slow, not endless. Nothing is changed; the limit of 1800 s of section 8 applies.

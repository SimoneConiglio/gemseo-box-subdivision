<!--
Copyright 2026 Simone Coniglio

This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
International License. To view a copy of this license, visit
http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

# gemseo-box-subdivision

[![PyPI](https://img.shields.io/pypi/v/gemseo-box-subdivision)](https://pypi.org/project/gemseo-box-subdivision/)
[![PyPI - Python Version](https://img.shields.io/pypi/pyversions/gemseo-box-subdivision)](https://pypi.org/project/gemseo-box-subdivision/)
[![PyPI - License](https://img.shields.io/pypi/l/gemseo-box-subdivision)](https://www.gnu.org/licenses/lgpl-3.0.en.html)
[![CI](https://github.com/SimoneConiglio/gemseo-box-subdivision/actions/workflows/ci.yml/badge.svg)](https://github.com/SimoneConiglio/gemseo-box-subdivision/actions/workflows/ci.yml)
[![Documentation](https://github.com/SimoneConiglio/gemseo-box-subdivision/actions/workflows/docs.yml/badge.svg)](https://simoneconiglio.github.io/gemseo-box-subdivision/)

gemseo-box-subdivision is a [GEMSEO](https://gemseo.org) plugin for the study of
optimization algorithms.

## Paper, talk and video

| material | link |
|----------|------|
| Manuscript (PDF) | [main.pdf](https://github.com/SimoneConiglio/gemseo-box-subdivision-paper/blob/main/main.pdf) |
| Slides of the talk (HTML) | [index.html](https://simoneconiglio.github.io/gemseo-box-subdivision-talk/presentation/index.html) |
| The method on one slide (PowerPoint) | [one-pager.pptx](https://github.com/SimoneConiglio/gemseo-box-subdivision-talk/raw/main/presentation/one-pager.pptx) |
| Narrated video (MP4, 27 min) | [box_subdivision.mp4](https://simoneconiglio.github.io/gemseo-box-subdivision-talk/video/box_subdivision.mp4) |
| Code, documentation and experiments | [gemseo-box-subdivision](https://github.com/SimoneConiglio/gemseo-box-subdivision) |

## Installation

```shell
pip install gemseo-box-subdivision
```

Python versions 3.10 to 3.13 are supported. GEMSEO and
[gemseo-bilevel-outer-approximation](https://pypi.org/project/gemseo-bilevel-outer-approximation/)
are installed as dependencies.

## Documentation

**<https://simoneconiglio.github.io/gemseo-box-subdivision/>**

| page | contents |
|------|----------|
| [Methodology](https://simoneconiglio.github.io/gemseo-box-subdivision/algorithm/methodology.html) | bi-level problem, surrogate, fitted cuts, classic cuts, trust region, extensions |
| [Implementation](https://simoneconiglio.github.io/gemseo-box-subdivision/algorithm/implementation.html) | architecture, components and their verification |
| [Usage](https://simoneconiglio.github.io/gemseo-box-subdivision/algorithm/usage.html) | selection and choice of the master, configuration of each construction, application to a new problem |
| [Results](https://simoneconiglio.github.io/gemseo-box-subdivision/algorithm/benchmark.html) | comparison of the masters and with global optimization methods, application to topology optimization |
| [Conclusion](https://simoneconiglio.github.io/gemseo-box-subdivision/algorithm/conclusion.html) | summary, limitations and further work |

## Method

The package implements box subdivision, a bi-level method for multimodal
nonlinear problems. The design space is divided into a Cartesian grid of boxes,
which turns the choice of a region into a categorical variable: a mixed-integer
master selects a box from the results of the boxes already solved, and a local
solver solves the problem within it.

```python
from gemseo_box_subdivision import BoxSubdivisionScenario

scenario = BoxSubdivisionScenario(
    [objective_discipline], "f", design_space, n_subdivisions=10
)
scenario.execute()
```

### Masters

The settings select the master:

```python
from gemseo_box_subdivision import (
    BoxSubdivisionSettings,
    SurrogateBoxSubdivisionSettings,
    SweptBoxSubdivisionSettings,
)

# A Gaussian process over the values of the boxes, the default.
SurrogateBoxSubdivisionSettings()
# The outer approximation with cuts fitted to every value and gradient computed.
BoxSubdivisionSettings(adaptive_correction="fitted")
# The classic outer approximation, with a swept or a given convexity margin.
SweptBoxSubdivisionSettings()
BoxSubdivisionSettings(convexity_margin=80.0)
```

- The **surrogate** learns the value of each box and solves next the boxes
  minimizing its lower confidence bound. It requires a feasible design in every
  box.
- The **fitted cuts** replace the slopes of the outer approximation by those of
  models fitted to every value and gradient computed in the boxes, and run local
  descents between the boxes. They suit an objective close to a sum of functions
  of one variable.
- The **classic outer approximation** uses the post-optimal sensitivity of each
  box. It is needed with several levels, and is used by default where boxes may
  have no feasible design.

See [Selection of the
master](https://simoneconiglio.github.io/gemseo-box-subdivision/algorithm/usage.html#selection-of-the-master)
for an example of each and for the choice between them.

The scenario performs the assembly: it chains the mapping before the objective,
builds the design space from the same subdivision, names the variables of the
master, selects the formulation and sets the trust region.

## Results

No master is the best on every problem.

The fitted cuts were compared on 32 new problems in about ten and twenty variables,
with $2500$ evaluations, five seeds and claims written before the runs. Runs solved,
in percent:

| method | separable | slight coupling | rotated | other | mean |
|--------|-----------|-----------------|---------|-------|------|
| fitted cuts | 100 | 76 | 20 | 60 | 64 |
| search one variable at a time | 96 | 78 | 1 | 60 | 59 |
| surrogate, the default | 68 | 58 | 13 | 64 | 50 |
| DIRMIN | 31 | 38 | 6 | 55 | 33 |
| multistart | 9 | 18 | 5 | 64 | 24 |
| IPOP-CMA-ES | 8 | 13 | 9 | 13 | 10 |

On average they are better than every other method but the search one variable at
a time, over which no advantage is shown. On the last family, without separable
structure, no advantage is shown over a multistart either. See [Fitted
cuts](https://simoneconiglio.github.io/gemseo-box-subdivision/algorithm/benchmark.html#fitted-cuts).

Masters compared on twelve analytic functions, with the same boxes, ten intervals
per variable, $2500$ evaluations and twenty seeds, i.e. $240$ runs per dimension:

| master | optima, 10 variables | optima, 20 variables |
|--------|----------------------|----------------------|
| surrogate, the default | 189 | 152 |
| RBFOpt | 150 | 107 |
| random box of the trust region | 60 | 19 |
| classic outer approximation | 44 | 6 |

Against global optimization methods on ten functions, the surrogate reaches the
global minimum in $154$ and $131$ runs of $200$, against at most $80$ and $81$ for
DIRMIN, the best of them. The advantage is smaller when the bounds are shifted,
and some methods are then better on one function per dimension.

The results depend strongly on the number of intervals, and ten are favourable to
these functions. On the short cantilever of the GGP package, a problem with $108$
variables, the surrogate obtains the lowest compliance, $81.4$, but two runs with
random boxes give $82.0$ and $82.4$: no advantage can be claimed. See the
[results].

[results]: https://simoneconiglio.github.io/gemseo-box-subdivision/algorithm/benchmark.html

## Main settings of the classic outer approximation

Two settings have no default value that transfers between problems. The fitted
cuts use neither of them:

```python
from gemseo_box_subdivision import BoxSubdivisionSettings

BoxSubdivisionSettings(
    convexity_margin=80.0,  # absolute, in the units of the objective
    trust_region_radius=2,  # in number of changed components
)
```

`convexity_margin` protects the outer-approximation cuts against the
non-convexity of a multimodal problem. Without protection, which is the default
of the GEMSEO master, the cuts are invalid: the master converges after two or
three sub-problems and reports success far from the optimum. The settings select
one of the two available mechanisms and disable the other.

`trust_region_radius` is the number of components a candidate box may change,
all intervals having the same weight. It should be small: a radius equal to the
diameter of the design space fails on Rastrigin in five variables, and no trust
region gives worse results.

### Swept convexity

Since the margin is absolute, it has to be calibrated for each problem. The
master already probes a ladder of trust-region radii at each iteration, one per
parallel point; the same probes can evaluate a ladder of convexity values, the
low rungs proposing neighbouring boxes and the high rungs distant boxes, and a
probe that proposes no new box is moved to the next rung. This is configured by a
separate settings class, which requires an upper bound or no value at all:

```python
from gemseo_box_subdivision import SweptBoxSubdivisionSettings

SweptBoxSubdivisionSettings()
```

Without a value, the bound is computed during the run from the spread of the
objective over the boxes already solved, multiplied by a headroom factor of ten.

On Rastrigin and Ackley, whose objectives differ in scale by a factor of four,
this reaches the optimum from all starting points on both problems, which no
single margin does. The sweep is implemented in the master through the settings
`convexity_sweep_points` and `convexity_sweep_max`; for master versions that do
not implement it, the package performs it from outside. See
[annex C](https://simoneconiglio.github.io/gemseo-box-subdivision/algorithm/tuning.html#swept-convexity).

## Extensions

The same scenario supports the extensions of the method, each addressing a case
where a flat subdivision is not applicable:

```python
# Subdivide the variables the objective is multimodal in, at a density each.
BoxSubdivisionScenario([d], "f", space, n_subdivisions={"x_1": 10, "x_2": 4})

# A resolution of 4 ** 2 per component, on 4 * 2 binaries per variable.
BoxSubdivisionScenario([d], "f", space, n_subdivisions=4, levels=2)
```

`refine_deep`, `refine_two_levels` and `refine_frontier` build hierarchies that
refine a box instead of subdividing the whole space finely.

## Replication of the paper

[REPLICATION.md](REPLICATION.md) explains how to install the environments and
run the scripts that reproduce every table and figure of the paper. The
manuscript lives in its own repository,
[gemseo-box-subdivision-paper](https://github.com/SimoneConiglio/gemseo-box-subdivision-paper).

## Development

```shell
git clone https://github.com/SimoneConiglio/gemseo-box-subdivision.git
cd gemseo-box-subdivision
python -m pip install tox tox-uv
tox -e py3.12       # tests
tox -e check        # pre-commit hooks
tox -e doc          # documentation, into docs/_build/html
tox -e benchmark    # algorithm benchmarks
```

See [CONTRIBUTING.md](CONTRIBUTING.md).

## Bugs and questions

Please use the
[GitHub issue tracker](https://github.com/SimoneConiglio/gemseo-box-subdivision/issues).

## Contributors

- Simone Coniglio

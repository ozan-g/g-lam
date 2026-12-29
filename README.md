# g-lam

**A fast, robust solver for Lambert's problem, with exact first- and second-order derivatives.**
It handles zero and multiple revolutions, returns every solution, solves batches with vector
instructions, and can estimate the error of each answer. C++, C, Python and MATLAB interfaces.

Lambert's problem asks: which two-body orbit takes you from position **r1** to position **r2** in
time **t**? It is the inner loop of mission design: porkchop plots, flyby-sequence searches,
rendezvous targeting, initial orbit determination. g-lam answers it in about 0.1 µs, to the
accuracy the double-precision inputs allow.

```python
import geelam
v1, v2 = geelam.solve([5000, 10000, 2100], [-14600, 2500, 7000], tof=3600, mu=398600)   # km, s
```

![g-lam 2.0 at a glance](docs/figures/at_a_glance.png)

**New in 2.1:** the C library and the Python package read the answer directly from a table instead of iterating. On an Apple M2, against 2.0, that is
30–50% fewer CPU cycles per call and 1.5–2.7 times the batch throughput: [docs/version_2_1.md](docs/version_2_1.md). The C++ headers and the
MATLAB interface still use the 2.0 solver, and so do all comparisons with other solvers below.

## What g-lam is, and what it is not

**It is** a general-purpose double-precision solver for the classical problem: two-body,
single conic arc. It covers:
- zero and multiple revolutions, with both branches, every solution up to a given M, and
  existence queries;
- exact derivatives of (v1, v2) with respect to (r1, r2, t), to first and second order, for
  gradient-based optimisation;
- an estimate of the error of each answer;
- prograde and retrograde motion, and any consistent units (tested over magnitudes from 1e-100 to 1e100).

**How it compares.** Version 2.0 was compared with 17 other solvers, for speed and accuracy, with
the same inputs and compiler flags ([docs/results_v2.md](docs/results_v2.md)); how they were chosen:
[docs/solver_survey.md](docs/solver_survey.md).
- **Speed.** On one Apple M2 core, on all 54 timing sets, it is the fastest of the solvers timed that solve the whole set, built with
  Clang or with GCC. With Clang the next fastest takes 1.12–2.15 times as long. Solvers that decline problems are not ranked: with nearly
  coincident endpoints ivLam1 and ivLam2 return sooner, but they leave 69% of the problems unsolved.
- **Accuracy.** It is the only solver tested with no error above 1e-8 on any set, including 2.6 million
  problems constructed from known orbits. It has the smallest median error on 52 of 57 sets and the smallest largest error on 34.
  On the other 23 sets its largest error is at most 8.3e-13, too small to matter in practice.
- **Robustness.** Counting only errors that rounding of the inputs cannot explain, EXCALI
  (Abdelkhalik lab, 2026) is level with it on the 2.6 million problems: neither has any. The measurements for both are
  in [docs/results_v2.md](docs/results_v2.md).

Where another solver is better: [docs/limitations.md](docs/limitations.md) §5.

**It is not:**
- a perturbed-dynamics, low-thrust or multi-leg trajectory tool (it supplies the conic arcs);
- an extended-precision solver;
- flight-qualified software.

It has been compared for speed with other solvers on one CPU so far (Apple M2). On x86-64, 2.0 was timed
only against 1.0: 11–39% less time per call. The accuracy of version 1.0 has also been checked on
x86-64 Windows: the same 2.73 M problems, with GCC and Clang ([results/windows_github](results/windows_github/README.md)).

## Install

```bash
git clone https://github.com/ozan-g/g-lam.git && cd g-lam
python -m pip install .                 # Python package (needs a C++17 compiler; ~10 s)
```

- **Python:** `import geelam`. The distribution is called `g-lam`; the import name is `geelam`
  because `glam` on PyPI is an unrelated package.

- **C++:** header-only, `#include <glam/lambert.hpp>`. With CMake: `find_package(glam)` →
  `glam::glam`.
- **C:** shared library `glam::glam_c`, header `glam/glam_c.h`.
- **MATLAB / GNU Octave:** `cd matlab; glam_build`.

Details, CMake options and troubleshooting: [docs/install.md](docs/install.md).

## Quick start

**Python**
```python
import geelam

v1, v2 = geelam.solve(r1, r2, tof, mu=398600.4418)                 # zero revolutions
v1, v2 = geelam.solve(r1, r2, tof, mu, M=2, branch="short")        # 2 revolutions, short-period branch
for s in geelam.solve_all(r1, r2, tof, mu, Mmax=10):               # every solution
    print(s.M, s.branch, s.v1)
print(geelam.max_revolutions(r1, r2, tof, mu), geelam.minimum_tof(r1, r2, M=3, mu=mu))
v1, v2, J, H = geelam.sensitivities(r1, r2, tof, mu, order=2)      # J: 6x7, H: 6x7x7, exact
err = geelam.error_estimate(r1, r2, tof, v1, v2, J)                # upper estimate of the relative error
V1, V2, status = geelam.solve(R1, R2, TOF, mu)                     # n problems at once, all cores; mu, M, ... may be arrays
s1, s2, l1, l2 = geelam.solve_both(r1, r2, tof, mu, M=2)           # both solutions with 2 revolutions at once
```

Errors raise `geelam.NoSolutionError`, `geelam.InvalidInputError` and so on, with clear messages.

**C++**
```cpp
#include <glam/lambert.hpp>
glam::Result s = glam::solve({5000, 10000, 2100}, {-14600, 2500, 7000}, 3600.0, 398600.0);
if (s) use(s.v1, s.v2); else std::puts(glam::to_string(s.status));
```

**C**
```c
#include <glam/glam_c.h>
int st = glam_solve(r1, r2, tof, mu, 0 /*prograde*/, 0 /*M*/, GLAM_LONG_PERIOD, v1, v2);
```

**MATLAB**
```matlab
[v1, v2] = glam_solve([5000; 10000; 2100], [-14600; 2500; 7000], 3600, 398600);
```

Conventions, status codes and the full API: [docs/usage.md](docs/usage.md). Tutorials:
[examples/](examples/README.md), including an Earth–Mars porkchop plot and gradient-based
transfer optimisation with the exact derivatives.

## Evidence

Version 2.0 on one Apple M2 core, Clang. Every set and solver: [docs/results_v2.md](docs/results_v2.md); raw results: [results/v2/](results/v2).

| | g-lam 2.0 | g-lam 1.0 | best other solver |
|---|---|---|---|
| zero-rev, typical problems, ns per solve | **89** | 111 | ivLam1 115 (68 MB table), Izzo 146 |
| Earth–Mars porkchop, ns per solve | **78** | 92 | ivLam1 89, Izzo 136 |
| both multi-rev solutions, M = 1 / 20 / 1000, ns | **202 / 171 / 169** | 287 / 248 / 246 | 369 ConfluentContour / 365 Izzo / 362 Izzo |
| batch, typical problems, million per second, 1 / 8 threads | **27.7 / 122.6** | 8.6 / 34.9 | no like-for-like measurement ([why](docs/version_2.md)) |
| solve + first derivatives, ns | **263** | 258 | ivLam2 288 |
| Python batch, ns per problem, one / four threads | 39 / 12 | 112 / 33 | |
| worst error, 1 M constructed zero-rev problems | 8.4e-14 | 5.0e-14 | **2.2e-14** Fastlambert |
| worst error, 2 M constructed multi-rev solutions | **7.3e-13** | 7.3e-10 | 5.4e-10 Izzo |
| worst error, 163,849 near-singular zero-rev problems | **1.7e-13** | 4.8e-5 | 1.8e-5 Fastlambert |

Charts: [docs/figures.md](docs/figures.md). Some documents below still discuss the 1.0 campaign; they say so at the top and
point to the 2.0 tables.

- **What is new in 2.1, and what its checks found:** [docs/version_2_1.md](docs/version_2_1.md).
- **What changed in 2.0, what was rejected, whose ideas:** [docs/version_2.md](docs/version_2.md).
- **Validation:** [docs/validation.md](docs/validation.md). 2.6 million problems constructed from
  known orbits, with independent 50-digit references and per-problem conditioning floors.
- **Why it is faster and more robust:** [docs/ablation.md](docs/ablation.md). Each of the
  eight design components is switched off in turn.
- **Fair comparison:** [docs/benchmark_fairness.md](docs/benchmark_fairness.md).
  - Same harness, same compiler (also an all-GCC build), interleaved timing.
  - Fidelity checks of every port.
- **Against the published solvers, paper by paper:** [docs/literature_check.md](docs/literature_check.md).
  What each paper claims, what was measured here, and where g-lam is behind.
- **Why the other solvers fail:** [docs/failure_analysis.md](docs/failure_analysis.md).
- **Outside the fitted tables:** [docs/generalisation.md](docs/generalisation.md).
- **Mission scenarios:** [docs/scenarios.md](docs/scenarios.md). Porkchops, NEA and comet
  rendezvous, the 'Oumuamua intercept, moon tours, cislunar, LEO debris, GEO.
- **Independence of the references:** [docs/reference_independence.md](docs/reference_independence.md).
- **Derivatives:** [docs/sensitivities.md](docs/sensitivities.md).
- **The method:** [docs/tof_formulation.md](docs/tof_formulation.md) and
  [docs/solver_design.md](docs/solver_design.md).
- **The T_min > Mπ bound:** [docs/tmin_bound.md](docs/tmin_bound.md).

## When it is worth using

For a single transfer between well-separated points, most established solvers are good enough, Izzo's among them.
g-lam is meant for the cases where that is not so:
- searches that solve millions of problems;
- optimisers that need exact derivatives;
- geometries where other solvers can fail or lose accuracy: transfer angles near 0°, 180° or 360°, nearly coincident
  endpoints, very short or long flights, many revolutions.

The speed comparisons with other solvers were made on one computer, an Apple M2. On x86-64, 2.0 has only been timed against 1.0.

## Check it yourself

```bash
python -m pip install ".[test]"
python -m pytest tests/python        # 3,248 high-precision reference cases, API, threads
python -m geelam.validate --n 20000    # fresh problems from known orbits, 50-digit references
```

[docs/independent_validation.md](docs/independent_validation.md) is written for someone who has
never met the authors. It has a claims ledger: every claim, its evidence, and the command that checks it.
To reproduce the full benchmark, see [docs/reproducing.md](docs/reproducing.md).

## Status

Version 2.1.0, released on 29 December 2026. CI tests every push on:
- Linux (GCC, Clang), macOS and Windows (MSVC);
- Python 3.9 and 3.13 (Linux), 3.12 (macOS, Windows);
- GNU Octave;
- address, undefined-behaviour and thread sanitizers.

**Not yet independently validated:** every result here was produced by the author. Checking it
is welcome; [docs/independent_validation.md](docs/independent_validation.md) shows how.
Questions: [Discussions](https://github.com/ozan-g/g-lam/discussions). Bug reports, contributions, and corrections from authors
of the solvers compared here: [CONTRIBUTING.md](CONTRIBUTING.md).

[CHANGELOG.md](CHANGELOG.md) lists the changes. Known limitations and open verification items
are in [docs/limitations.md](docs/limitations.md).

Developed in a private repository. Result files that name a
development commit are traced to this release in [docs/code_versions.md](docs/code_versions.md).

## Citing, licence, third-party code

Please cite with [CITATION.cff](CITATION.cff).

**Licence:** [Apache License 2.0](LICENSE). Copyright 2026 Ozan Güven, the original author.
Anyone may use, modify and redistribute g-lam, including commercially. Redistributions must keep
the copyright notices and the [NOTICE](NOTICE) file, which credits the original author, and must
mark any files they changed.

The library contains no third-party code. It does use other people's ideas: the formulation of Lancaster,
Blanchard and Izzo, rewrites by Gooding, Kahan's exact difference of products, applied to r1 × r2 as in
[Fastlambert](https://github.com/lundeen06/fastlambert), reading the solution from a table as in Russell's ivLam, double-double arithmetic after Dekker and Knuth, and
a time-of-flight term from an outside contributor ([docs/version_2.md](docs/version_2.md) §7). The benchmark harness uses other solvers under their
own licences: [THIRD_PARTY.md](THIRD_PARTY.md).

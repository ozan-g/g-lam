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

![g-lam 2.1 at a glance](docs/figures/at_a_glance.png)

**New in 2.1:** g-lam reads the answer directly from a table instead of iterating: in C, C++, Python and MATLAB/Octave, on Linux, macOS and Windows.
On an Apple M2, against 2.0, that is 30–50% fewer CPU cycles per call and 1.5–2.7 times the batch throughput:
[docs/version_2_1.md](docs/version_2_1.md). In C++ the tables come with one line of CMake; without it the headers work alone, at the speed of 2.0.

**What the tables cost:** 8 MB in the library file, made in advance (nothing is computed when a program starts). They are read into memory as they are used: a
million typical problems touch 0.9 MB, and 90% of them 0.45 MB, which fits in most L2 caches. g-lam keeps its lead when other data competes for the cache; only a single solve after everything has been pushed
out to main memory is slower than without tables (about 2.0–2.5 instead of 1.4–1.9 µs). Measured on an Apple M2: [docs/table_memory.md](docs/table_memory.md).

**Check that they are in use** before timing anything:
```bash
python -c "import geelam; print(geelam.version(), geelam.uses_tables())"     # 2.2.1 True
```
In C++ `glam::uses_tables()`, in C `glam_uses_tables()`, in MATLAB `glam_mex('tables')`.

## What g-lam is, and what it is not

**It is** a general-purpose double-precision solver for the classical problem: two-body,
single conic arc. It covers:
- zero and multiple revolutions, with both branches, every solution up to a given M, and
  existence queries;
- exact derivatives of (v1, v2) with respect to (r1, r2, t), to first and second order, for
  gradient-based optimisation;
- an estimate of the error of each answer;
- prograde and retrograde motion, and any consistent units (tested over magnitudes from 1e-100 to 1e100).

**How it compares.** Version 2.1 was compared with 13 other solvers in one run, on the same inputs ([docs/results_v2_1.md](docs/results_v2_1.md));
how they were chosen: [docs/solver_survey.md](docs/solver_survey.md). Everything was timed on one Apple M2 core, one problem per call.
- **Newer version not measured.** EXCALI was changed on 30 December 2026 (8662799), after these measurements. Its authors report 16–23% less time per `excali_solve` call on an Apple M1 Pro, and it can now return first derivatives. We have not measured that version,
  so its times below are those of the version of 22 December.
- **Speed.** Through the C library it is the fastest of the solvers that solve the whole set, on all 14 timing sets. The next fastest takes 1.7–2.5 times as long
  without complete revolutions. With them it is EXCALI, which takes 1.7 times as long, both solvers called once per solution. (Who needs both solutions can get them
  from g-lam in one call, in under half the time of its two.) The C++ headers
  without the tables are slower but keep the lead, by at least 1.1 times. With nearly coincident endpoints ivLam1 returns slightly sooner, but it leaves 69% of the problems unsolved.
- **Accuracy.** It is the only solver tested with no error above 1e-8 on any set, including 2.6 million problems constructed from known
  orbits. It has the smallest largest error on 46 of 57 sets and the smallest median error on 42; the differences on the others are at rounding level.
- **Robustness.** Counting only errors that rounding of the inputs cannot explain, EXCALI (Abdelkhalik lab, 2026) is level with it on the 2.6 million problems:
  neither has any. So is Fastlambert on the 1.46 million without complete revolutions, the kind it solves.
- **Not compared:** batch speed. EXCALI, ConfluentContour, ivLam and Fastlambert have batch modes too, and Fastlambert's fastest needs AVX-512, which
  this computer does not have. Several older methods were tested through ports, not their authors' own programs ([docs/benchmark_fairness.md](docs/benchmark_fairness.md)).

Where another solver is better: [docs/limitations.md](docs/limitations.md) §5.

**It is not:**
- a perturbed-dynamics, low-thrust or multi-leg trajectory tool (it supplies the conic arcs);
- an extended-precision solver;
- flight-qualified software.

It has been compared for speed with other solvers on two computers: an Apple M2, and a PC with an AMD Ryzen 5 5500
([docs/results_ryzen.md](docs/results_ryzen.md)). No Intel processor has been measured. The accuracy of 2.1.1 has also been checked on x86-64 Windows, on the
same reference sets, with Microsoft's compiler, Clang and GCC ([results/windows_github](results/windows_github/README.md)).

## Install

```bash
git clone https://github.com/ozan-g/g-lam.git && cd g-lam
python -m pip install .                 # Python package (needs a C++17 compiler; ~10 s)
```

- **Python:** `import geelam`. The distribution is called `g-lam`; the import name is `geelam`
  because `glam` on PyPI is an unrelated package.

- **C++:** `#include <glam/lambert.hpp>`. With CMake: `find_package(glam)`, then link `glam::tables`
  (the solver with its tables, fastest) or `glam::glam` (headers only).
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

Version 2.1, C library, on one Apple M2 core. Every set and solver: [docs/results_v2_1.md](docs/results_v2_1.md); raw results: [results/v21/](results/v21).

| | g-lam 2.1 | g-lam 2.0 (today: C++ headers without the tables) | best other solver |
|---|---|---|---|
| zero-rev, typical problems, ns per solve | **59** | 89 | ivLam1 115 (68 MB table; g-lam's: 8 MB), EXCALI 130, Izzo 146 |
| Earth–Mars porkchop, ns per solve | **52** | 77 | ivLam1 88, EXCALI 109, Izzo 135 |
| both multi-rev solutions, M = 1 / 20 / 1000, ns, one call per solution | **186 / 188 / 188** | not timed | EXCALI 319 / 318 / 317 |
| the same, both from one call (`solve_both`; EXCALI has no such call) | **85 / 86 / 86** | 202 / 171 / 168 | ivLam2 393 / 382 / 380, Izzo 379 / 363 / 362 |
| batch, typical problems, million per second, 1 / 8 threads | **39 / 164** | 27 / 118 | no like-for-like measurement ([why](docs/results_v2_1.md)) |
| solve + first derivatives, ns | **263** (as 2.0) | 263 | ivLam2 288 |
| Python batch, ns per problem, one / four threads | **26 / 8** | 39 / 12 | |
| worst error, 1 M constructed zero-rev problems | **1.2e-14** | 8.4e-14 | 2.2e-14 Fastlambert |
| worst error, 2 M constructed multi-rev solutions | **7.3e-13** | 7.3e-13 | 5.4e-10 Izzo |
| worst error, 163,849 near-singular zero-rev problems | **1.7e-13** | 1.7e-13 | 1.8e-5 Fastlambert |

Charts: [docs/figures.md](docs/figures.md). The current tables in the documents below are written from the result files by a program (`tools/doc_tables.py`), so that they stay current.

- **What is new in 2.1, and what its checks found:** [docs/version_2_1.md](docs/version_2_1.md).
- **What changed in 2.0, what was rejected, whose ideas:** [docs/version_2.md](docs/version_2.md).
- **Validation:** [docs/validation.md](docs/validation.md). 2.6 million problems constructed from
  known orbits, with independent 50-digit references and per-problem conditioning floors.
- **What each part buys:** [docs/ablation.md](docs/ablation.md). The library is built without one part at a time.
- **At the edges of the tables,** accuracy and time: [docs/generalisation.md](docs/generalisation.md) §5. **Memory and cache:** [docs/table_memory.md](docs/table_memory.md).
- **Attempts to break it:** the error estimate was never exceeded in a search of 219,592 problems aimed at it (largest true error / estimate: 0.53;
  [docs/error_estimate.md](docs/error_estimate.md)), and the derivatives were attacked at the same places ([docs/sensitivities.md](docs/sensitivities.md)).
- **Fair comparison:** [docs/benchmark_fairness.md](docs/benchmark_fairness.md).
  - Same harness, same compiler, interleaved timing.
  - Fidelity checks of every port.
- **Against the published solvers, paper by paper:** [docs/literature_check.md](docs/literature_check.md).
  What each paper claims, what was measured here, and where g-lam is behind.
- **Why the other solvers fail:** [docs/failure_analysis.md](docs/failure_analysis.md).
- **Where the tables end:** [docs/generalisation.md](docs/generalisation.md).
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

The speed comparisons with other solvers were made on two computers. On each, g-lam was the fastest on all 14 timing sets among the solvers that solve at least
99% of the set: 1.7 to 3.7 times faster than the next one on an Apple M2, 2.0 to 4.2 times on an AMD Ryzen 5 5500 ([docs/results_ryzen.md](docs/results_ryzen.md)).
For first derivatives alone ivLam2 was slightly faster on the Ryzen in one of two builds. Other processors may differ, and so may newer versions of the other solvers (EXCALI has one, see above).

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

Version 2.2.1. CI tests every push on:
- Linux (GCC, Clang), macOS and Windows (MSVC);
- Python 3.9 and 3.13 (Linux), 3.12 (macOS, Windows);
- GNU Octave (Linux);
- address, undefined-behaviour and thread sanitizers.

**Made with AI assistance.** g-lam was built by me, Ozan Güven, with extensive help from Anthropic's Claude in the code, tests, benchmarks
and documentation. I try to be as careful and correct as I can: answers are checked against high-precision references, the tests run on every
change, and the bugs and limits I know of are written down. Even so, nothing here asks to be taken on trust: the
[validator](docs/independent_validation.md) shares no code or formulation with the solver, and the commands above run it.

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

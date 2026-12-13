# g-lam

**A fast, robust solver for Lambert's problem, with exact first- and second-order derivatives.**
It handles zero and multiple revolutions and returns every solution, with C++, C, Python and
MATLAB interfaces.

Lambert's problem asks: which two-body orbit takes you from position **r1** to position **r2** in
time **t**? It is the inner loop of mission design: porkchop plots, flyby-sequence searches,
rendezvous targeting, initial orbit determination. g-lam answers it in about 0.1 µs, to the
accuracy the double-precision inputs allow.

```python
import geelam
v1, v2 = geelam.solve([5000, 10000, 2100], [-14600, 2500, 7000], tof=3600, mu=398600)   # km, s
```

![g-lam 1.0 at a glance](docs/figures/at_a_glance.png)

## What g-lam is, and what it is not

**It is** a general-purpose double-precision solver for the classical problem: two-body,
single conic arc. It covers:
- zero and multiple revolutions, with both branches, every solution up to a given M, and
  existence queries;
- exact derivatives of (v1, v2) with respect to (r1, r2, t), to first and second order, for
  gradient-based optimisation;
- prograde and retrograde motion, and any consistent units (tested over magnitudes from 1e-100 to 1e100).

**How it compares.** We compared it with ten published solvers in one harness, with the same
compiler and the same flags, and then with ten more in a wider survey of open solvers
([docs/solver_survey.md](docs/solver_survey.md)):
- **On one Apple M2 core** it was the fastest on typical problems. Among solvers with no
  failures on a given test set, it was the fastest on every set and at every revolution count,
  except for three zero-revolution sets under clang where ivLam1 is 2–10% faster (below).
- **It had no failures beyond the conditioning floor of the inputs.** We tested 2.6 million
  problems constructed from known orbits, plus 64,000 classic benchmark cases and 10
  mission-scenario families. No other solver in the main comparison managed this. A later
  search aimed at the solver's own thresholds found one defect in a corner those sets missed
  (nearly coincident endpoints at a near-parabolic time: no answer returned); it is fixed
  ([docs/failure_analysis.md](docs/failure_analysis.md) §4). In the
  survey, one new solver also had no failures, on the 74,584 stress-set problems and on the
  full 2.6 M: EXCALI (Abdelkhalik lab, 2026, version 0.1, no licence yet). Against it, g-lam
  takes 0.47–0.61 of the time on zero-revolution problems (0.87 with nearly coincident
  endpoints) and 0.60–0.77 on multi-revolution problems. Its worst errors are smaller (5.0e-14
  against 5.7e-9 on the 1 M typical zero-revolution problems, 7.3e-10 against 1.8e-9 on the 1 M
  multi-revolution ones), and it provides derivatives, which EXCALI does not.

On that evidence it is a strong *default* for two-body Lambert problems, but **not "best in
every case"**. On a few narrow cases another solver is slightly better: under clang, ivLam1
is 2–10% faster on near-parabolic, near-0° and near-180° transfers (zero-revolution only, with a
68 MB table), and Gooding is marginally more accurate on one porkchop. These are
listed in [docs/limitations.md](docs/limitations.md) §5.

**It is not:**
- a perturbed-dynamics, low-thrust or multi-leg trajectory tool (it supplies the conic arcs);
- an extended-precision solver;
- flight-qualified software.

It has been timed on one CPU so far (Apple M2). Its accuracy has also been checked on x86-64
Windows: the same 2.73 M problems, with GCC and Clang ([results/windows_github](results/windows_github/README.md)).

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
V1, V2, status = geelam.solve(R1, R2, TOF, mu)                     # n problems at once, all cores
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

All timings come from one Apple M2 core, measured before the fix above (it changes them by −6% to
+2.2%). Each links to the document, script and raw result
file that produced it. More charts, all regenerated from the result files by
`tools/make_figures.py`: [docs/figures.md](docs/figures.md).

![Speed against robustness](docs/figures/speed_vs_failures.png)

![g-lam and EXCALI, the two solvers with no failures](docs/figures/vs_excali.png)

| | g-lam | best other solver (which) |
|---|---|---|
| zero-rev, typical problems, ns per solve (clang / GCC) | **111 / 106** | ivLam1 115 / 115 (68 MB table, zero-rev only); Izzo 146 / 150 |
| multi-rev, both solutions, ns per call (M = 1…100,000) | **246–287** | Izzo 361–379; ivLam2 381–407 |
| median / worst relative velocity error, 1 M constructed zero-rev problems | 3.3e-16 / 5.0e-14 | Gooding 3.2e-16 / 1.9e-13 |
| problems with error beyond max(1e-8, 10κ) or unsolved (2.6 M constructed problems, 3.7 M solutions) | **0** | Izzo 103,154. Among zero-rev-only solvers: Avanzini 42,541 of 1.46 M |
| the same, survey of ten further solvers (74,584 stress-set problems; [docs/solver_survey.md](docs/solver_survey.md)) | **0** | EXCALI 0, also 0 of the 2.6 M (196 ns typical, against g-lam's 111); next ConfluentContour 1,874, lamberthub's Thorne 1,530 of 52,000 zero-rev |
| solve + first / + first and second-order derivatives, ns | **258 / 854** | ivLam2 288 / 1,337 |
| derivative accuracy vs 60-digit finite differences (55,000 solutions): median J / H, failures | 7e-16 / 2e-15, 0 failed | ivLam2 8e-16 / 2e-15, 3,457 failed or declined |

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

Version 1.0.0 (release candidate). Tested in CI on:
- Linux (GCC, Clang), macOS and Windows (MSVC);
- Python 3.9–3.13;
- GNU Octave;
- address, undefined-behaviour and thread sanitizers.

**Not yet independently validated:** every result here was produced by the author. Checking it
is welcome; [docs/independent_validation.md](docs/independent_validation.md) shows how.
Bug reports and contributions: [CONTRIBUTING.md](CONTRIBUTING.md).

[CHANGELOG.md](CHANGELOG.md) lists the changes. Known limitations and open verification items
are in [docs/limitations.md](docs/limitations.md).

Developed in a private repository; this is the first public release. Result files that name a
development commit are traced to this release in [docs/code_versions.md](docs/code_versions.md).

## Citing, licence, third-party code

Please cite with [CITATION.cff](CITATION.cff).

**Licence:** [Apache License 2.0](LICENSE). Copyright 2026 Ozan Güven, the original author.
Anyone may use, modify and redistribute g-lam, including commercially. Redistributions must keep
the copyright notices and the [NOTICE](NOTICE) file, which credits the original author, and must
mark any files they changed.

The library contains no third-party code. The benchmark harness uses other solvers under their
own licences: [THIRD_PARTY.md](THIRD_PARTY.md).

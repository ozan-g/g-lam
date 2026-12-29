# Benchmark fairness: which code, which settings, which compiler

> **Measured with g-lam 1.0.** Version 2.0 changed the solver core; the same
> tables for 2.0, next to 1.0 and every other solver, are in [results_v2.md](results_v2.md).

This document answers the questions a reviewer will ask about the comparison itself:
- Are the competitors the real algorithms?
- Are they configured fairly?
- Were they compiled the same way?
- Is the timing method biased?

## 1. Solvers compared

| name in tables | algorithm | code used | language | licence |
|---|---|---|---|---|
| g-lam | this work | `include/glam/` | C++ | Apache-2.0 |
| izzo | Izzo (2015) | line-by-line port of ESA kep3/pykep 3 `lambert_problem.cpp` (`src/baselines/izzo_lean.hpp`); same guesses, iteration, tolerances and TOF switching, without the library's allocation overhead | C++ | MPL-2.0 (original) |
| gooding | Gooding (1990) | line-by-line port of VLAMB/XLAMB/TLAMB (`src/baselines/gooding_full.hpp`) | C++ | BSD-3 (via the Fortran Astrodynamics Toolkit) |
| ivlam2 | Russell (2022), ivLam 2.41 | author's code, Zenodo 10.5281/zenodo.5196639 | Fortran | GPL-3.0 |
| ivlam1_hires | Russell (2019), ivLam 1.06, hi-res zero-rev coefficients (68 MB) | author's code, Zenodo 10.5281/zenodo.3479924 | Fortran | GPL-3.0 |
| arora_fat | Arora & Russell (2013) | Fortran Astrodynamics Toolkit port (J. Williams) | Fortran | BSD-3 |
| mcelreath | McElreath, Down, Majji (2025) | C++ port of lamberthub `mcelreath2025` (`src/baselines/classic.hpp`) | C++ | GPL-3.0 (port is a derived work) |
| vallado | Vallado (2013) Alg. 58: universal variables, Newton plus bisection | C++ port of **Vallado's own** `lambertuniv` (CelesTrak/fundamentals-of-astrodynamics, commit 8605af6) | C++ | AGPL-3.0 (derived work) |
| battin | Battin's method, Vallado (2013) Alg. 61 | C++ port of **Vallado's own** `lambertbattin` and `lambhodograph` | C++ | AGPL-3.0 (derived work) |
| avanzini | Avanzini (2008) | C++ port of lamberthub `avanzini2008` | C++ | GPL-3.0 (derived work) |
| gauss | Gauss (1809) | C++ port of lamberthub `gauss1809` | C++ | GPL-3.0 (derived work) |

The GPL and AGPL ports live only in `src/baselines/` (benchmark harness). They are never linked
into g-lam's library, and are distributed under their original licences, not Apache-2.0 (SPDX
headers; texts in `LICENSES/`; `THIRD_PARTY.md`).

## 2. Changes made to competitor code, and why
The same changes were applied to every port:
- **Transfer angle from atan2(|r1×r2|, r1·r2)** instead of acos(r1·r2/(R1R2)). The acos form
  loses accuracy near 0, π and 2π, and it belongs to the wrapper, not to any of these
  algorithms. The same was done for Gooding: the toolkit's acos wrapper had been the cause of
  Gooding's apparent failures.
- **Failures return a status** instead of raising.

Per-solver changes:

| solver | change | effect on the comparison |
|---|---|---|
| McElreath | (1) The parabolic short-cut tolerance is atol 0, rtol 1e-14, not lamberthub's default atol 1e-5, which returns the parabola for any TOF within 1e-5 of it. (2) `snap()`: tiny real or imaginary residues (relative 1e-13) are removed from the complex iterate and from α. | (2) is **required for a faithful port**. NumPy keeps exact signed zeros on the imaginary axis, so sqrt(α) stays on the principal branch. std::complex leaves about 1e-18 residues whose sign flips the branch, and without snap() 22% of the main set fails. The iteration tolerance keeps the authors' rule min(rtol, 1e-10). |
| Vallado | Run in his native units (km, s, Earth μ, distance unit 6778 km) with his original 1e-7 s TOF tolerance and 40-iteration cap. The 180° threshold of 0.2 km is expressed relative to sqrt(R1R2). | Vallado's starting guess, psi = (ln t[s] − 9.61)/0.109, is tuned for Earth orbits in seconds. Measured failure rate on the main set: 26% in canonical units, **8% in native LEO units**. The harness uses the better configuration. |
| Battin | Vallado's code. `lambhodograph` needs an input velocity to fix the orbit normal at 0° and 360°; the prograde normal is used instead. | lamberthub's `battin1984` was **not** used: it has sign errors in u = B/(2(sqrt(1+B)+1)) and in the continued fraction K(u), and converges to wrong solutions (errors about 1e-3). This was confirmed bit for bit against the original Python, below. |
| Avanzini | Velocities from Lagrange coefficients of the converged orbit, not lamberthub's elements-to-state conversion. Tolerances atol 0, rtol 1e-14. | Mathematically identical and cheaper, so it can only favour Avanzini. |
| Gauss | The final f-dot uses the textbook −1/R1 − 1/R2; lamberthub has −1/R1 − 1/R1, a typo that corrupts v2 whenever R1 ≠ R2. atol 1e-14. | Fixes a bug in Gauss's favour. Gauss's method is valid only for small transfer angles and fails on most sets regardless. |
| Gooding | atan2 transfer angle (see above); iteration caps, since the original loops forever on NaN input. | — |
| Izzo | none (faithful port; faster than the library) | — |
| ivLam 1 and 2 | none; author's defaults (ivLam1: default single fixed step). Two source patches needed to compile with gfortran: an Intel-only format string, and a DOS end-of-file byte. | **[O]** Russell builds with Intel Fortran; gfortran may be slower. |

## 3. Fidelity of the ports
`validation/fidelity_lamberthub.py` runs the original lamberthub Python, with numba replaced by a
no-op shim, against the C++ ports on the same cases with the same tolerances
(`build/dump_classic`).
- **Main set:** per-case errors and iteration counts agree. For example, McElreath takes 3
  iterations in both, and the errors agree to rounding level.
- **Hard sets** (300 cases each): counts of "both ok", "both fail", "port-only fail" and
  "Python-only fail".

| set | Avanzini (port-only / Python-only fail) | McElreath | Gauss |
|---|---|---|---|
| hyperbolic | 0 / 0 | 1 / 0 | 0 / 0 |
| nearpara | 0 / 0 | 22 / 32 | 0 / 34 |
| near180 | 0 / 0 | 0 / 3 | 0 / 0 |
| nearsame | 0 / 92 | 74 / 3 | 3 / 33 |

- **Python-only failures** come from lamberthub's acos transfer angle; the ports use atan2.
- **McElreath.** Near the parabola the differences go both ways (22 port-only failures, 32 Python-only), which points
  to rounding sensitivity of the complex iteration. On nearly coincident endpoints they do not (74 against 3): there the port
  fails more often than the Python original, and the cause has not been established.
- **McElreath's own code was not run.** The port and this check both start from lamberthub's Python version, not from the
  authors' MATLAB code (File Exchange #181322). A difference between those two would not show up here.

**[O]** For nearsame, McElreath's failure count should be quoted as a range covering both
implementations.

## 4. Compilers
Two complete builds use the same harness and the same solver sources (`build_same.sh`):

| build | C++ solvers (g-lam and all C++ ports) | Fortran solvers (ivLam1, ivLam2, Arora toolkit) | harness |
|---|---|---|---|
| `same_clang` | Apple clang 21, -O3 -mcpu=native | gfortran 16.2, -O3 -mcpu=native | clang |
| `same_gcc` | **GCC g++ 16.2, -O3 -mcpu=native** | **gfortran 16.2, -O3 -mcpu=native** | clang |

- In `same_gcc`, every solver is compiled by GCC 16.2 with identical flags.
- The C++ solvers sit behind a C interface (`src/bench/kernels.cpp`), so every solver pays the
  same indirect-call overhead.
- The harness stays on clang because conda-forge's g++ for macOS uses the system libc++, and
  calls from GCC code into that library's std::string are miscompiled (a measured ABI
  mismatch). The solver kernels use only header-inline numerics, which are unaffected. The
  GCC kernels give the same accuracy tables as clang.
- An LLVM Fortran compiler (flang) is not available for macOS arm64 on conda-forge, so an
  all-LLVM build is not possible on this machine.

## 5. Timing method
- **One process, one case array.** Each repetition runs every solver over all cases, with the
  solver order freshly shuffled per repetition. This removes order effects and thermal-drift
  bias on the fanless M2.
- **The first repetition is a discarded warm-up.** Reported figures are the minimum, median
  and interquartile range of the per-repetition ns per call.
- **Cases in random order** (the worst case for branch prediction, the same for everyone).
  Mission-scenario grids are additionally timed in their natural sequential order
  (`docs/scenarios.md`).
- **Load.** Before each timing block the script waits for a 1-minute load average below 4 (at
  most 20 minutes; a block that starts under load is logged, `validation/run_timing_same.sh`).
- **Single core.** Multi-thread throughput is reported separately.

## 6. Memory footprint (relevant to "it's faster because of big tables")

| solver | precomputed data |
|---|---|
| g-lam | 69 KB zero-rev guess table + 14 KB x_M table + 51 KB branch table (float32) = **134 KB**, compiled in |
| ivLam1 (hi-res, zero-rev only) | 68 MB, loaded from disk |
| ivLam1 (0–10 revolutions) | 930 MB |
| ivLam2 | 1.0 MB coefficient file |
| all other solvers | none |

## 7. Speed results (Apple M2, one performance core)

`results/timing_same_m2.csv`, produced by `validation/run_timing_same.sh` and rendered by
`tools/report_tables.py timing`. Each cell is the median ns per call over the repetitions. The
fastest solver per set is in bold. g-lam has no error beyond max(1e-8, 10κ) on any of these sets.
Gooding has none on the zero-rev sets and up to M = 20, but fails 89–100% of the problems at
M ≥ 100 (`results/accuracy_all_m2.csv`).

**Measured before the 29 November 2026 fix** (`docs/failure_analysis.md` §4); not rerun since.
A direct old/new comparison on the same sets: under clang the fixed g-lam is 2–6% faster on
zero-rev sets, level on near0 and near360, and about 1% faster on multi-rev. Under GCC it is
level or about 1% faster, except nearpara (+2.2%) and longtof (+1.8%)
(`results/hunt/hunt_fix_verification_20261129.txt` §5). No ranking below changes by this margin.

### Clang 21 (Apple), all C++ solvers; Fortran solvers built with gfortran 16

| set | g-lam | Izzo | Gooding | ivLam2 | ivLam1 | McElreath | Arora (toolkit) | Avanzini | Vallado | Battin | Gauss |
|---|---|---|---|---|---|---|---|---|---|---|---|
| main | **111** | 146 | 292 | 172 | 115 | 810 | 223 | 1380 | 516 | 1074 | 55510 |
| hyperbolic | **97** | 99 | 247 | 171 | 127 | 2251 | 680 | 1459 | 899 | 765 | 37217 |
| nearpara | 107 | 154 | 327 | 164 | **96** | 2506 | 285 | 1863 | 425 | 967 | 50676 |
| longtof | 95 | 168 | 280 | 192 | **84** | 796 | 303 | 1162 | 1240 | 1526 | 16396 |
| near180 | 111 | 138 | 267 | 175 | **109** | 812 | 212 | 1051 | 457 | 1101 | 7899 |
| near0 | 111 | 147 | 284 | 177 | **107** | 831 | 220 | 3085 | 605 | 867 | 32437 |
| near360 | **101** | 148 | 283 | 168 | 104 | 924 | 234 | 2756 | 523 | 1110 | 65162 |
| nearsame | 174 | 172 | 256 | 96 | **57** | 3081 | 721 | 3066 | 1192 | 1534 | 32061 |
| mrev1 | **287** | 379 | 666 | 393 | — | 2079 | — | — | — | — | — |
| mrev5 | **251** | 365 | 650 | 384 | — | 2056 | — | — | — | — | — |
| mrev20 | **248** | 362 | 647 | 382 | — | 2058 | — | — | — | — | — |
| mrev100 | **247** | 362 | 705 | 381 | — | 2073 | — | — | — | — | — |
| mrev1000 | **246** | 361 | 1502 | 381 | — | 2045 | — | — | — | — | — |
| mrev100000 | **246** | 361 | 86568 † | 407 | — | 2039 | — | — | — | — | — |

† Gooding's VLAMB takes the total angle and finds M by subtracting 2π once per revolution. At
large M that loop is nearly all of the time: with M passed in directly, the same solver takes about
650 ns at every M from 100 to 100,000. The entries from mrev100 up include the loop.

### GCC 16 (g++ and gfortran), every solver

| set | g-lam | Izzo | Gooding | ivLam2 | ivLam1 | McElreath | Arora (toolkit) | Avanzini | Vallado | Battin | Gauss |
|---|---|---|---|---|---|---|---|---|---|---|---|
| main | **106** | 150 | 283 | 173 | 115 | 807 | 224 | 1426 | 561 | 1177 | 55928 |
| hyperbolic | **88** | 105 | 236 | 171 | 128 | 1795 | 678 | 1539 | 889 | 848 | 37265 |
| nearpara | **94** | 161 | 278 | 164 | 96 | 2463 | 285 | 1961 | 480 | 1052 | 51097 |
| longtof | 94 | 173 | 271 | 195 | **80** | 831 | 301 | 1231 | 1345 | 1647 | 16527 |
| near180 | **105** | 142 | 255 | 175 | 110 | 806 | 211 | 1110 | 497 | 1214 | 7964 |
| near0 | **105** | 151 | 276 | 176 | 106 | 847 | 220 | 3258 | 668 | 983 | 32695 |
| near360 | **95** | 152 | 267 | 168 | 104 | 948 | 234 | 2923 | 561 | 1235 | 65662 |
| nearsame | 171 | 176 | 249 | 96 | **56** | 3173 | 722 | 3244 | 1359 | 1600 | 32273 |
| mrev1 | **274** | 352 | 660 | 393 | — | 2282 | — | — | — | — | — |
| mrev5 | **239** | 334 | 645 | 384 | — | 2252 | — | — | — | — | — |
| mrev20 | **238** | 330 | 642 | 382 | — | 2260 | — | — | — | — | — |
| mrev100 | **237** | 330 | 709 | 382 | — | 2271 | — | — | — | — | — |
| mrev1000 | **236** | 329 | 1497 | 380 | — | 2242 | — | — | — | — | — |
| mrev100000 | **236** | 329 | 86474 † | 406 | — | 2232 | — | — | — | — | — |

g-lam is 4% faster under GCC (median over the 54 sets; range 1–12%).

### Read the times together with the failure rates

A solver that declines a problem, or returns early with a wrong answer, can look fast. Below are
the failure rates (% of problems: error > 1e-8 or unsolved, from `results/accuracy_all_m2.csv`)
on the accuracy samples of the same distributions:

| set | Izzo | ivLam2 | ivLam1 | McElreath | Arora | Avanzini | Vallado | Battin | Gauss |
|---|---|---|---|---|---|---|---|---|---|
| main | 0 | 0 | 0 | 0.1 | 0 | 0 | 8.4 | 0.6 | 96.6 |
| hyperbolic | 0 | 0 | 0 | 22.3 | 0 | 1.0 | 71.2 | 28.0 | 100 |
| nearpara | 0 | 0 | 0 | 22.6 | 0 | 0.1 | 0 | 0.2 | 86.4 |
| longtof | **35.8** | 0 | **65.0** | 0 | 0 | 0 | 44.3 | 0.2 | 100 |
| near180 | 0 | 0 | 0 | 0.2 | 0.6 | 0 | 0.4 | 8.0 | 100 |
| near0 | 0 | 0 | 0 | 0.7 | 0 | 11.4 | 17.3 | 12.0 | 78.4 |
| near360 | 0 | 0 | 0 | 0.7 | 0 | 14.2 | 3.7 | 8.0 | 100 |
| nearsame | **7.9** | **69.1** | **69.1** | 73.1 | 32.6 | 46.4 | 67.3 | 83.5 | 86.9 |

What this means for the speed comparison:
- **long TOF and near-same:** ivLam1's and ivLam2's times there (56–96 ns) are mostly early
  returns. They decline 65–69% of those problems; Izzo fails 36% of long-TOF problems.
- **Among solvers that solve every problem, g-lam is the fastest on every set under GCC.**
  Under clang, ivLam1 is 2–10% faster on three sets: near-parabolic (96 vs 107 ns), near-0°
  (107 vs 111) and near-180° (109 vs 111). ivLam1 needs a 68 MB coefficient table for this; its
  multi-revolution tables (930 MB) were not benchmarked. In the real-body scenarios (`docs/scenarios.md` §2) it is also 4%
  faster on GEO IOD, and it ties on Earth–Jupiter.
- **multi-revolution:** g-lam is fastest on every set under both compilers, 1.3–1.7× ahead of
  ivLam2 and Izzo.

### Cost of the 1.0 accuracy fixes (`results/fix_cost_ab.txt`)

The two fixes of the 1.0 validation campaign cost about 3 ns per solve (2–3%) on every set,
and 6 ns (6%) near the parabola:
- the cancellation-free velocity reconstruction at extreme radius ratios;
- the near-parabolic Newton correction.

This was measured as an interleaved A/B of the same benchmark against the pre- and post-fix
headers.

### Derivatives and threads (`results/timing_extra_m2.txt`)

| ns per call, main set | plain solve | + first order | + first and second order |
|---|---|---|---|
| g-lam | 107 | 258 | 854 |
| ivLam2 | — | 288 | 1,337 |

Batch throughput (`solve_batch`, 1,000,000 zero-revolution problems per call): 8.6 M
solves/s on 1 thread, 16.7 on 2, 32.0 on 4, 34.9 on 8. The M2 has 4 performance and 4
efficiency cores, which is why 8 threads add little over 4. First-order sensitivities on 8
threads: 16.0 M/s.

## 8. Not yet done [O]
- **x86/Windows timings.** The scripts in `windows/` repeat the M2 timing campaign with GCC and
  Clang on any Windows PC; none has been run on a quiet machine yet. Accuracy on Windows x86-64
  has been checked (`results/windows_github/`).
- **ivLam built with Intel ifx.**
- **ivLam1 multi-revolution** (needs the 930 MB set).

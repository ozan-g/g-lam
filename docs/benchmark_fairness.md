# Benchmark fairness: which code, which settings, which compiler

This document answers the questions a reviewer will ask about the comparison itself:
- Are the competitors the real algorithms?
- Are they configured fairly?
- Were they compiled the same way?
- Is the timing method biased?

## 1. Solvers compared

| name in tables | algorithm | code used | language | licence |
|---|---|---|---|---|
| g-lam | this work, 2.1 | the C library (`src/glam_c.cpp`), through its public functions; the C++ headers as a second entry | C++ | Apache-2.0 |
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
| excali | Abdelkhalik lab, Iowa State (2026) | authors' code, github.com/Ossama-Abdelkhalik-Lab/EXCALI @5eea3af (22 December 2026) | Fortran | none given |
| ccs | ConfluentContour, same lab | authors' code @8b0194a | Fortran | none given |
| fastlambert | Lundeen Cahilly (2026), 0.2.0, portable mode | author's code, github.com/lundeen06/fastlambert @ffe5dfc | C++ | MIT |

More solvers, tested in less depth: [solver_survey.md](solver_survey.md).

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
| EXCALI, ConfluentContour, Fastlambert | none; called through their own single-solve functions, also built with exactly the authors' flags (§5) | — |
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

- **C++ solvers:** Apple Clang 21, `-O3 -mcpu=native`. **Fortran solvers:** gfortran 16.2, `-O3 -mcpu=native`, with `-fno-fast-math` where their authors ask for it.
- Every solver sits behind the same C interface (`src/bench/kernels.cpp`, `src/survey/`), so each pays the same call.
- **An all-GCC build** was timed for 2.0 ([results_v2.md](results_v2.md) §1): with both compilers 2.0 was the fastest on 53 of 54 timing sets. It has not been repeated for 2.1.
- **[O]** An LLVM Fortran compiler is not available for this machine, and ivLam's author uses Intel's, which was not tested.

## 5. Timing method

- **One process, one array of problems.** Each repetition runs every solver over all problems, in an order shuffled anew. This removes order effects and thermal drift. The first repetition is
  discarded; the figure is the median of the others.
- **Three program layouts.** Where the linker puts a function changed one solver's time by up to 28%. So three programs are built with the solvers in different places, one of them with exactly the authors'
  flags for EXCALI, ConfluentContour and Fastlambert. *Every* solver gets its best median of the three. The slowest ones were timed in one layout, ivLam1 in a program of its own, in two.
- **Problems in random order**, the worst case for branch prediction. Porkchop grids are also timed in their natural order ([scenarios.md](scenarios.md)).
- **Quiet machine.** Each block waits until the rest of the machine is nearly idle.
- **One core, one problem per call.** Several solvers have batch functions. They were not compared, because no like-for-like setting was found that all of them support here.

## 6. Memory footprint (relevant to "it's faster because of big tables")

| solver | precomputed data |
|---|---|
| g-lam 2.1 with the tables | 8.8 MB library file, nearly all of it tables; 0.7 MB more in memory per revolution count used often, at most 32 of them |
| g-lam, C++ headers without the tables | about 0.1 MB of starting guesses, compiled in |
| ivLam1 (hi-res, zero-rev only) | 68 MB, loaded from disk |
| ivLam1 (0–10 revolutions) | 930 MB |
| ivLam2 | 1.0 MB coefficient file |
| all other solvers | none |

What this does to the cache, and to the speed when other data competes for it: [table_memory.md](table_memory.md).

## 7. Speed and failures belong together

The speed tables are in [results_v2_1.md](results_v2_1.md) §1. A solver that declines a problem, or returns early with a wrong answer, looks fast. These are the percentages of problems with an error above 1e-8 or
no answer, on accuracy samples of the same distributions:

<!-- table failure-rates -->
| set | g-lam 2.1 | EXCALI | ConfluentContour | Fastlambert (portable) | Izzo | ivLam2 | ivLam1 | Gooding | Arora (toolkit) | McElreath | Vallado | Battin | Avanzini | Gauss |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| main | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.1 | 8.4 | 0.6 | 0 | 96.6 |
| hyperbolic | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 22.3 | 71.2 | 28.0 | 1.0 | 100 |
| nearpara | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 22.6 | 0 | 0.2 | 0.1 | 86.4 |
| longtof | 0 | 0 | 0 | 0 | 35.8 | 0 | 65.0 | 0 | 0 | 0 | 44.3 | 0.2 | 0 | 100 |
| near180 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.6 | 0.2 | 0.4 | 8.0 | 0 | 100 |
| near0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.7 | 17.3 | 12.0 | 11.4 | 78.4 |
| near360 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.7 | 3.7 | 8.0 | 14.2 | 100 |
| nearsame | 0 | 0 | 0 | 0.1 | 7.9 | 69.1 | 69.1 | 0 | 32.6 | 73.1 | 67.3 | 83.5 | 46.4 | 86.9 |
<!-- end -->

- **longtof and nearsame:** ivLam1 and ivLam2 decline 65–69% of these problems, by design, and Izzo's solver returns no answer on 36% of longtof. Their times there are not comparable.
- **McElreath, Avanzini and Gauss** were tested through ports of lamberthub's versions (§3); the original authors' code may do better.
- **Gooding at many revolutions.** Its driver takes the total angle and finds M by subtracting 2π once per revolution. At large M that loop is nearly all of its time: with M passed in directly
  it takes about 650 ns at every M from 100 to 100,000.

**Derivatives** ([`timing_extra_m2.txt`](../results/v2/timing_extra_m2.txt), measured with 2.0; the derivative code is the same in 2.1), ns per call on the main set:

| | first order | first and second order |
|---|---|---|
| g-lam | 263 | 862 |
| ivLam2 | 288 | 1,339 |

## 8. Not yet done [O]

- **EXCALI's version of 30 December 2026.** EXCALI was changed on 30 December 2026 (8662799), after these measurements. Its authors report 16–23% less time per `excali_solve` call on an Apple M1 Pro, and it can now return first derivatives. We have not measured that version.
- **Intel processors.** No comparison with other solvers was timed there. On one AMD processor it was: [results_ryzen.md](results_ryzen.md).
- **Windows timings on more than one PC.** One run of the scripts in `windows/` on a Ryzen 5 5500 (`results/ryzen5500/`).
- **Batch functions** of the other solvers, and Fastlambert's AVX-512 mode, which its author recommends.
- **ivLam built with Intel Fortran, and ivLam1 with several revolutions** (needs its 930 MB tables).

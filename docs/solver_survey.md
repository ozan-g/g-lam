# Solver survey (2026-11-27)

> **Measured with g-lam 1.0.** Version 2.0 changed the solver core; the same
> tables for 2.0, next to 1.0 and every other solver, are in [results_v2.md](results_v2.md). EXCALI was tested here as of 27 November 2026; it has been rewritten
> since. Its current version is compared with g-lam 2.1 in [results_v2_1.md](results_v2_1.md).

The main benchmark (docs/validation.md, docs/benchmark_fairness.md) compares g-lam with ten open
solvers. This survey searched for every other open Lambert solver we could find, tested the ones
worth testing on the stored stress sets, and records where each one lands: 3,000–5,000
problems per zero-revolution set and 950–1,960 per multi-revolution set, 74,584 problems in 27
well-posed sets, plus one ill-posed set. The C++ and Fortran solvers were then also run on the
full 2.6 M constructed problems of the main campaign (§3.2).

Same harness, metric and failure rule as the main benchmark: a failure is an error above
max(1e-8, 10κ), or no answer where one exists, or a wrong existence decision where the inputs
decide it. Timing is single-core on the Apple M2, interleaved in random solver order, minimum of
7 repetitions, clang 21 for C++ and gfortran 16.2 for Fortran, all at -O3 -mcpu=native
(Fortran also -fno-fast-math, as their authors specify). Raw files: `results/survey/`.
Reproduce: `sh validation/fetch_baselines.sh && ./build_survey.sh && tools/run_survey.sh`, then
`python tools/survey_table.py results/survey/acc.csv results/survey/time.csv`.

## 1. What was searched

Web and GitHub searches for Lambert solvers published or updated in 2024–2026, the solver lists
of the 2021 review (de la Torre Sangrà & Fantino, arXiv:2104.05283), lamberthub, Lambert.jl,
Orekit, Basilisk, nyx-space, Tudat and the Rust and Julia package registries, and the papers cited
by Ekelund & Markidis (2026).

## 2. New solvers tested

| solver | origin | what it is | how tested |
|---|---|---|---|
| **EXCALI** | Abdelkhalik lab (Iowa State), github.com/Ossama-Abdelkhalik-Lab/EXCALI @6e51944, 2026-11-27; no licence file | Zero-height rectangular contour (Negrete–Abdelkhalik formulation), compiled-in starter tables, one root step; zero- and multi-revolution | Their Fortran, C entry point `excali_solve` |
| **ConfluentContour (CCS)** | same lab, @8b0194a, 2026-10-30; no licence file | Confluent (zero-radius) contour step on the same formulation, 66 KB tables; zero- and multi-revolution | Their Fortran: `contour_one` (kernel) and `solve_lambert` (dimensional API) |
| **Exact v2.2** | same lab, Exact-Solution-Comparison @1827e07; no licence file | The code of Negrete & Abdelkhalik (JGCD 48(4), 2025): ratio of two complex contour integrals; zero-revolution elliptic only | Their Fortran `exactsolution`, one case per call |
| **FEX-Lambert (Oldenhuis)** | rodyo/FEX-Lambert @f220826, BSD-2 | MATLAB File Exchange #26348: Izzo's 2006 MGA.M secant solver with a Lancaster–Blanchard–Gooding fallback; the most widely used MATLAB solver | Line-by-line C++ port (`src/survey/fex_lambert.hpp`) |
| **Thorne (lamberthub)** | lamberthub @5010709, GPL-3.0 | lamberthub's `thorne2004`: Brent's method on a in Lagrange's equation (the series reversion in the file is not used) | Python triage, then C++ port (`src/survey/lh_ports.hpp`) |
| **Der (lamberthub)** | same | lamberthub's `der2011`: Laguerre iteration on Sun's equation with Brent fallbacks | Python triage, then C++ port |
| de la Torre, Negrete, Jiang, Pan (lamberthub) | same | lamberthub's `delatorre2018`, `negrete2024`, `jiang2016`, `pan2016` | Python triage only (500 per set); none was clean enough to port |

lamberthub's solvers were run at tightened tolerances (atol = rtol = 1e-14, 200 iterations) as
well as at its defaults (atol 1e-5, rtol 1e-7), which fail on most problems. The tightened figures
are the ones reported. lamberthub implements several methods differently from their papers (for
example Thorne without the series, de la Torre without the interpolation table), so these rows
measure lamberthub's implementations, not the original methods.

## 3. Results

### 3.1 Failures (beyond max(1e-8, 10κ), unsolved, or wrong existence)

Totals over the 27 well-posed sets (74,584 problems; x_mrev_tight excluded, see below):

| solver | failures | of | notes |
|---|---:|---:|---|
| **g-lam** | **0** | 74,584 | |
| **EXCALI** | **0** | 74,584 | |
| CCS (kernel / API) | 1,874 / 1,888 | 74,584 | very short hyperbolic arcs (x_ultrafast 1,287), x_sigma_tiny 326, nearly coincident multi-rev, M up to 1e5 (x_mrev_hugeM 34) |
| Thorne (lamberthub, C++) | 1,530 | 52,000 (zero-rev only) | x_ultrafast 1,509 |
| Izzo | 3,678 | 74,584 | longtof 1,789, x_sigma_tiny 710 |
| Gooding | 6,004 | 74,584 | M ≥ 100 |
| Der (lamberthub, C++) | 6,779 | 74,584 | near-parabolic 1,867, near-minimum multi-rev 3,000 |
| ivLam2 | 13,435 | 74,584 | nearsame, x_sigma_tiny, x_ultrafast, near-minimum multi-rev |
| FEX-Lambert (Oldenhuis) | 17,110 | 74,584 | longtof, x_ultralong, nearsame, near-minimum and far multi-rev |
| Exact v2.2 | 29,200 | 52,000 (zero-rev only) | elliptic only by design; also fails 64 longtof and many elliptic cases near 0°/360° |

Python triage, tightened tolerances, 500 problems per set:

| solver | failures, zero-rev (8 sets) | failures, multi-rev (7 sets) |
|---|---:|---:|
| de la Torre (lamberthub) | 552 | 614 |
| Negrete (lamberthub) | 1,464 | 2,900 |
| Jiang (lamberthub) | 356 (one solve hangs) | not supported |
| Pan (lamberthub, ~17 ms per solve) | 1,032 | not supported |
| Der (lamberthub, Python) | 96 | 661 |
| Thorne (lamberthub, Python) | 0 | not supported |

`x_mrev_tight` (time within about 1e-16 of the minimum, an ill-posed set) is reported apart:
Izzo 91, **g-lam 117**, Gooding 441, CCS 462, EXCALI 586, ivLam2 951, Exact and Thorne n/a.

Lamberthub's Der has a fragile fallback. It brackets the root at x = 1 − ε, where the time
equation is 0/0, so its sign is rounding noise that differs between libm and numpy. The Python and
C++ versions therefore fail on different near-parabolic cases (13% and 37%).

### 3.2 Full scale: the 2.6 M constructed problems

The same harness on the seven constructed families of the main benchmark (docs/validation.md §2):
2,600,000 problems with 50-digit references. `tools/run_survey_val.sh`, raw rows in
`results/survey/acc_val.csv`. As a check, the harness reproduces the main campaign's rows for
g-lam, Izzo, Gooding and ivLam2 bit for bit. Gooding was left out of tof_mrev, where M reaches
1e8 and its cost grows with M; its main-campaign row stands.

Failures (beyond max(1e-8, 10κ), unsolved or wrong existence):

| solver | zero (1 M) | hyperbolic (200 k) | tof_zero (100 k) | near-singular zero (164 k) | mrev (1 M) | near-singular mrev (36 k) | tof_mrev (100 k) | total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **g-lam** | 0 | 0 | 0 | 0 | 0 | 0 | 0 | **0** |
| **EXCALI** | 0 | 0 | 0 | 0 | 0 | 0 | 0 | **0** |
| CCS (kernel) | 0 | 0 | 0 | 518 | 0 | 6,282 | 2,829 | 9,629 |
| Thorne (lamberthub, C++) | 487 | 1,337 | 0 | 5,820 | – | – | – | 7,644 of 1.46 M |
| Der (lamberthub, C++) | 45,675 | 0 | 31 | 78,511 | 85,080 | 15,394 | 14 | 224,705 |
| FEX-Lambert | 23,228 | 22 | 87,455 | 95,243 | 20,507 | 21,669 | 905 | 249,029 |
| Exact v2.2 (elliptic only) | 300,037 | 200,000 | 68,046 | 152,000 | – | – | – | 720,083 of 1.46 M |

Of the solvers evaluated on both the 74,584-problem stress set (27 well-posed sets, excluding
the ill-posed `x_mrev_tight`) and the 2.6-million-problem constructed validation campaign,
EXCALI (Abdelkhalik lab, Iowa State; github.com/Ossama-Abdelkhalik-Lab/EXCALI @6e51944) is the
only one besides g-lam with zero failures on both. That makes it the strongest independent
reference in this survey, and the head-to-head comparison (docs/figures.md, "g-lam and EXCALI")
focuses on it for that reason. EXCALI was part of the survey before any results existed; it was
not chosen for the survey by outcome. Both solvers were run on identical inputs through the same
benchmarking harness. On the ill-posed `x_mrev_tight` set EXCALI has 586 failures and g-lam
117. Results are specific to the tested configurations, compilers and hardware.

The difference between the two is in the error distribution (relative velocity error):

| set | g-lam p99.9 | EXCALI p99.9 | g-lam max | EXCALI max |
|---|---:|---:|---:|---:|
| zero (1 M) | 5.4e-15 | 1.6e-14 | **5.0e-14** | 5.7e-9 |
| hyperbolic (200 k) | 5.4e-15 | 1.6e-14 | 3.0e-14 | 8.8e-14 |
| tof_zero (100 k) | 6.5e-15 | 1.7e-14 | 7.3e-13 | 2.6e-12 |
| near-singular zero | 2.4e-5 | 7.4e-5 | 4.8e-5 | 1.7e-4 |
| mrev (1 M) | 1.1e-13 | 1.7e-13 | **7.3e-10** (7.8e-11 before the fix) | 1.8e-9 |
| near-singular mrev | 2.7e-5 | 7.6e-5 | 4.2e-5 | 1.6e-4 |
| tof_mrev (100 k) | 1.1e-13 | 1.8e-13 | 5.9e-12 | 5.1e-11 |

(The near-singular sets are ill-conditioned by construction; errors there are compared with
10κ, and both solvers stay inside it.) EXCALI's median error is slightly lower than g-lam's on
the hyperbolic set (2.6e-16 against 3.4e-16); everywhere else g-lam's errors are smaller at
every percentile reported.

### 3.3 Speed (ns per call, single core; multi-rev: both solutions)

| set | g-lam | EXCALI | CCS | Izzo | ivLam2 | Gooding | Thorne | FEX | Der |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| main | **111** | 196 | 196 | 146 | 173 | 293 | 846 | 685 | 2,419 |
| hyperbolic | **97** | 207 | 195 | 99 | 171 | 248 | 944 | 749 | 12,804 |
| nearpara | **107** | 177 | 148 | 154 | 164 | 328 | 1,450 | 720 | 955 |
| longtof | **95** | 174 | 164 | 170 | 192 | 280 | 742 | 681 | 1,180 |
| near180 | **111** | 193 | 200 | 138 | 175 | 268 | 813 | 644 | 2,201 |
| near0 | **110** | 202 | 196 | 147 | 177 | 285 | 845 | 713 | 2,643 |
| near360 | **101** | 185 | 183 | 148 | 168 | 284 | 825 | 723 | 3,201 |
| nearsame | 173 | 199 | 478 | 172 | 95* | 256 | 1,122 | 1,227 | 4,928 |
| mrev1 | **287** | 374 | 370 | 379 | 394 | 665 | – | 1,438 | 2,427 |
| mrev5 | **254** | 372 | 504 | 368 | 387 | 657 | – | 1,477 | 2,502 |
| mrev20 | **251** | 413 | 504 | 365 | 384 | 652 | – | 1,486 | 2,713 |
| mrev100 | **247** | 409 | 500 | 363 | 381 | 707 | – | 1,477 | 2,803 |
| mrev1000 | **247** | 408 | 500 | 362 | 380 | 1,498 | – | 1,466 | 3,115 |
| mrev100000 | **246** | 407 | 500 | 358 | 408 | 87,073 | – | 1,462 | 3,819 |

\* ivLam2 fails 3,457 of the 5,000 nearsame problems. On nearsame, g-lam (173 ns) is the
fastest solver that fails none; Izzo (172 ns) fails 390.

Exact v2.2 takes 13 ns on the hyperbolic set only because it rejects every hyperbolic case at
once. On elliptic sets it takes 600–880 ns per solve (one case per call; its OpenMP batch path
was not used).

## 4. What this changes

- **One other solver matches g-lam's robustness: EXCALI.** It is a new solver from the
  Abdelkhalik lab, updated daily as of this survey, at version 0.1.0. It has zero failures on
  every well-posed stress set and on all 2.6 M constructed problems, as g-lam does. g-lam is faster: 1.6–2.1× on zero-revolution sets
  (1.15× on nearsame) and 1.3–1.7× on multi-revolution sets. g-lam is also more accurate near the
  parabola (max 1.7e-14 against 1.2e-10). It does better on the ill-posed x_mrev_tight set (117
  failures against 586), has smaller worst-case errors (5.0e-14 against 5.7e-9 on 1 M typical
  zero-revolution problems; §3.2) and provides exact first and second derivatives, which EXCALI
  does not. Its repository has no licence, so others cannot yet legally reuse it.
- g-lam is therefore not the only solver with no failures. On the evidence so far, it is
  **the fastest of the solvers with no failures, on every set and at every revolution count
  tested**.
- No other new solver is close. CCS fails 2.5% of the stress-set problems (0.4% of the 2.6 M) and takes 1.3–2.8× g-lam's time.
  FEX-Lambert, lamberthub's Thorne and Der fail more often and take 6–130× g-lam's time. de la
  Torre, Negrete, Jiang and Pan (lamberthub, Python only, not timed) fail more often still. The
  paper code of Negrete & Abdelkhalik is elliptic-only.

## 5. Fairness notes

- EXCALI and CCS are timed through their single-solve entry points, as every other solver is.
  Their authors also offer batch entry points (OpenMP, staged) and an optional profile-guided
  build (EXCALI, about 4%), which were not used. Their own measurements put EXCALI at 0.88× and
  CCS at 0.96–0.99× ivLam's time on Apple silicon, without -mcpu=native. Here both are
  1.1–1.2× ivLam2 on zero-revolution sets and about level with it on multi-revolution sets. The
  difference is plausibly the test sets and the flags. It does not change the ordering against
  g-lam, which leads by 1.6× or more on zero-revolution sets.
- For CCS and EXCALI a multi-revolution "call" is two single-branch calls. EXCALI's
  `excali_solve_all` returns every branch in one call. It may be cheaper per solution, but was not
  measured.
- The C++ ports (FEX, Thorne, Der) are line-by-line transcriptions. They were checked against the
  original Python on the same problems (Thorne and Der) and on main, hyperbolic, mrev1 and mrev5
  (FEX).

## 6. Found but not tested

| solver | why not |
|---|---|
| Orekit `LambertSolver` (Java, Apache-2.0) | Izzo's algorithm with Der's multi-revolution design; covered by Izzo. Default tolerances 1e-5/1e-7 |
| Basilisk `lambertSolver`, nyx-space, Tudat, poliastro/hapsira, pykep, Rust crates `lambert_izzo` and `gooding_lambert`, Julia ports (Lambert.jl, LambertProblem.jl) | Ports of Izzo, Gooding or Vallado, which are already benchmarked |
| `lambert-bate` (Rust), Curtis Algorithm 5.2 | Bate's universal variables with Newton on z, the same method as Vallado's `lambertuniv` (benchmarked) |
| Russell's vercosine solver in Lambert.jl | ivLam's formulation without its tables; ivLam2 is benchmarked |
| "An effective multi-revolution Lambert solver based on elementary calculus" (Dynamics 6(1):3, 2026) | No public code found |
| de la Torre, Flores & Fantino (2018), original | Needs its interpolation table; no public code (lamberthub's version tested) |
| Bombardelli et al. (2018), Koopman-operator and neural-network surrogates | Approximate by design (no root solve) |
| Gim J. Der's original code | Not public; lamberthub's version tested |

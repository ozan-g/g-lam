# Solver survey

The main comparison ([results_v2_1.md](results_v2_1.md)) has the best-known solvers. This survey looked for every other open Lambert solver we could find, tested the ones worth testing, and records
where each one lands. Search: November 2026. Measurements: December 2026, against g-lam 2.1.

- **Problems:** 75,945 in 29 stress sets, and the 2.6 million constructed ones of [validation.md](validation.md).
- **A failure** is an error above max(1e-8, 10κ), or no answer where one exists, or a wrong decision on existence.
- **Rules for timing and builds:** [benchmark_fairness.md](benchmark_fairness.md).

Reproduce: `sh validation/fetch_baselines.sh && ./build_survey.sh`, then [reproducing.md](reproducing.md) §5b and §5c.

## 1. What was searched

Web and GitHub searches for Lambert solvers published or updated in 2024–2026, the solver lists
of the 2021 review (de la Torre Sangrà & Fantino, arXiv:2104.05283), lamberthub, Lambert.jl,
Orekit, Basilisk, nyx-space, Tudat and the Rust and Julia package registries, and the papers cited
by Ekelund & Markidis (2026).

## 2. New solvers tested

| solver | origin | what it is | how tested |
|---|---|---|---|
| **EXCALI** | Abdelkhalik lab (Iowa State), github.com/Ossama-Abdelkhalik-Lab/EXCALI @5eea3af, 2026-12-22; no licence file | Zero-height rectangular contour (Negrete–Abdelkhalik formulation), compiled-in starter tables, one root step; zero- and multi-revolution | Their Fortran, C entry point `excali_solve` |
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

### 3.1 Failures

<!-- table survey-totals -->
| solver | stress sets: failures | of | constructed problems: failures | of |
|---|---|---|---|---|
| g-lam 2.1 | 0 | 75,945 | 0 | 2,600,000 |
| EXCALI | 1,329 | 75,945 | 0 | 2,600,000 |
| Fastlambert (portable) | 55 | 52,308 | 0 | 1,464,275 |
| ConfluentContour | 2,382 | 75,945 | 9,629 | 2,600,000 |
| Thorne (lamberthub) | 1,565 | 52,308 | 7,644 | 1,464,275 |
| Der (lamberthub) | 7,974 | 75,945 | 224,705 | 2,600,000 |
| FEX-Lambert | 18,369 | 75,945 | 249,029 | 2,600,000 |
| Exact v2.2 | 29,508 | 52,308 | 720,083 | 1,464,275 |
<!-- end -->

Solvers without multiple revolutions were given only the zero-revolution problems. Where the failures are:
- **EXCALI:** three stress sets: 697 extremely fast arcs, 586 problems within about 1e-16 of the minimum time (ill-posed), and 46 of a set collected by searching for weak points of g-lam.
- **ConfluentContour:** very short hyperbolic arcs, tiny chords, nearly coincident endpoints, times close to the minimum.
- **Thorne:** almost only the extremely fast arcs. **Der:** near the parabola and near the minimum time. **FEX-Lambert:** long flights, nearly coincident endpoints, near the minimum time.
- **Exact v2.2** is elliptic only, by design, so every hyperbolic problem counts against it here.

Python triage, tightened tolerances, 500 problems per set:

| solver | failures, zero-rev (8 sets) | failures, multi-rev (7 sets) |
|---|---:|---:|
| de la Torre (lamberthub) | 552 | 614 |
| Negrete (lamberthub) | 1,464 | 2,900 |
| Jiang (lamberthub) | 356 (one solve hangs) | not supported |
| Pan (lamberthub, ~17 ms per solve) | 1,032 | not supported |
| Der (lamberthub, Python) | 96 | 661 |
| Thorne (lamberthub, Python) | 0 | not supported |

Lamberthub's Der has a fragile fallback. It brackets the root at x = 1 − ε, where the time
equation is 0/0, so its sign is rounding noise that differs between libm and numpy. The Python and
C++ versions therefore fail on different near-parabolic cases (13% and 37%).

### 3.2 g-lam and EXCALI

EXCALI is the only other solver without a failure on the 2.6 million constructed problems, so its errors are worth a closer look. Relative velocity error:

<!-- table survey-errors -->
| set | median: g-lam | EXCALI | 99.9%: g-lam | EXCALI | largest: g-lam | EXCALI |
|---|---|---|---|---|---|---|
| zero | 2.8e-16 | 2.9e-16 | 1.0e-15 | 1.4e-14 | 1.2e-14 | 1.0e-13 |
| hyperbolic | 2.9e-16 | 2.3e-16 | 9.0e-16 | 1.5e-14 | 1.2e-15 | 7.9e-14 |
| tof_zero | 2.2e-16 | 2.5e-16 | 8.1e-16 | 1.3e-14 | 8.6e-15 | 1.6e-12 |
| near_singular_zero | 2.9e-16 | 3.1e-11 | 1.3e-14 | 7.3e-05 | 1.7e-13 | 1.7e-04 |
| mrev | 3.6e-16 | 4.5e-16 | 6.7e-14 | 1.7e-13 | 7.3e-13 | 1.8e-09 |
| tof_mrev | 3.6e-16 | 4.6e-16 | 6.3e-14 | 1.8e-13 | 4.4e-13 | 2.5e-11 |
| near_singular_mrev | 3.5e-16 | 7.5e-10 | 1.8e-12 | 7.5e-05 | 1.8e-11 | 1.2e-04 |
<!-- end -->

The near-singular sets are ill-conditioned by construction; EXCALI's errors there are within what rounding of the inputs explains. It has a lower median on the hyperbolic set.

### 3.3 Speed

Median ns per call on one Apple M2 core; for M ≥ 1 both solutions, which takes two calls with EXCALI and ConfluentContour and one with the others. **Like for like with those two, g-lam with two calls takes 186–188**; the table has its single call.

<!-- table survey-speed -->
| set | g-lam 2.1 | EXCALI | Fastlambert (portable) | ConfluentContour | Thorne (lamberthub) | Der (lamberthub) | FEX-Lambert | Exact v2.2 |
|---|---|---|---|---|---|---|---|---|
| main | 59 | 130 | 189 | 195 | 844 | 2,415 | 684 | 609 |
| hyperbolic | 59 | 121 | 185 | 194 | 944 | 12,781 | 750 | 13 |
| nearpara | 52 | 106 | 165 | 147 | 1,440 | 956 | 715 | 431 |
| longtof | 54 | 116 | 201 | 164 | 741 | 1,177 | 681 | 878 |
| near180 | 53 | 132 | 191 | 199 | 813 | 2,196 | 643 | 606 |
| near0 | 54 | 129 | 177 | 195 | 847 | 2,640 | 707 | 606 |
| near360 | 58 | 119 | 188 | 183 | 824 | 3,197 | 720 | 604 |
| nearsame | 59 | 146 | 227 | 478 | 1,117 | 4,929 | 1,221 | 588 |
| mrev1 | 85 | 319 | — | 369 | — | 2,413 | 1,437 | — |
| mrev100 | 86 | 317 | — | 501 | — | 2,807 | 1,476 | — |
| mrev100000 | 86 | 313 | — | 499 | — | 3,757 | 1,450 | — |
<!-- end -->

On nearsame, some of these solvers fail. Exact v2.2 takes 13 ns on the hyperbolic set because it refuses it at once.

## 4. What this shows

- **g-lam is not the only robust solver.** EXCALI, a young solver under active development, is close: no failure on the constructed problems, a few on the stress sets. It takes 2.0–2.5 times as long as g-lam without
  revolutions and 1.7 times with them (both called once per solution), and offers no derivatives. Its repository has no licence file, so others cannot yet legally reuse it.
- **No other solver found in this survey comes close in both speed and robustness.**
- Results hold for the versions, compiler and machine named here. EXCALI was changed on 30 December 2026 (8662799), after these measurements. Its authors report 16–23% less time per `excali_solve` call on an Apple M1 Pro, and it can now return first derivatives. We have not measured that version. EXCALI's version of 22 December is up to a third faster than that of 27 November.

## 5. Fairness notes

- EXCALI, ConfluentContour and Fastlambert also offer batch functions, and EXCALI an optional profile-guided build. Neither was used.
- For ConfluentContour and EXCALI a multi-revolution "call" is two single-branch calls. EXCALI's `excali_solve_all` returns every branch in one call and was not measured.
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

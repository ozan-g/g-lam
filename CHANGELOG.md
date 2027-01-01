# Changelog

Versions follow [Semantic Versioning](https://semver.org/). The stable interface is:
- `include/glam/lambert.hpp` (C++);
- `include/glam/glam_c.h` (C);
- the `geelam` Python package (`pip install g-lam`, `import geelam`);
- the `glam_*` MATLAB functions.

Breaking changes to these interfaces bump the major version.

## 2.2.1 — 1 January 2027

A fix for one Windows compiler kit, and measurements. The solver is that of 2.2.0.

- **Measured on an AMD processor:** g-lam and the other solvers on a Ryzen 5 5500 with Windows ([docs/results_ryzen.md](docs/results_ryzen.md)).
- **Fixed:** built with one Clang kit for Windows (llvm-mingw with the old `msvcrt` library), a batch on several threads could differ from single calls on 1 or 2 of 3,000
  multi-revolution problems, by at most 5e-14 (relative) in the tests. Worker threads now take over the x87 setting of the calling thread. Other systems were not affected.
- **Comparisons** now say that EXCALI has a newer version (30 December 2026), which has not been measured.
- **Benchmark kit:** compares the contents of unpacked files with the zip, not only their sizes, and unpacks the compilers again if an earlier run stopped before the build was done.

## 2.2.0 — 30 December 2026

A fix, two small functions, and tests. The solver itself is that of 2.1.1; only the derivatives changed.

- **Fixed:** the derivatives of multi-revolution flights of extreme length (about 1e19 times the parabolic scale) were wrong by up to 7e-4. The velocities were right.
- **Fixed:** a C++ program that includes `<windows.h>` before g-lam's headers did not compile, because Windows defines `far`, `small`, `min` and `max`.
- **New:** `glam_uses_tables()` in C and `geelam.uses_tables()` in Python tell whether the tables are in use, as `glam::uses_tables()` does in C++.
- **New tests:** both sides of every edge of the tables ([docs/generalisation.md](docs/generalisation.md) §5), a search for problems that exceed the error estimate
  ([docs/error_estimate.md](docs/error_estimate.md)), and an attack on the first and second derivatives ([docs/sensitivities.md](docs/sensitivities.md)). The first and last also run in CI.
- **What the tables cost in memory and cache:** [docs/table_memory.md](docs/table_memory.md).
- **Comparison with EXCALI on multi-revolution problems** now leads with one call per solution for both solvers.
- **Benchmark kit** (`windows/`): times the library with its tables, uses the current EXCALI, includes Fastlambert, generates the problems it needs, takes about an hour, and has a version for Linux.

## 2.1.1 — 29 December 2026

The tables of 2.1 now reach everyone. In 2.1.0 only the C library and Python on Linux and macOS had them.

- **Windows.** The C library and the Python package have the tables with Microsoft's compiler, Clang and GCC. All 58 reference sets pass with each of the
  three (`results/windows_github/`).
- **C++.** Link `glam::tables` instead of `glam::glam` and `solve`, `solve_batch` and `solve_all` read from the tables; the code stays the same.
  `glam::uses_tables()` tells whether they are in use. On an Apple M2: 34–58% less time per call, 1.5–2.8 times the batch throughput. The headers alone still work, as before.
- **MATLAB/Octave.** `glam_build` includes the tables, and `glam_solve` sends all problems of a call through the batch solver: about 4 times as fast without revolutions and 8 times with one (Octave, 200,000 problems per call).
- **Fixed:** the Windows benchmark kit (`windows/`) did not build in 2.1.0. With Clang on Windows (clang-cl) the C library did not link.
- **Faster to compile with Microsoft's compiler:** about a minute instead of several.
- **The documents describe 2.1.** Validation, ablation, scenarios, generalisation, failure analysis, fairness, survey, literature, design and the claims ledger still had measurements of 1.0 or
  earlier. Their tables are now written from the result files by `tools/doc_tables.py`.
- **New ablation study** of the library as shipped, replacing one made before 1.0 (`validation/ablation/`, [docs/ablation.md](docs/ablation.md)).
- **Mission scenarios timed again** with 2.1 and the current versions of the other solvers.
- The chart that compared g-lam with EXCALI alone is gone; every chart shows the next best solver, whichever it is.

## 2.1.0 — 29 December 2026

A second, faster solver in the C library and the Python package. Nothing was removed and no interface changed. Full account:
[docs/version_2_1.md](docs/version_2_1.md).

- **Faster.** On an Apple M2, against 2.0: 30–46% fewer CPU cycles per zero-revolution call, 45–50% fewer per multi-revolution call, and
  1.5–2.4 (zero revolutions) or 2.6–2.7 times (multi-revolution) the batch throughput on one thread. Not timed on x86-64 yet.
- **New: settings per problem in a batch.** `glam_solve_rows`; in Python `mu`, `M`, `branch` and `retrograde` may be arrays.
- **New: both multi-revolution solutions in one call.** `glam_solve_both`, `glam_solve_both_batch`, `geelam.solve_both`.
- Results differ from 2.0 in the last digits. No error above 1e-8 on any reference set.
- The library file grows from 0.4 to 8.8 MB. `-DGLAM_DIRECT=OFF` leaves the tables out and gives the solver of 2.0.
- Unchanged in 2.1.0: the C++ headers, MATLAB, the derivatives, Windows (tables for the first two and Windows came in 2.1.1), and processors without AVX2 and FMA. They use the solver of 2.0.
- **Compared again with 13 other solvers**, all in one run: [docs/results_v2_1.md](docs/results_v2_1.md). EXCALI was rewritten in December and is up to a third
  faster than in the tables of 2.0; the new comparison and all charts use its current version.
- Credit: reading the solution from a table is R. P. Russell's idea (ivLam). Tables and code are our own.
- **Corrected: the mission scenarios** with solutions to check are 21, not 22; one set has none.
- **Corrected: a published figure.** The largest error of g-lam on the set hunt_nearpar was given as 2.3e-11. It is 1.3e-15: 17 of the 308
  reference answers were wrong, computed with too few digits. They have been recomputed.

## 2.0.0 — 28 December 2026

A rebuilt solver core. **No interface was removed or changed**; code written for 1.0 needs no change,
unless it passed something other than True/False as `retrograde`, or complex or masked input (see the fixes below).
Results differ from 1.0 in the last digits, and more where 1.0 lost accuracy. Full account,
measurements, rejected ideas, credits and gaps: [docs/version_2.md](docs/version_2.md).

- **Faster.** On an Apple M2, 17–40% fewer CPU cycles per zero-revolution solve, 29–31% fewer for both
  multi-revolution solutions, and 2.8–4.5 times the batch throughput on one thread. Built with Clang or GCC, on all 54 timing sets the fastest of the solvers timed that solve the whole set.
- **More accurate.** No error above 1e-8 on any reference set; 1.0 had 56,727 on the near-singular
  constructed problems (within what input rounding explains). Existence of multi-revolution solutions is now
  decided correctly down to rounding of the minimum time. On 16 of the 56 sets measured with both, the
  largest error is larger than in 1.0 (at most 8.3e-13); no median error is.
- **New: error estimate** for each answer: `glam::error_estimate`, `glam_error_estimate`,
  `geelam.error_estimate`. An estimate, not a proven bound.
- **Batches use vector registers** (ARM NEON; AVX2 + FMA on x86-64, chosen at run time in the C library).
  A problem gives the same bits alone and in a batch. Header-only C++ with GCC needs
  `-ffp-contract=off` for that.
- **New starting-guess table**, 49 KB instead of 69 KB, indexed by the exponent bits of the time of flight.
- Changed: a time of flight below 1e-100 of the problem's time scale returns `invalid_input` instead of
  `not_converged`.
- On x86-64, header-only C++ gets the fast core only with `-mavx2 -mfma` or `-march=native`.
- Credits: the exact cross product follows an idea from Fastlambert (Lundeen Cahilly) and Kahan's method; a
  shorter time-of-flight term came from an outside contributor.
- On x86-64 (three server processors) 11–39% less time per single call than 1.0 and 3.0–6.2 times the batch throughput.
- The derivative calls are no faster than in 1.0.
- **Fixed: `sensitivities` lost accuracy within about 3° of 0° and 180° when the radii differ much** (also in 1.0), with status
  `ok`: the smaller Jacobian blocks had median errors of 1e-10 at a radius ratio of 1e4 and were meaningless from about 1e12, and the
  velocities returned by that call degraded too. `solve` was not affected. Jacobians there, and for nearly
  coincident endpoints, are now accurate to 1.3e-12 or better on 3,240 test problems.
- Fixed: the safeguarded solver (extreme units; builds without hardware FMA) stopped too early for nearly coincident
  endpoints (errors up to 1.7e-9).
- Fixed: Python kept only the low 32 bits of M, Mmax and nthreads (M = 2**32 + 1 was solved as M = 1; also in 1.0). Values outside
  a C int now raise `InvalidInputError`.
- **Fixed: Python and MATLAB took text for `retrograde` as true** (also in 1.0), so `retrograde="no"` silently solved the
  retrograde problem. Only True/False (or 1/0) is accepted now; anything else raises `InvalidInputError` (`glam:input` in MATLAB).
- Fixed: Python dropped the imaginary part of complex input (with a warning), ignored the mask of masked arrays in batches, and raised
  `OverflowError` for integers beyond double precision (also in 1.0). All raise `InvalidInputError` now.
- Fixed: signed overflow at M = 2147483647.
- Fixed: errors up to 1e-4 for times of flight below 1e-60 of the problem's time scale (also in 1.0).
- The CMake package accepts `find_package(glam 1.0)`, since the interface is unchanged.

Also contains the fixes prepared as 1.0.1, which was never released:

- **Fixed: exactly collinear r1, r2 returned `ok` with an arbitrary transfer plane** instead of
  `degenerate_geometry`. The test was for a computed r1 × r2 of exactly zero, but the product
  usually leaves rounding residue, always so on builds with fused multiply-add (every ARM build by
  default). r1 and r2 now count as collinear when |r1 × r2| ≤ 2ε|r1||r2|. Results are bit-for-bit
  unchanged on all 2.6 million constructed problems and all stress sets, and speed is unchanged.
- Fixed: a batch call aborted the process when the system refused to start a thread. The work now
  runs on the calling thread instead.
- Documentation corrected where it claimed more than the results show: the failure criterion,
  Gooding's results at high M and their cause, ivLam1's multi-revolution tables, worst-case accuracy
  on some sets, and the derivative error summary.
- The source package no longer contains the GPL-3.0 benchmark ports in `src/survey/` (they were
  never compiled into g-lam).

## 1.0.0 — 13 December 2026

First public release. Versions before 1.0.0 were internal development versions and
were not released. The defects found and fixed during development are listed below for the
record.

- **Fixed: `not_converged` for nearly coincident endpoints on the short way at a near-parabolic
  time of flight** (λ → +1 with σ below about 1e-4, |x − 1| below about 1e-3). The first
  derivative of T(x) lost all its digits there to cancellation; it is now computed from the
  exact identity y − λ³x = η + σ²λx. Found by a targeted search (`validation/hunt.py`), not by
  the constructed sets; regression set `data/acc_hunt_nearpar*.bin` (also in the unit tests). Results
  elsewhere change only within the conditioning floor; the largest change is the worst multi-rev
  error, 7.8e-11 → 7.3e-10 at κ = 5.4e-10 (`docs/failure_analysis.md` §3, B). Zero-rev solves are 2–6%
  faster under clang and within ±2% under GCC. The published timings, the ablation and the
  Windows accuracy run (`results/windows_github/`) predate this change.

- Licensed under Apache-2.0 (`LICENSE`, `NOTICE`).
  Third-party benchmark ports keep their original licences, with SPDX headers and the full
  texts in `LICENSES/` (`THIRD_PARTY.md`).
- The Python package imports as `geelam` (distribution `g-lam`).
- Solver survey (`docs/solver_survey.md`): ten more open solvers tested on the stress sets
  and the compiled ones on the 2.6 M constructed problems. EXCALI (2026) also has no failures
  on both, so g-lam is not the only solver with no failures. It is the fastest solver with no
  failures, with the clang exceptions for ivLam1 listed in `docs/limitations.md` §5.
- Optional **plane normal** (`Options::plane_normal`, `glam_solve_plane`, Python
  `plane_normal=`): a reference axis replacing +z in the definition of the direction, and the
  transfer plane for antipodal endpoints, which are otherwise reported as `degenerate_geometry`.
  Without it, results are unchanged bit for bit. Prompted by the solver survey: EXCALI (2026)
  documents a similar `plane_normal` argument in its README. g-lam's version was designed and
  written independently from first principles (no EXCALI code was read for it); supplying the
  plane for antipodal endpoints is a long-standing idea.
- **Units:** time is rescaled by an exact power of two as well as length, so problems in any
  units are solved as long as the answer is representable. Unrepresentable answers or
  derivatives are reported as `invalid_input` instead of being returned as inf. Typical units are passed through bit for bit.

### Interfaces
- Public C++ API `glam/lambert.hpp`:
  - `solve`, `solve_all`, `sensitivities`, `solve_batch`;
  - `max_revolutions` and `minimum_tof`;
  - `glam::Status` error reporting, thread-safe, `noexcept`.
- C API status codes: 0 ok, 1 no solution, 2 invalid input, 3 degenerate geometry,
  4 not converged. `glam_max_revolutions`, `glam_minimum_tof` and `glam_status_string`.
- Derivatives with respect to mu (`glam::mu_sensitivities`, `geelam.mu_sensitivities`). They are
  exact, from the scaling z(r, t; mu) = sqrt(mu) w(r, t sqrt(mu)), at no extra cost.
- Python:
  - installable package (`pip install .`, scikit-build-core);
  - exception hierarchy (`GlamError`, `InvalidInputError`, `NoSolutionError`,
    `DegenerateGeometryError`, `ConvergenceError`);
  - `Solution` named tuples, `max_revolutions`, `minimum_tof`;
  - `python -m geelam.validate`, an independent validator using 50-digit constructed problems.
- MATLAB/Octave:
  - error identifiers `glam:noSolution` and others;
  - `glam_max_revolutions`, `glam_minimum_tof`, `glam_build`;
  - the tests include 3,248 high-precision reference cases.

### Build and packaging
- CMake project:
  - `glam::glam` header-only target and `glam::glam_c` shared library;
  - install rules, `find_package(glam)` support, pkg-config file.
- CI on Linux (GCC, Clang), macOS and Windows (MSVC):
  - Python 3.9–3.13 and GNU Octave;
  - ASan/UBSan and TSan builds;
  - a downstream `find_package` consumer test.
- Release workflow building wheels for Linux, macOS (x86-64 and arm64) and Windows.
- Windows campaign scripts (`windows/`): `RUN_ME.bat` repeats the M2 campaign (unit tests,
  timing, survey, ablation, accuracy on 2.6 M problems, derivatives) with GCC 16.2 and Clang
  and resumes after a restart. The hand-started workflow *Windows accuracy (2.6 M)* runs the
  accuracy steps on GitHub (`results/windows_github/`).

### Solver
- Non-convergence is detected and reported (`not_converged`) instead of returning the last
  iterate. It was never observed on any validation set.
- Residual-based stopping (|T(x) − T*| ≤ 8 ulps) near the multi-revolution minimum time. There,
  noise in T(x) can keep the step test from ever being met; with the residual test those cases
  converge in about 7 iterations instead of running to the 60-iteration cap. Accuracy is unchanged within the
  conditioning floor.
- Exact power-of-two rescaling of extreme input magnitudes (no overflow of |r|⁴ intermediates; tested from 1e-100 to 1e100).
- `-ffast-math` is rejected at compile time.
- `M_PI` replaced by a constant (portable to MSVC).

### Defects found and fixed during pre-release validation
- Velocity reconstruction at extreme radius ratios. The chord nearly radial (ρ = (R1 − R2)/c → ±1)
  made the radial terms cancel, giving errors up to about 1e-12 at κ ≈ 1e-16. The terms are now
  rewritten exactly, without cancellation. This also applies to the sensitivities.
- Near-parabolic zero-revolution transfers (|x − 1| < 1e-3). The derivative recursions lose
  accuracy there, so the accepted step could be about 1e-12 off. One Newton correction now
  restores full accuracy.
- Both defects were found on 1,000,000 constructed problems. The worst error relative to the
  conditioning floor went from 3,231κ to 24κ.
- `geelam.validate.conditioning` (validation tooling, not the solver). Near a multi-revolution
  minimum the slope of t(z) is close to zero. The fixed-slope polish of a perturbed problem
  could then throw z far outside its branch, where evaluating t(z) is astronomically slow (it
  hung). When local bracketing was the fallback, it could also report "existence undetermined"
  for problems whose solution count does not change. The polish is now confined to 1e-8 of the
  root, and the fallback solves the perturbed problem from scratch. All 340 "undetermined" cases
  in the tight near-minimum set are confirmed by an independent root count, and every other set's
  κ is bit-for-bit unchanged.
- Strongly hyperbolic transfers (TOF below 1e-8 of the parabolic time): cancellation in
  cosh ψ gave NaN on 16 of 3,000 cases.
- Multi-revolution solutions within 1e-9 of x = +1: a zero-revolution derivative shift was
  applied, costing 60 iterations and about 1e-9 error.
- The long/short branch names were swapped relative to the physics. "long" now always has
  the larger semi-major axis.

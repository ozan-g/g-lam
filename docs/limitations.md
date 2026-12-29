# Limitations

This page lists what g-lam does not do, where its accuracy is limited by the problem rather
than the solver, and what has not been verified yet. Each claim elsewhere in the documentation
should be read together with this page.

## 1. Scope: what g-lam is not

| not provided | consequence / alternative |
|---|---|
| **Perturbed dynamics** (J2, drag, third bodies, solar pressure) | g-lam solves the two-body (Keplerian) problem only. Perturbed targeting needs a shooting method, for which g-lam can supply the initial guess and its derivatives. |
| **Low-thrust, multi-leg or flyby sequences** | One conic arc per call. Sequences are built by the caller. |
| **Extended precision** | Double precision only. There is no long double, quad or multiprecision path. For a 50-digit answer to a single problem use `geelam.validate.reference_solution` (Python, slow). |
| **Third-order derivatives** | First and second order with respect to (r1, r2, tof); derivatives in mu follow exactly from those (`mu_sensitivities`). |
| **Second derivatives at very short chords** | When r2 nearly coincides with r1 (chord c ≪ R), H loses accuracy as about 5·ε·R/c: 2e-7 at c/R = 1e-9, 3e-4 at c/R = 1e-12. J and the velocities are not affected (J at most 5e-13 at every chord). Above c/R = 1e-7, H is better than 3e-9. Measured in `docs/sensitivities.md` (short chords). |
| **GPU batches** | Batches use vector registers and threads of the CPU: 2 lanes on ARM, 4 on x86-64 with AVX2 and FMA. x86-64 processors without them, and C++ code compiled without `-mavx2 -mfma` (or `-march=native`), use the scalar solver. AVX-512 code exists but is off by default and has never been run. |
| **Special treatment of grids** | A porkchop grid is solved as an ordinary batch. Warm starts from neighbouring dates were tried and rejected ([version_2.md](version_2.md) §6). |
| **A guaranteed error bound** | `error_estimate` held on all 1.4 million solutions of the reference sets, and on 5.3 million answers of the safeguarded solver, but it is an estimate, not a proof. Cases above it were found, and fixed, shortly before the release ([version_2.md](version_2.md) §5). |
| **Flight-software qualification** | Not developed or verified to DO-178C, ECSS-E-ST-40C or NASA-STD-8739.8. There is no MC/DC coverage analysis. |
| **Rectilinear (radial) transfers** | r1 and r2 on the same ray (0°) return `degenerate_geometry`; antipodal endpoints (180°) need a plane normal; see §2.1. |
| **Plane normal in MATLAB and batches** | The plane-normal option is in the C++, C and single-problem Python interfaces only. |

## 2. Accuracy limits set by the problem (no double-precision solver can do better)

g-lam's errors are measured against the exact solution of the *given double-precision inputs*.
Three geometries are ill-conditioned: the exact answer itself changes when the inputs change by
one rounding. The **conditioning floor κ** of a problem is the largest relative change of the
exact solution when any one input moves by one ulp. In all validation, κ is computed with the
50- or 60-digit references (`python/geelam/validate.py`, `validation/condition.py`). g-lam is graded
against max(1e-8, 10κ) in addition to the plain 1e-8 threshold.

### 2.1 Transfer angle near 0° or 180°
- **The geometry.** As the angle approaches 180°, the transfer plane is defined only by the
  rounding of r1 × r2.
- **Accuracy.** κ grows roughly like ε/|θ − π|. Within about 1e-8 rad of 180°, the velocity
  *direction* is uncertain at the 1e-8 level for every solver.
- **At exactly 180°** the plane is undefined by r1 and r2. Without a plane normal g-lam returns
  `degenerate_geometry` instead of choosing an arbitrary plane, as some other solvers do. With a
  plane normal (`Options::plane_normal`, `glam_solve_plane`, `plane_normal=`) it solves in the
  plane through r1 and r2 whose normal is closest to the one given. The same applies within
  rounding of 180° (|r1 × r2| ≤ 4ε|r1||r2|), where the computed r1 × r2 is mostly rounding noise. The
  result is the limit of nearly antipodal transfers in that plane (checked to 1e-8 against a
  transfer 1e-9 rad from 180°). Sensitivities are not defined there and are reported as
  `degenerate_geometry`.
- **At exactly 0°** (same ray) the problem stays `degenerate_geometry`, with or without a normal.
- **What counts as exact.** Vectors on one line rarely give a computed r1 × r2 of exactly zero, so
  g-lam treats |r1 × r2| ≤ 2ε|r1||r2| (about 4e-16 rad) as collinear. In 80 million random
  collinear pairs the residue never exceeded 1.2ε. Version 1.0.0 tested for exactly zero and, on
  builds with fused multiply-add (all ARM builds by default), returned `ok` with an arbitrary plane.

### 2.2 Nearly coincident endpoints (chord ≪ |r|)
- **Why.** One rounding of r1 or r2 changes the chord by about ε|r|. The relative error of
  any quantity that depends on the chord is therefore about ε|r|/c.
- **Measured.** κ reaches 1e-4 for c/|r| = 1e-12 (`docs/generalisation.md`, sigma_tiny).
- **Result.** g-lam reaches this floor; it does not beat it.

### 2.3 Multi-revolution times of flight within ~1e-10 of the minimum
- **The geometry.** At T_min(M) the two branches merge into a double root, so the solutions
  are sensitive to rounding: κ ~ sqrt(ε / (T/T_min − 1)).
- **Existence becomes undetermined.** Within about 1e-16 relative of T_min, the double inputs
  no longer decide whether a solution exists.
- **On the deliberately ill-posed set mrev_tight** (tof within 1e-16…1e-14 of T_min), version 2.0
  decides existence as the 50-digit reference does on every problem, with errors below 1e-15, because it
  switches to double-double arithmetic near the minimum. Version 1.0 was wrong on 276 of them. The
  sensitivity to the inputs remains: a different rounding of tof can still make the solution disappear.

## 3. Verification gaps

| gap | status |
|---|---|
| **No independent validation yet.** Every result in this repository was produced by the author, with the author's test sets, references and wrappers. | No one else has reproduced them yet. `docs/independent_validation.md` is written for whoever does, with the command that checks each claim. |
| **Timing on x86-64 and Windows.** Other solvers were timed against g-lam on one Apple M2 core only. On x86-64 Linux, 2.0 was timed against 1.0, on three shared cloud machines ([version_2.md](version_2.md) §3). | Accuracy on Windows x86-64 is measured for 1.0: 2.73 M problems on GitHub Actions (AMD EPYC), GCC 16.2 and Clang 23, 0 errors beyond 10κ outside the ill-posed mrev_tight (`results/windows_github/`). Timing on Windows is not: the scripts in `windows/` run the campaign on any quiet Windows PC. Speed ratios may differ on other microarchitectures. |
| **Other platforms.** Linux on ARM (e.g. Graviton, Ampere) has not been tested, and the AVX-512 code has never been run. Intel Macs have had only the Python tests and a short accuracy check, when the release wheel is built. | The unit tests and the accuracy check are portable C++ and Python. Results may differ there by a few ulps (different libm, FMA contraction); no failures are expected but none have been measured. |
| **MATLAB itself.** The MEX interface is tested in GNU Octave (locally and in CI). | Not yet run in MATLAB. The source is standard MEX C API. |
| **Fortran competitors compiled with gfortran only.** ivLam was designed with Intel Fortran. | ivLam with Intel ifx is untested. Its speed relative to g-lam may change. |
| **Arora–Russell (2013)** is benchmarked through the Fortran Astrodynamics Toolkit port, not the authors' code. | That code is not public. Its errors may come from the port. |
| **Real-world scenarios** use approximate published orbital elements and JPL's approximate planetary ephemeris, with randomised phases where an epoch is not essential. The LEO/GEO populations are synthetic. | Geometry is representative; these are not reconstructions of flown missions. |
| **Coverage of the problem space.** The constructed sets missed one defect (fixed; `docs/failure_analysis.md` §4), found only by a search aimed at the solver's thresholds (`validation/hunt.py`). | Other corners may exist that neither the sets nor that search reached. With 1.0 the search also flagged one multi-revolution problem at σ = 0.03 with error 101 κ (1.6e-11, below 1e-8), whose cause was not analysed. With 2.0 the largest is 15 κ, on 336,784 other problems. |
| **Competitor failure counts** depend on our thresholds (1e-8, or 10κ) and on our wrappers. | Each wrapper's fidelity was checked against the original code (`docs/benchmark_fairness.md`). |

### Added by 2.0

| gap | status |
|---|---|
| **Parts of the 1.0 campaign not repeated on 2.0:** ablation, survey of Python solvers, Windows accuracy on the 2.6 M problems. | Everything else has ([version_2.md](version_2.md) §8–9). |
| **Running an x86-64 build on Apple Silicon** can give wrong derivatives. | This is not a fault of g-lam. Apple's Rosetta translation gets some AVX sequences wrong: the derivative tests failed there until harmless jumps were inserted between instructions, and the same code passes natively on ARM. C++ programs compiled for x86-64 with AVX and run under Rosetta may therefore return wrong derivatives, in 1.0 too. The C library and Python package compute derivatives without AVX. On Apple Silicon, build for ARM. |
| **Fastlambert's vector mode** has not been compared. | It needs AVX-512 on Linux. |
| **McElreath's method was tested through lamberthub's Python version**, ported to C++. The authors' own MATLAB code was not run. | Its failure counts may not represent the authors' code ([benchmark_fairness.md](benchmark_fairness.md) §3). |
| **The other solvers are fixed versions**, listed in [THIRD_PARTY.md](../THIRD_PARTY.md). Some, EXCALI among them, are under active development. | Later versions may be faster or more accurate than the tables show. |

### Added by 2.1

| gap | status |
|---|---|
| **The direct solver has been timed on one computer,** an Apple M2. | Its answers were checked on x86-64 too, under Apple's Rosetta translation and in CI, but its speed there is unknown. |
| **Batch speed was not compared with other solvers.** | EXCALI, ConfluentContour, ivLam and Fastlambert have batch modes; only single calls were compared ([results_v2_1.md](results_v2_1.md)). |
| **GCC builds and most mission scenarios were not timed again.** | Those comparisons are of 2.0, whose kernel the C++ headers and MATLAB still use ([results_v2.md](results_v2.md)), and of EXCALI's older, slower version. |
| **`solve` and `sensitivities` take different paths in the C library and Python.** | Their velocities can differ in the last digits. The derivatives, and the velocities returned with them, are those of 2.0. |
| **9 of the 200,000 problems in the timing set `nearsame` have a flight time of 0,** from cancellation in the generator. | Every solver refuses them at once. The effect on a mean over 200,000 problems is below 0.01%. The accuracy sets have none. |

## 4. Engineering limits

- **No fast-math.** The headers refuse to compile under `-ffast-math`/`-Ofast`
  (`__FAST_MATH__`). Those flags would undo the cancellation-free formulas. MSVC `/fp:fast` is
  not detected; do not use it.
- **Batch = single, bit for bit,** in the C library, Python and MATLAB. In header-only C++ compiled by GCC
  it needs `-ffp-contract=off`; by default GCC changed the last digit on 96 of 1.16 million problems
  (by at most 5e-16; `results/v2/gcc_accuracy.txt`).
- **Revolutions.**
  - `M` is a C `int`; Python rejects anything larger. Validation covers M up to 1e8.
  - `solve_all` allocates O(max_revs) memory and caps the search at the bound floor(T/π).
- **Magnitudes.**
  - Extreme magnitudes are rescaled internally by exact powers of two in length and in time
    (`docs/usage.md`, Units). For example |r| = 1e250 with mu = 1 and tof = 1e250 is solved.
  - Rejected as invalid input only when the answer itself cannot be represented in double
    precision (dimensionless time, velocities or a derivative out of range).
  - Tested with independent length and time scalings from 2^−1000 to 2^1000.
  - **Derivatives stop at extremely long and short flights.** `sensitivities` returns `not_converged` when the time of
    flight is above about 1e24 or below about 1e-76 in units of √(s³/2μ), s being the semiperimeter (1e24 of them are
    about 1e19 years in low Earth orbit), because the derivatives overflow; 1.0 does the same. `solve` still works there. Inside
    the limits the Jacobian was checked up to 1e22 and down to 1e-76.
- **Python overhead.** A single call from Python costs 3–4 µs on an M2 (5 µs with
  second-order sensitivities). Most of it is ctypes argument handling; the solve itself is
  about 0.1 µs. For many problems use the batch form (arrays of shape (n, 3)): it runs at C++
  speed (26 ns per problem on one thread, 8 ns on four, on an M2).
- **Lookup tables.** The starting-guess tables are fitted offline (`tools/tablegen`).
  - Correctness never depends on them: a guess is refined until a step meets the acceptance test, and
    otherwise by a bracketed, safeguarded iteration.
  - Outside their fitted range they fall back to analytic guesses. That costs iterations,
    never correctness (`docs/generalisation.md`).
- **Package name.** The PyPI distribution is `g-lam`, imported as `geelam`. The import name is
  not `glam` because an unrelated PyPI package of that name exists.
- **API stability.** Stable from 1.0: `include/glam/lambert.hpp`, `include/glam/glam_c.h`, the
  Python package and the MATLAB functions. Not stable: the low-level functions in `glam.hpp`
  and `sens.hpp`.

## 5. Where another solver is better

Reported so that nobody has to find them. For 2.1, through the C library, the current list is in [results_v2_1.md](results_v2_1.md) §3. The one below was measured with 2.0 (the C++ headers), unless marked 1.0,
and with EXCALI's version of 27 November 2026; every table is in [results_v2.md](results_v2.md). The accuracy differences are small in absolute terms: wherever another solver has a
smaller largest error, g-lam's is at most 8.3e-13, more than 10,000 times below the failure limit of 1e-8.

Solvers that skip much of a set are not listed as faster. With nearly coincident endpoints ivLam1 and ivLam2 take 185 and 325
cycles against g-lam's 366, but decline 69% of the problems. On long flights ivLam1 is level (265–268 against 264) and
declines 65%. g-lam solves all of them.

| case | better solver | margin |
|---|---|---|
| Worst-case accuracy on 5 of the 19 sets compared | Fastlambert, ConfluentContour, Izzo, EXCALI | main 4.0e-15 vs 1.0e-14 and constructed zero 2.2e-14 vs 8.4e-14 (Fastlambert); near360 7.5e-13 vs 8.3e-13 (ConfluentContour); mrev100 1.5e-13 vs 2.3e-13 (Izzo); mrev1000 1.5e-14 vs 5.8e-14 (EXCALI). None is beyond 10κ. |
| Median accuracy on 4 of the 19 | ivLam2, EXCALI | hyperbolic 2.6e-16 vs 2.9e-16, near0 2.2e-16 vs 2.4e-16, constructed hyperbolic 1.8e-16 vs 3.0e-16 (ivLam2); nearpara 3.1e-16 vs 3.3e-16 (EXCALI) |
| Robustness on the 2.6 M constructed problems | tied with EXCALI | Neither has an error beyond max(1e-8, 10κ). EXCALI does have errors above 1e-8, up to 1.6e-4, on near-singular problems. |
| Largest error on 14 of 21 mission scenarios | Fastlambert (5), Gooding (3), ConfluentContour (3), Izzo (2), EXCALI (1) | all at rounding level: g-lam's largest is 3.5e-13 (Jupiter moons, multi-rev; ConfluentContour 4.8e-14) |
| First derivatives | 1.0 | 263 ns against 258; the derivative code became more accurate in 2.0, not faster |
| Derivatives on well-conditioned problems (1.0) | ivLam2 (Russell 2022) | On 212 of 1,736 near-singular-family problems that both solve, ivLam2's J is more than 2× more accurate. g-lam's J error is at most 2.4e-15 on those, its H error at most 4e-13. ivLam2 by design declines chords c/R ≲ 1e-3, which g-lam solves (`docs/sensitivities.md`). |
| Vector batches on AVX-512 servers | unknown | Fastlambert has a mode for them; g-lam's is untested there |

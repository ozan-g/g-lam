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
| **Second derivatives at very short chords** | When r2 nearly coincides with r1 (chord c ≪ R), H loses accuracy as about 5·ε·R/c: 2e-7 at c/R = 1e-9, 3e-4 at c/R = 1e-12. J and the velocities are not affected. Above c/R = 1e-7, H is better than 3e-9. Measured in `docs/sensitivities.md` (short chords). |
| **GPU or SIMD batch kernels** | The batch API runs the scalar solver on CPU threads. |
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
  rounding of 180° (|r1 × r2| ≤ 4ε|r1||r2|), where the computed r1 × r2 is rounding noise. The
  result is the limit of nearly antipodal transfers in that plane (checked to 1e-8 against a
  transfer 1e-9 rad from 180°). Sensitivities are not defined there and are reported as
  `degenerate_geometry`.
- **At exactly 0°** (same ray) the problem stays `degenerate_geometry`, with or without a normal.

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
- **On the deliberately ill-posed set mrev_tight** (tof within 1e-16…1e-14 of T_min), no
  solver is reliable. Counting only errors beyond 10κ, Izzo's solver does slightly better than
  g-lam (`docs/generalisation.md`). This is the only set on which g-lam does not have the fewest
  failures (alone or tied).

## 3. Verification gaps

| gap | status |
|---|---|
| **No independent validation yet.** Every result in this repository was produced by the author, with the author's test sets, references and wrappers. | No one else has reproduced them yet. `docs/independent_validation.md` is written for whoever does, with the command that checks each claim. |
| **Timing on x86-64 and Windows.** All timings are from one Apple M2 core, measured before the near-parabolic derivative fix (`docs/failure_analysis.md` §4; old/new difference −6% to +2.2%). | Accuracy on Windows x86-64 is measured: 2.73 M problems on GitHub Actions (AMD EPYC), GCC 16.2 and Clang 23, 0 errors beyond 10κ outside the ill-posed mrev_tight (`results/windows_github/`). Timing there is not: the scripts in `windows/` run the campaign on any quiet Windows PC. Speed ratios may differ on other microarchitectures. |
| **Other platforms.** Linux on ARM (e.g. Graviton, Ampere), Intel CPUs with AVX-512 and Intel Macs have not been tested. | The unit tests and the accuracy check are portable C++ and Python. Results may differ there by a few ulps (different libm, FMA contraction); no failures are expected but none have been measured. |
| **MATLAB itself.** The MEX interface is tested in GNU Octave (locally and in CI). | Not yet run in MATLAB. The source is standard MEX C API. |
| **Fortran competitors compiled with gfortran only.** ivLam was designed with Intel Fortran. | ivLam with Intel ifx is untested. Its speed relative to g-lam may change. |
| **Arora–Russell (2013)** is benchmarked through the Fortran Astrodynamics Toolkit port, not the authors' code. | That code is not public. Its errors may come from the port. |
| **Real-world scenarios** use approximate published orbital elements and JPL's approximate planetary ephemeris, with randomised phases where an epoch is not essential. The LEO/GEO populations are synthetic. | Geometry is representative; these are not reconstructions of flown missions. |
| **Coverage of the problem space.** The constructed sets missed one defect (fixed; `docs/failure_analysis.md` §4), found only by a search aimed at the solver's thresholds (`validation/hunt.py`). | Other corners may exist that neither the sets nor that search reached. The search also flagged one multi-revolution problem at σ = 0.03 with error 101 κ (1.6e-11, below 1e-8); its cause has not been analysed. |
| **Competitor failure counts** depend on our thresholds (1e-8, or 10κ) and on our wrappers. | Each wrapper's fidelity was checked against the original code (`docs/benchmark_fairness.md`). |

## 4. Engineering limits

- **No fast-math.** The headers refuse to compile under `-ffast-math`/`-Ofast`
  (`__FAST_MATH__`). Those flags would undo the cancellation-free formulas. MSVC `/fp:fast` is
  not detected; do not use it.
- **Revolutions.**
  - `M` is a C `int`. Validation covers M up to 1e8.
  - `solve_all` allocates O(max_revs) memory and caps the search at the bound floor(T/π).
- **Magnitudes.**
  - Extreme magnitudes are rescaled internally by exact powers of two in length and in time
    (`docs/usage.md`, Units). For example |r| = 1e250 with mu = 1 and tof = 1e250 is solved.
  - Rejected as invalid input only when the answer itself cannot be represented in double
    precision (dimensionless time, velocities or a derivative out of range).
  - Tested with independent length and time scalings from 2^−1000 to 2^1000.
- **Python overhead.** A single call from Python costs about 3 µs on an M2 (5 µs with
  second-order sensitivities). Most of it is ctypes argument handling; the solve itself is
  about 0.1 µs. For many problems use the batch form (arrays of shape (n, 3)): it runs at C++
  speed (112 ns per problem on one thread, 33 ns on four).
- **Lookup tables.** The starting-guess tables are fitted offline (`tools/tablegen`).
  - Correctness never depends on them: every guess is refined by a bracketed, safeguarded
    iteration.
  - Outside their fitted range they fall back to analytic guesses. That costs iterations,
    never correctness (`docs/generalisation.md`).
- **Package name.** The PyPI distribution is `g-lam`, imported as `geelam`. The import name is
  not `glam` because an unrelated PyPI package of that name exists.
- **API stability.** Stable from 1.0: `include/glam/lambert.hpp`, `include/glam/glam_c.h`, the
  Python package and the MATLAB functions. Not stable: the low-level functions in `glam.hpp`
  and `sens.hpp`.

## 5. Where another solver is better

Reported so that nobody has to find them:

| case | better solver | margin |
|---|---|---|
| Zero-rev speed on near-parabolic, near-0° and near-180° transfers (clang build) | ivLam1 (Russell 2019) | 2–10% faster (96 vs 107, 107 vs 111, 109 vs 111 ns); also 4% on the GEO IOD scenario. Under GCC, g-lam is faster on all three. ivLam1 needs a 68 MB–7.5 GB coefficient table, has no multi-revolution mode, and declines 65–69% of long-TOF and near-same problems. The near-parabolic gap grew from about 3% to 10% with the 1.0 accuracy fix there (+6 ns, `results/fix_cost_ab.txt`). |
| Earth–Mars porkchop, worst-case accuracy | Gooding (1990) | 6.7e-15 vs 7.6e-15 (both at rounding level) |
| Derivatives on well-conditioned problems, at rounding level | ivLam2 (Russell 2022) | On 212 of 1,736 near-singular-family problems that both solve, ivLam2's J is more than 2× more accurate. g-lam's J error is at most 2.4e-15 on those, its H error at most 4e-13. ivLam2 by design declines chords c/R ≲ 1e-3, which g-lam solves (`docs/sensitivities.md`). |
| Robustness | tied with EXCALI (Abdelkhalik lab, 2026) | Both have zero failures on the 74,584 survey problems and on the 2.6 M constructed problems (docs/solver_survey.md §3.2). g-lam is faster (EXCALI takes 1.6–2.1× g-lam's time on zero-revolution problems, 1.15× with nearly coincident endpoints, and 1.3–1.7× on multi-revolution problems) and better on mrev_tight (117 vs 586). EXCALI's worst errors are larger, though inside the failure threshold (5.7e-9 against 5.0e-14 on the 1 M typical zero-revolution problems). |
| mrev_tight (ill-posed, §2.3) | Izzo (2015) | 91 vs 117 cases beyond 10κ. Every one of g-lam's 282 differing existence decisions has a time of flight within 4.4e-16 (2 ulps) of the exact minimum, where the double inputs cannot decide existence (`results/tight_existence.txt`). |

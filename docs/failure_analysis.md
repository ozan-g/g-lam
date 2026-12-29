# Why the other solvers fail: root causes

> **Measured with g-lam 1.0.** Version 2.0 changed the solver core; the same
> tables for 2.0, next to 1.0 and every other solver, are in [results_v2.md](results_v2.md).

**Question a reviewer will ask:** "You report failures for the other solvers. Are they real,
or artefacts of your harness?"

For every failure count in our tables we identified the mechanism.
- **Categories** come from `bench_same why` and `mwhy` (`results/failure_categories_m2.txt`):
  - **refused**: the solver returned an error status;
  - **nonfinite**: it returned NaN or Inf without signalling an error;
  - **wrong**: it returned a finite answer more than 1e-8 from the 60-digit reference.
- **Mechanisms** were traced with `src/bench/diag_fail.cpp` and single-case traces.
- **Status:** [M] for counts. Mechanisms are [M] where traced and [A] where inferred from the
  solver's own documented limits.

## 1. Summary by solver

| solver | where it fails (zero-rev, of 5000 or 3000) | category | mechanism |
|---|---|---|---|
| **Izzo 2015** (kep3/pykep) | longtof 1789 (36%), ultralong 510 + 78 | **nonfinite** (silent NaN) | **[M] traced.** Starting guess x₀ = −(T−T00)/(T−T00+4) gives 1+x ∝ 1/T, but the true asymptote is 1+x ∝ T^(−2/3). The unsafeguarded Householder step from this poor guess jumps past x = −1. In x2tof the Lancaster branch then takes acos or log of an argument outside its domain (traced: g = x·z − λE = −1.0000009 at iteration 1). All 1789 NaN cases follow this path. |
| | nearsame 393 wrong, 58 at the 15-iteration cap; sigma_tiny 1244 | wrong | **[M]** The Lancaster/Lagrange TOF expressions cancel catastrophically as λ → ±1. Izzo's T(x) has a relative error of up to 1.7e8 there (`docs/tof_formulation.md`), so the iteration converges to a wrong root or stalls. |
| | ultrafast 118 | nonfinite | **[A]** Same overshoot mechanism at the hyperbolic extreme (x ~ 1e8–1e9). |
| **ivLam2** (Russell 2022) | nearsame 3457 (69%), sigma_tiny 3000, ultrafast 3000 | **refused** | **[M] by its own codes.** info = −1 means "tau out of bounds, r1 ≈ r2 singularity" (nearsame, sigma_tiny). info = −2 means "TOF too small on the zero rev, i.e. too hyperbolic, violates the interpolation domain" (ultrafast: TOF below 1e-3 of the parabolic time). These are designed refusals at the edges of its fitted domain, and are reported honestly by the code. |
| | multi-rev near the minimum time: 951 / 930 of 1500 | refused (existence) | **[A]** It reports info = 5, "TOF too low or extremely close to the bottom of the curve", for cases that do have solutions. The double-root region near T_min is treated as "no solution". |
| **ivLam1** (Russell 2019, hi-res) | longtof 3250 (65%), ultralong 3000 | refused | **[A]** Its zero-rev interpolation domain ends at a finite TOF; beyond it the solver returns an error instead of extrapolating. The same holds at the hyperbolic end (ultrafast 2270). This is exactly the hard-domain-edge behaviour the ablation component R3 is designed to avoid (docs/ablation.md §3). |
| | nearsame 3457 | refused | **[A]** Same singular-geometry guard as ivLam2. |
| **Gooding 1990** | multi-rev M ≥ 100: 1715 / 883 / 952 / 959 wrong; hugeM 1445 | **wrong** | **[M] by experiment.** The iteration count is fixed at 3 Halley steps, which is too few from this starting guess at large M: with 12 steps and nothing else changed, M = 100 and 1000 have no failures. At M ≥ 10,000 the 2π-per-revolution loop that recovers M from the total angle also loses digits: 12 steps still leave 221 and 959 failures, and passing M directly as well leaves none at any M up to 100,000. The counts here are for the original algorithm. Zero-rev Gooding is robust everywhere: one wrong case on nearsame, and the only failures on sigma_tiny are within that set's conditioning floor (§2). |
| **McElreath 2025** | hyperbolic 1115, nearpara 1127, nearsame 2525, ultralong 2498, ultrafast 2450; multi-rev near minimum 866 | mostly **refused** (non-convergence within 35 iterations) | **[A]** The complex-variable formulation puts hyperbolic transfers on the imaginary axis. Near the parabola (x = 0, where the real and imaginary axes meet) and at the extremes, the cubic Householder update with its three nested fallbacks does not settle within the iteration cap. This is lamberthub's version of the method, ported to C++; the authors' own code was not run. The fidelity check (docs/benchmark_fairness.md §3) shows lamberthub's Python behaves much the same, except on nearly coincident endpoints, where the port fails more often. |
| **Vallado (lambertuniv)** | hyperbolic 3557, longtof 2217, ultralong/ultrafast all, near0 856 | **refused** | **[A]** The bisection bounds are fixed at psi ∈ [−16π², 4π²]. Strongly hyperbolic solutions lie below −16π², and very long TOFs need psi within a hair of 4π². The Earth-tuned starting value is also far off outside LEO-like TOFs. Within its intended range (the main set in LEO units), 8% failures. |
| **Battin (Vallado's lambertbattin)** | near0 599, near360 394, near180 401, hyperbolic 1398 | **wrong** | **[A]** Velocities come from `lambhodograph`, which picks the sign of the radial component by a test that degenerates when sin(Δν) → 0 (0°, 180°, 360°), and the hyperbolic continued fraction converges slowly. Successive substitution also stops at a fixed 1e-10 on x, which explains the 1e-12–1e-9 errors on typical cases. |
| **Avanzini 2008** | near0/near360 ~700, nearsame 2318 | refused or wrong | **[A]** The transverse-eccentricity parameterisation degenerates when the chord direction aligns with r1 (near 0° and 360°), and the secant method on log(TOF) then stalls. |
| **Gauss 1809** | nearly everything except short arcs | refused | **[P]** Gauss's method is valid only for small transfer angles (the series X(x) diverges). It succeeds on the GEO short-arc scenario, as expected. |
| **Arora–Russell 2013** (toolkit port) | ultralong 3000 refused; ultrafast 2414 wrong; near180 30 wrong | refused or wrong | **[A]** The toolkit port's solver bounds and tolerances; it is not the authors' own code. Errors of 1e-11 to 1e-6 on near-180° cases come from the cosine-transformation variable's conditioning there. |

## 2. Failures that are not failures: the conditioning floor
Some sets are close to *ill-posed in double precision*: the exact answer itself moves by more
than 1e-8 when the inputs change by one rounding.
- `validation/condition.py` measures, per case, κ: the largest relative change of the exact
  (60-digit) solution under three random relative input perturbations of ±1.1e-16.
- No double-precision solver can be held to an accuracy better than κ.

| set | median κ | p99 κ | max κ | consequence |
|---|---|---|---|---|
| nearsame | 1.5e-13 | 2.2e-9 | 6.9e-9 | g-lam's max error 1.6e-9 is at the floor |
| near180 | 7.3e-15 | 3.0e-13 | 6.3e-12 | g-lam and Gooding agree exactly here (1.2e-12): both at the floor |
| x_sigma_tiny (chord 1e-12 … 1e-3 of the radius) | 1.8e-10 | **7.9e-5** | 1.1e-4 | the 791 / 930 "failures" of g-lam / Gooding at the 1e-8 threshold are at or below κ |
| mrev_nearmin1 / 10 | 5.4e-12 / 4.0e-12 | 1.1e-9 / 2.5e-9 | 2.7e-9 / 3.0e-8 | the near-minimum errors (6.5e-9 / 3.7e-8) are within a few κ; none beyond 10κ |
| mrev_nearsame1 | 2.3e-13 | 1.5e-9 | 5.2e-9 | g-lam 9.4e-10: at the floor |

The harness reports a second failure count, err > max(1e-8, 10κ) ("fails>10k"), whenever a
conditioning file is given (`bench_same acc <cases> <ref> <cond>`).

## 3. g-lam's own failures found by this study (now fixed)
The out-of-domain study (`docs/generalisation.md`) found two real defects in g-lam. Both are
fixed, and both fixes were checked against every accuracy set with no regression:
1. **Strongly hyperbolic transfers** (TOF below 1e-8 of the parabolic time, x ~ 1e8–1e9):
   - *Fault:* cosh ψ = xy − λE cancelled catastrophically (xy ≈ λx²), so log() received a
     value ≤ 0 → NaN, and 16 of 3000 cases came back wrong.
   - *Fix:* use the exact identity xy − λ(x² − 1) = xη + λ, which is free of cancellation.
   - *Result:* 0 failures, max error 2.1e-15.
2. **Multi-rev solutions extremely close to x = +1** (T* ~ 1e9–1e17 × T_min):
   - *Fault:* the derivative shift that protects the zero-rev 0/0 at the parabola (x = 1) was
     also applied to multi-rev, where x = 1 is a pole. Derivatives were evaluated 1e-6 away
     from the iterate, which broke convergence (60 iterations, errors around 1e-9).
   - *Fix:* apply the shift to zero-rev only.
   - *Hardening:* the singular ends of the domain are now never crossed by the relaxed
     bracket test, and the stopping step is floored at 4 ulps.
   - *Result:* p99.9 error 1.8e-15, at most 2 iterations.

## 4. A defect found by a targeted search (now fixed)
After the studies above, `validation/hunt.py` looked for defects where they are most likely:
both sides of every hand-picked threshold in the solver, combinations of hard features, retrograde
transfers and an adversarial search (415,978 problems, fresh seeds, graded against a 50-digit
universal-variable reference). It found one defect, which none of the constructed sets covered:
- **Where.** Zero-rev, nearly coincident endpoints on the short way (λ → +1, σ below about
  1e-4), with a time of flight near the parabolic one (|x − 1| below about 1e-3). A follow-up scan
  of that corner left 3,694 of 29,979 problems unsolved, almost all of them for σ < 1e-5.
- *Fault:* Izzo's first derivative T′ = (3Tx − 2 + 2λ³x/y)/(1 − x²) forms 2 − 2λ³x/y ≈ 3σ² by
  cancellation, so for σ² ≪ 1 it carried no correct digits (even its sign was wrong). The
  safeguarded iteration then fell back to bisection-like steps and stopped at 60 iterations with
  `not_converged`. It failed loudly, never with a wrong answer. T itself was accurate.
- *Fix:* the exact identity y − λ³x = η + σ²λx (η = y − λx, already computed without
  cancellation by the time-of-flight routine) gives T′ = (3Tx − 2(η + σ²λx)/y)/(1 − x²).
- *Result:* on the same 2,998 scan problems, 356 unsolved before and 0 after; on 29,982, 0
  beyond max(1e-8, 10κ), with err/κ at most 0.7 for λ > 0 (λ < 0 is unchanged). The flagged problems converge in 3 iterations. On every committed accuracy set and
  the 2.6 M constructed problems, the error distribution is unchanged (err/κ > 10: 124 problems
  before and after; no failures before or after). The largest single change is the worst
  multi-rev error, 7.8e-11 → 7.3e-10 on a problem with κ = 5.4e-10 (1.3 κ). Regression set: `data/acc_hunt_nearpar*.bin`
  (`validation/make_hunt_regression.py`), 60 rows of it in the unit tests.
- The full search rerun on the fixed code: 0 failures in 369,708 problems
  (`results/hunt/hunt_summary_fixed_20261129.txt`).
- Details, timings and the full per-set comparison: `results/hunt/hunt_fix_verification_20261129.txt`.

## 5. Defects found in 2.0 before its release (fixed)
The search was extended to the switch points of the 2.0 core, to existence at the minimum time, to single
against batch, and to the error estimate, and it now grades every suspected failure again with 150 digits or more.
It found two defects.

1. **A wrong answer reported as solved.** M ≥ 1, time of flight within 1e-6 (relative) of the minimum, and
   nearly coincident endpoints. The example that showed it (σ = 1.2e-4, M = 1,556) had a velocity error of 56%.
   - *Fault:* the double-double root finder next to the minimum (new in 2.0) started from a series that holds only
     for |x − x_M| well below σ. When a step looked too large, it stopped and returned the current point as the root.
   - *Fix:* each root is kept in a bracket and iterated to convergence; otherwise `not_converged` is returned.
   - Never released. 1.0 does not have this code.
2. **Loss of accuracy for flights of no physical meaning.** M = 0, T below about 1e-50 (1e-60 in 1.0), relative
   errors up to 9e-5 (of a velocity of 1e50 or more in natural units).
   - *Fault:* products of the derivatives of T(x), which fall as powers of T, underflow.
   - *Fix:* the kernel is limited to 2^−100 < T < 2^100, where they cannot; below 1e-40 the safeguarded solver uses
     x T(x) = constant, which is exact there.
   - **1.0 has this one**, for T below about 1e-60.

A third finding was speed, not accuracy: built with GCC, 2.0 was slower than 1.0 on two timing sets until the kernel's
selections were made free of jumps ([version_2.md](version_2.md) §2).

Both defects are in the unit tests (`near_minimum`, `short_flights`). Every problem of the committed sets has T well inside the
range, and none was affected by the first defect.

A second search, on the finished 2.0, found five more. Normal `solve` calls were not affected; all are fixed and each has a unit test.

3. **Derivatives with status ok but wrong, within about 3° of 0° or 180° with radii of very different size.** Median error of the worst
   Jacobian block near 0°: 1e-13 at a ratio of 100, 1e-10 at 1e4, 5e-4 at 1e9, meaningless from 1e12. The velocities returned by the
   same call were off by up to 4e-13 at 1e4 (93 times the error estimate) and 4e-6 at 1e18.
   - *Fault:* the general derivative path combined the radial terms in a form that cancels when one radius is much larger. `solve`
     has always used a form that does not. The validation missed it because its metric, the largest entry error over the largest
     entry, hides errors in the small blocks, and its near-singular family has no extreme ratios.
   - *Fix:* the non-cancelling form, except on short chords, where the plain one is better; velocities from the routine `solve` uses; and
     r1 × r2 taken from the geometry, where it is computed exactly. The last also repaired J at tiny chords and within
     1e-7 rad of 180° (from up to 6e-5 to at most 4e-11 on the near-singular family).
   - **1.0 has this one.** Tests: `sens_extreme`; before and after: [`sens_extreme.txt`](../results/v2/sens_extreme.txt).
4. **The safeguarded solver stopped too early for nearly coincident endpoints.** Errors up to 1.7e-9, 40 times the error estimate.
   - *Fault:* it accepted any step below 1e-4 as the last. The error left is about dx⁴/ρ³, where ρ is the distance over which
     T(x) changes, and ρ is as small as σ there. In addition ψ − sin ψ lost up to a digit for 0.6 < ψ < 1.9.
   - *Fix:* the stopping test of the kernel, which uses ρ, and a half-angle form of ψ − sin ψ with only positive terms.
   - The stopping rule dates from 1.0, where this was the main solver. Test: `backup`; before and after:
     [`backup_solver.txt`](../results/v2/backup_solver.txt).
5. **Python solved another problem for huge M.** ctypes keeps the low 32 bits of an integer, so M = 2³² + 1 was solved as M = 1. **Also in 1.0.**
   Now `InvalidInputError`, for M, Mmax and nthreads.
6. **Signed overflow** in M + 1 at M = 2147483647. No wrong answer was seen.
7. **C++ `solve_all` differed from `solve` in the last digits** for radius ratios above 1e15 and for very large or small units or plane
   normals: it used the kernel where `solve` uses the safeguarded solver. Now the same choice, and the same bits on 3.2 million solutions.

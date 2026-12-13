# Why the other solvers fail: root causes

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
| **Gooding 1990** | multi-rev M ≥ 100: 1715 / 883 / 952 / 959 wrong; hugeM 1445 | **wrong** | **[A]** Gooding's xlamb multi-rev starter was designed for small N. For large N it starts on the wrong side of the minimum or converges to the other branch, and both branch solutions come back finite but incorrect. Zero-rev Gooding is robust everywhere: one wrong case on nearsame, and the only failures on sigma_tiny are within that set's conditioning floor (§2). |
| **McElreath 2025** | hyperbolic 1115, nearpara 1127, nearsame 2525, ultralong 2498, ultrafast 2450; multi-rev near minimum 866 | mostly **refused** (non-convergence within 35 iterations) | **[A]** The complex-variable formulation puts hyperbolic transfers on the imaginary axis. Near the parabola (x = 0, where the real and imaginary axes meet) and at the extremes, the cubic Householder update with its three nested fallbacks does not settle within the iteration cap. The fidelity check (docs/benchmark_fairness.md §3) shows the original Python behaves the same. |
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

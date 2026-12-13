# g-lam solver design

This is a companion to `tof_formulation.md`, which covers the time-of-flight evaluation. This
document covers everything else in the solver: geometry, initial guesses, iteration,
existence and branch logic for multiple revolutions, and velocity reconstruction. For each
component it states where the idea comes from and how it was validated. All references to
code are to `include/glam/glam.hpp` unless noted otherwise.

## 1. Problem and outputs

The inputs are r1, r2, tof, mu, the direction (prograde about +z unless `cw`), and the number
of complete revolutions M.

The outputs are the terminal velocities v1 and v2:
- `solve0` handles M = 0 and returns the unique solution.
- `solveM` handles M ≥ 1 and returns either both solutions or a report that the requested
  time of flight is below the minimum time for M revolutions.

## 2. Geometry (`make_geom`)

| quantity | how it is computed | why |
|---|---|---|
| c = \|r2 − r1\| | from the component-wise difference | the difference of nearby vectors is exact (Sterbenz) |
| σ² = c/s | directly | accurate, and used wherever 1 − λ² appears (Izzo 2015, Sec. 5 remark) |
| **λ** | sgn · sqrt(P/2)/s, with P = R1R2 + r1·r2, or P = \|h\|²/(R1R2 − r1·r2) when r1·r2 < 0 | the textbook sqrt(1 − c/s) cancels as θ → π. This form is Gooding's q = sqrt(R1R2)cos(θ/2)/s written in vectors. |
| T1 = 2/3(1 − λ³) | for λ > 0: (2/3) σ²(1 + λ + λ²)/(1 + λ) | 1 − λ³ cancels as λ → 1 |
| transfer direction | sign of h_z, flipped for cw | the same convention as Izzo / kep3 |

Effect of the λ rewrite, measured on the main set: the maximum velocity error dropped from
3.6e-13 to 5.6e-15. It was the dominant error source; tightening the iteration tolerance did
not change it.

Derivation of P: (R1 + R2)² − c² = 2(R1R2 + r1·r2), and s − c = (R1 + R2 − c)/2, so
λ² = (s − c)/s = (R1R2 + r1·r2)/(2s²). When r1·r2 < 0,
R1R2 + r1·r2 = (R1²R2² − (r1·r2)²)/(R1R2 − r1·r2) = \|r1 × r2\|²/(R1R2 − r1·r2),
which is a ratio of positive quantities.

## 3. Zero-revolution initial guess (`guess`, table `guess_table.hpp`)

**Requirement.** The relative error must be about 1e-4 or better, so that one quartic
Householder step reaches machine precision. Evaluation must be cheap and free of slow
transcendental calls.

**Coordinates.** These were chosen by comparing fit errors of candidate coordinates.
- **Region split at the parabola.** For T ≤ T1 (hyperbolic, x ≥ 1), use c = T/T1 with target
  k = (x − 1)c/(1 − c). Otherwise use c = (T1/T)^(1/3) with target h = sqrt(1 + x)/c. The
  long-TOF asymptote 1 + x ∝ T^(−2/3) makes h bounded, and the expansion is analytic in
  T^(−1/3).
- **Lambda coordinate.**
  - For |λ| ≤ 0.8, use t = λ/(1 + σ) = tan(asin(λ)/2), in 8 uniform cells.
    - In λ itself, the solution has a square-root singularity at λ = ±1. Polynomial fits
      converge slowly near |λ| = 0.8 because of it, giving guess errors up to 8e-5.
    - In t that singularity is gone (the problem is rational in t), and the 99th-percentile fit
      error falls from 7e-5 to 5e-6.
    - Cost: one division, since σ is already known.
  - For |λ| > 0.8, use σ, in 7 cells refined toward σ → 0 (edges 0.03, 0.05, 0.08, 0.12, 0.2,
    0.3, 0.45, 0.6).
- **Cells and degree.** 4–5 cells per axis, degree 5×5 in local monomial form, evaluated with
  Estrin's scheme. That is 120 cells × 36 doubles = 35 KB.
- **Fit.** Least squares on (D+3)² Chebyshev nodes per cell, against a vectorised bisection
  solve of T(x) = T in double precision.

**Measured guess error.** On the realistic domain the median is about 1e-8 and the maximum
about 1e-4. The fit tails occur only at σ < 0.08 and at the extreme hyperbolic edge.

**Below the table** (σ < 0.03, nearly coincident endpoints) the solver uses Izzo's analytic
starters (Izzo 2015, Eq. 30). Its T00 = acos λ + λσ is evaluated as
2 asin(sqrt(σ²/(2(1 + λ)))) + λσ for λ > 0.

**Result.** Iterations per solve on the main set are 1.001; Izzo needs 2.27.

| set | iterations |
|---|---|
| longtof | 1.000 |
| nearpara | 1.002 |
| near0 | 1.006 |
| near360 | 1.028 |

The remaining near-360° cases are λ < −0.8 with x ≈ 0. There, y = sqrt(σ² + λ²x²) has a kink
of width ~σ at x = 0 as λ → −1. That boundary layer is not resolved by the table; it costs one
extra iteration in 2.8% of near-360° cases.

## 4. Iteration (`iterate`)

- **Householder step.** The quartic-order step of Izzo (2015), Sec. 4.1, using T, T', T''
  and T'''. The derivatives come from Izzo's recursions (Eq. 22), with σ² supplied exactly and
  the first one rewritten without cancellation: 2 − 2λ³x/y = 2(η + σ²λx)/y, η = y − λx (the plain
  form has no correct digits for λ → 1; `docs/failure_analysis.md` §4).
- **Fast path.** The first step runs as straight-line code: one quartic step with no bracket
  bookkeeping. It is accepted if it meets the stopping test, which happens in about 99.9% of
  typical cases. Otherwise the safeguarded loop below continues from the guess.
- **0/0 at x = 1.** For |x − 1| < 5e-7 the derivatives are evaluated 1e-6 away from the
  parabola. This affects only the convergence rate. The converged x satisfies T(x) = T* to
  the accuracy of T, because the step uses the exact T at x.
- **Safeguard.** T is strictly monotone on each branch, so a bracket on e = 1 + x is
  maintained. Any step that leaves the bracket (by more than 1e-9 relative, to tolerate
  rounding) is replaced by a geometric bisection. This guarantees convergence regardless of
  the guess.
- **Stopping rule.** Stop when |Δx| ≤ tol × scale, where scale is the distance to the
  singular end of the branch: 1 + x when x < 0; min(1, 1 − x) for multi-rev; max(1, x) for
  zero-rev with x ≥ 0. The base tolerance is 1e-4, justified by quartic convergence. It is
  tightened to 1e-14 in edge zones, where convergence may be only linear:
  - |x − 1| < 1e-6, where the derivative error eps/|x² − 1| starts to matter;
  - σ² < 1e-4;
  - near the multi-rev minimum.

  A wider parabolic zone (5e-4) forces a second iteration on 3% of near-parabolic cases for
  no accuracy benefit.

**Validated.** Sweeping the tolerance from 1e-4 to 1e-12 does not change the maximum error
on the main and hyperbolic sets. The loose tolerance is therefore
not a source of error.

## 5. Multiple revolutions (`solveM`)

**5.1 Minimum time.**
- x_M is the root of dT/dx on (−1, 1). Asymptotically x_M·Mπ → 2/3 for every λ, as found
  numerically for M up to 10⁴.
- The table `xm_table.hpp` fits g = 1.5·Mπ·x_M in (λ or σ, μ = 1/M), with a maximum relative
  error of 4e-4. One Halley step then gives x_M to about 1e-10.
- T_min is obtained from the second-order Taylor value at the new point.
- **Existence.** There is a solution iff T* ≥ T_min.
- Below the table (σ < 0.03), a bracketed Halley iteration is used, since dT/dx changes sign
  once on (−1, 1). A plain Halley iteration from x = 0 cycles for λ → −1 and M = 1, because
  y = sqrt(σ² + λ²x²) is nearly a kink at x = 0.

**5.2 Branch roots.**
- Coordinates: v = sqrt(1 − T_min/T*), which absorbs the square-root behaviour at the
  minimum, and u = (T_min/T*)^(2/3), which absorbs the T^(−2/3) asymptote.
- Targets: A_L = (1 + x)/((1 + x_M)u) for the left root (short-period) and
  A_R = (1 − x)/((1 − x_M)u) for the right root (long-period).
- In these coordinates the curves are nearly universal: across λ ∈ [−0.9, 0.9] and
  M ∈ {1, 5, 50} they differ by less than 10%.
- The fit is 3-D piecewise, degree (3, 2, 4), over λ/σ bands × μ ∈ {0, 0.1, 0.34, 1} ×
  v ∈ {0, 0.5, 0.85, 0.97}, stored as float32 (51 KB). Validation on 1500 points gives
  p99 2e-4 and a maximum of 1.3e-3.
- For v > 0.97 or σ < 0.03, the solver uses a quadratic expansion about the minimum or Izzo's
  Eq. 31 asymptotic starters.

**5.3 Near the minimum.** When T* − T_min < 2.5e-3·T_min the two roots nearly merge: a
near-double root, which is intrinsically ill-conditioned. In that zone x_M is refined to full
precision and the branch iterations use the tight tolerance. All tested solvers reach only
about 1e-9 to 1e-8 there (`docs/generalisation.md`, `results/accuracy_all_m2.csv`).

## 6. Velocity reconstruction (`velocities`)

The formulas are those of Izzo (2015), with every subtraction rewritten so that it does not
cancel:

| term | rewrite | source |
|---|---|---|
| ρ = (R1 − R2)/c | R1 − R2 = −(r2 − r1)·(r1 + r2)/(R1 + R2) | this work |
| sqrt(1 − ρ²) | sqrt(2(R1R2 − r1·r2))/c, with R1R2 − r1·r2 = \|h\|²/(R1R2 + r1·r2) when r1·r2 > 0 | this work, by the same identity as §2 |
| λy − x | σ²(λ² − x²(1 + λ²))/(λy + x) when sign λ = sign x | Gooding (1990), the "b" term in TLAMB |
| λy + x | the same numerator over (λy − x) when the signs differ | Gooding (1990) |
| y + λx | σ²/(y − λx) when λx < 0 | Gooding (1990), the "a"/"aa" terms |

The velocity directions are built from (n × r)/\|r\|² with n = ±h/\|h\|, without normalising
separately. At θ = π exactly, h = 0 and the transfer plane is undefined. This degeneracy is
common to all formulations, and the solver returns failure there.

## 6b. Sensitivities (`sens.hpp`)

**Inner problem.** x(λ, T) comes from the implicit-function theorem, with the partials of the
TOF formula in (x, λ) taken from 2-variable jets. First-order sensitivities use first-order
jets throughout.

**Outer problem.**
- *Ordinary geometry* uses 4-invariant jets (|r1|, |r2|, r1·r2, tof) and the vector form
  v = a·r + b·(h × r), with exact polynomial derivatives of h × r.
- *Geometry with a short chord or θ near 0, π or 2π* uses 7-variable jets instead, because the
  invariant chain rule amplifies rounding there.

**Transverse coefficient.** In both paths vt/|h| is computed in a form where |h| cancels
analytically when r1·r2 > 0: γ (y + λx) sqrt(2/(R1R2 + r1·r2))/c. Near θ = 0 this took the
second-derivative error from 2e-11 to 4e-15.

## 7. Validation summary

The numbers and the commands that reproduce them are in `docs/validation.md`,
`docs/benchmark_fairness.md` and `results/`. In brief:
- **8 zero-rev sets and 7 multi-rev sets:** no failures except at the documented
  conditioning limits.
- **Accuracy:** at or better than the best competitor on every set.
- **Speed** (one M2 core, `results/timing_same_m2.csv`, clang): on the zero-rev constructed sets
  except nearsame, 1.2–1.8× faster than Izzo (2015), level with it on hyperbolic (1.02×), and
  1.5–2.0× faster than ivLam2. Multi-rev is 1.3–1.7× faster than both.

## 8. Known limitations

- **Single-core, scalar, one machine (Apple M2).** Speed on x86 has not been measured. Accuracy
  on x86-64 Windows matches the M2's (`results/windows_github/`).
- **nearsame zero-rev.** Speed there (174 ns) is level with Izzo's (172 ns), because those cases
  need 2–6 iterations; Izzo fails 390 of the 5,000. ivLam2 is faster there (95 ns) only because
  it fails 69% of them.
- **Hand-tuned constants.** The table domains and thresholds (0.03, 0.8, 0.97, 2.5e-3, ...)
  were tuned by hand. All of them are visible in the generators and the solver.

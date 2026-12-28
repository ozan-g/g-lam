# Sensitivities: exact first- and second-order derivatives

`geelam.sensitivities` / `glam::sensitivities` return, together with the solution:
- the Jacobian J = ∂(v1, v2)/∂(r1, r2, t), a 6×7 matrix;
- optionally the second derivatives H = ∂²(v1, v2)/∂(r1, r2, t)², a 6×7×7 array.

They work for any solution: zero or M revolutions, either branch, prograde or retrograde.

## Why they matter
- **Gradient-based trajectory optimisation.** Departure and arrival dates, flyby epochs and
  multiple-shooting legs all need d(Δv)/d(t, r). With J, the chain rule gives exact gradients
  and avoids finite differences, which cost 14 extra solves per gradient and lose about half
  the digits. With H, Newton methods converge quadratically. `examples/python/04_sensitivities.py`
  finds the C3-optimal Earth–Mars transfer in 4 Newton steps.
- **Uncertainty propagation.** The linear and quadratic maps from position and time errors to
  velocity errors.
- **Targeting and orbit determination.** Partials of the velocity with respect to the
  observation geometry.

## Method (`include/glam/sens.hpp`)
1. Solve normally (double precision) for the converged Lancaster variable x.
2. **Inner problem.** x depends on the inputs only through (λ, T).
   - g-lam's own time-of-flight formula is evaluated on 2-variable jets (dual numbers up to
     second order).
   - The implicit-function theorem then gives x_λ, x_T, x_λλ, x_λT and x_TT exactly: no
     iteration, no finite differences.
3. **Outer problem.**
   - λ(y), T(y) and the velocity reconstruction are evaluated on jets, using the same
     cancellation-free formulas as the solver.
   - In the common case this runs on 4 invariants (|r1|, |r2|, r1·r2, t) and a closed-form
     transverse coefficient; near 0°, 180° and short chords it falls back to full 7-variable
     jets.

The derivatives are exact derivatives of the formulas. Their accuracy is that of the formulas,
with no truncation error.

## Derivatives with respect to mu
The solution scales as z(r, t; μ) = √μ · w(r, t√μ), with z = (v1, v2). The μ-derivatives
therefore follow exactly from the t-derivatives (`mu_sensitivities`):
- ∂z/∂μ = (z + t·z_t) / (2μ)
- ∂²z/∂μ² = (−z + t·z_t + t²·z_tt) / (4μ²)
- ∂²z/∂y_i∂μ = (z_{y_i} + t·z_{y_i t}) / (2μ), plus z_t/(2μ) when y_i = t

These are checked against finite differences in `tests/python` and `tests/cpp`.

## Validation at scale (`validation/sens_validate.py`)

**Reference.** Central finite differences, at 60 digits, of the independent universal-variable
solver in `geelam.validate`. It shares nothing with the jets or the implicit-function
derivation.

**Step.** h = 1e-18 × scale.
- Truncation error is about h² ≈ 1e-36.
- Rounding error is about 1e-60/h² ≈ 1e-24.
- Both are far below double precision, and the step is far smaller than the distance to any
  singular geometry in the sets (≥ 1e-12 rad).

**Problems and metric.** Problems come from the constructed families, both branches for M ≥ 1.
The error metric per solution is max |entry error| / max |entry|, computed separately for J
and H. The same problems are given to ivLam2 (Russell 2022), the other solver with exact
second-order sensitivities.

### Results (`results/v2/sensitivities.txt`, Apple M2; 1.0: `results/sensitivities_validation.txt`)

55,000 solutions. Each cell: median / p99.9 / max of the per-solution error. "Failed" means a
non-finite result or a solver error.

| family | solutions | g-lam J | g-lam H | g-lam failed | ivLam2 J | ivLam2 H | ivLam2 failed |
|---|---|---|---|---|---|---|---|
| zero-rev | 20,000 | 6.3e-16 / 7.4e-15 / 9.3e-14 | 1.6e-15 / 4.1e-13 / 1.4e-12 | 0 | 8.8e-16 / 1.8e-10 / 2.4e-7 | 1.8e-15 / 3.7e-10 / 6.3e-7 | 0 |
| multi-rev (both branches) | 20,000 | 7.1e-16 / 1.4e-11 / 1.7e-10 | 1.9e-15 / 4.2e-11 / 5.1e-10 | 0 | 8.3e-16 / 9.3e-11 / 1.0 | 1.4e-15 / 2.8e-10 / 1.0 | 2 |
| near-singular | 5,000 | 5.2e-16 / 2.3e-12 / 4.2e-11 | 2.7e-15 / 2.3e-1 / 4.2e-1 | 0 | 3.0e-10 / 5.6 / 13 | 5.6e-10 / 55 / 210 | 3,264 |
| extreme hyperbolic | 5,000 | 4.8e-16 / 7.4e-15 / 1.3e-14 | 7.0e-16 / 2.7e-13 / 1.5e-12 | 0 | 5.6e-13 / 4.7e-7 / 4.3e-5 | 4.2e-12 / 8.5e-7 / 6.4e-5 | 191 |
| extreme TOF | 5,000 | 6.7e-16 / 7.4e-12 / 1.3e-10 | 1.9e-15 / 3.2e-11 / 3.7e-10 | 0 | 1.2e-15 / 1.4e-10 / 2.2e-9 | 2.1e-15 / 3.8e-10 / 6.6e-9 | 0 |

### Radii of very different size (`validation/sens_extreme.py`, `results/v2/sens_extreme.txt`)

The metric above hides errors in small entries: with r2 = 1e6 r1, some blocks of J are many orders below others. Here the error is taken
separately for each of the six blocks (v1, v2 by r1, r2, tof), and the worst one counts. Transfers 1e-7 to 0.05 rad from 0° or 180°,
120 per row, against differences of a 160-digit solution. Median / largest error of the worst Jacobian block:

| ratio of radii | near 0°, 1.0 | near 0°, 2.0 | near 180°, 1.0 | near 180°, 2.0 |
|---|---|---|---|---|
| 1.3 | 6.9e-16 / 6.2e-15 | 7.8e-16 / 6.2e-15 | 3.2e-13 / 3.8e-10 | 6.3e-16 / 2.8e-15 |
| 10 | 4.4e-15 / 9.9e-14 | 8.6e-16 / 5.9e-15 | 3.6e-13 / 6.5e-10 | 5.8e-16 / 4.2e-15 |
| 100 | 1.2e-13 / 9.8e-12 | 8.6e-16 / 1.1e-14 | 5.0e-13 / 4.0e-10 | 5.3e-16 / 1.7e-15 |
| 1000 | 4.1e-12 / 2.7e-8 | 8.9e-16 / 1.3e-12 | 2.5e-13 / 4.6e-10 | 6.0e-16 / 2.6e-15 |
| 10000 | 1.0e-10 / 5.7e-9 | 7.4e-16 / 1.0e-14 | 1.7e-12 / 3.8e-10 | 6.2e-16 / 6.2e-15 |
| 1e6 | 5.8e-8 / 1.5e-6 | 7.6e-16 / 5.6e-15 | 1.0e-10 / 4.4e-10 | 6.1e-16 / 1.8e-15 |
| 1e9 | 5.1e-4 / 2.2e-1 | 8.8e-16 / 8.3e-15 | 8.4e-8 / 3.3e-7 | 5.8e-16 / 1.7e-14 |
| 1e12 | 9.1e-1 / 4.0e2 | 8.1e-16 / 6.8e-15 | 7.7e-5 / 3.5e-4 | 6.0e-16 / 1.4e-14 |
| 1e18 | 6.6e5 / 2.3e9 | 7.0e-16 / 1.8e-14 | 8.4e1 / 2.9e2 | 5.6e-16 / 7.2e-15 |

1.0 lost accuracy here ([failure_analysis.md](failure_analysis.md) §5). Second derivatives (whole tensor, 16 problems per row) are
accurate to 8e-15 in 2.0 on all these rows.

### Which large errors are the problem's and which are g-lam's (`validation/sens_condition.py`)

A large derivative error can mean an inaccurate method, or derivatives that the double-precision
inputs do not determine. To tell them apart we compute, as for the velocities, a conditioning
floor for the derivatives:
- κ_J is the largest relative change of the exact J when any one of the 7 inputs moves by one ulp;
- κ_H is the same for H.

They are computed for the 40 worst g-lam cases and 40 random cases of each family
(`results/sens_conditioning.txt`, measured with 1.0). Each cell gives the largest ratio of error to floor.

| family | worst 40: err_J/κ_J | worst 40: err_H/κ_H | random 40: err_J/κ_J | random 40: err_H/κ_H |
|---|---|---|---|---|
| zero-rev | 480 | 3,536 | 20 | 84 |
| multi-rev | 4.2 | 4.2 | 8.5 | 55 |
| near-singular | 0.4 | 2.3 | 5.3 | 4e11 (see below) |
| extreme hyperbolic | 67 | 4,473 | 15 | 25 |
| extreme TOF | 7.5 | 109,224 | 6.5 | 44 |

What this shows:
- **The headline multi-revolution and near-singular maxima are the problems' own sensitivity.**
  The 1.9e-7 (1.0; 2.0 has 1.7e-10) and 0.42 belong to problems whose exact derivatives change that much under a 1-ulp
  change of the inputs. g-lam is within 0.4–4.2 times that floor.
- **Elsewhere g-lam's H is not at the floor, but small in absolute terms.** On zero-revolution
  and hyperbolic problems it is at most 1.5e-12 relative. At extreme times of flight it is at
  most 1.2e-9 (2.0: 3.7e-10).
- **Short chords are a genuine precision limit of g-lam's second derivatives.** This is the
  near-singular random-sample outlier. When r2 nearly coincides with r1 (chord c ≪ |r|, a
  multi-revolution transfer returning to its start), the generic 7-variable jets carry factors
  of 1/c. These cancel exactly in the true derivative but not in rounding. J and the velocities
  are unaffected; H loses accuracy as ε·R/c.

### Short chords (`validation/sens_shortchord.py`, `results/v2/sens_shortchord.txt`)

Near-singular derivative set, θ not near π, by chord length:

| c/R | M | n | J max err | H max err | H err / (1e-16·R/c) |
|---|---|---|---|---|---|
| 1e-13–1e-11 | 0 | 215 | 3.9e-13 | 4.2e-1 | 6,049 |
| 1e-13–1e-11 | ≥1 | 106 | 4.8e-13 | 3.4e-4 | 4 |
| 1e-11–1e-9 | 0 | 464 | 4.5e-15 | 1.5e-2 | 1,559 |
| 1e-11–1e-9 | ≥1 | 250 | 4.5e-15 | 3.5e-5 | 4 |
| 1e-9–1e-7 | 0 | 424 | 1.7e-15 | 6.2e-7 | 14 |
| 1e-9–1e-7 | ≥1 | 216 | 1.7e-15 | 2.2e-7 | 4 |
| 1e-7–1e-5 | 0 | 492 | 1.8e-15 | 4.1e-10 | 0 |
| 1e-7–1e-5 | ≥1 | 158 | 5.1e-15 | 2.6e-9 | 4 |
| 1e-5–1e-3 | 0 | 474 | 1.5e-15 | 2.7e-14 | 0 |
| 1e-5–1e-3 | ≥1 | 202 | 1.9e-15 | 2.6e-11 | 4 |
| 1e-3–5e-2 | 0 | 35 | 1.2e-15 | 7.4e-15 | 3 |
| 1e-3–5e-2 | ≥1 | 6 | 3.6e-16 | 1.5e-13 | 2 |

How to read this:
- For multi-revolution transfers, the H error stays within 5 × 1e-16·R/c, a firm rule of thumb.
- For zero-revolution transfers with tiny chords, the larger errors coincide with derivatives
  that are themselves ill-conditioned (the worst cases are within 2.3 κ_H, table above).
- **In practice:** at c/R ≥ 1e-7 (two points more than about 1 km apart on a GEO-sized orbit),
  H is accurate to better than 3e-9. Below that, use H with care, or check it with a finite
  difference of J, which stays accurate.

## Speed

`results/v2/timing_extra_m2.txt` (`build/bench_sens`, main set, one M2 performance core, clang 21):

| ns per call | plain solve | + first order | + first and second order |
|---|---|---|---|
| g-lam 2.0 | 86 | 263 | 862 |
| g-lam 1.0 | 107 | 258 | 854 |
| ivLam2 | — | 288 | 1,339 |

The derivative code became more accurate in 2.0, not faster: the time on typical problems is the same, and within 5% near 0° and 180°. A central finite-difference Jacobian costs
14 extra solves (about 1,200 ns with g-lam) and is accurate to about 1e-8. On 8 threads, first-order sensitivities run
at 15.5 M/s (1.0: 16.0).

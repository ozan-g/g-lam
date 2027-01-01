# g-lam solver design

This is a companion to `tof_formulation.md`, which covers the time-of-flight evaluation. This
document covers everything else in the solver: geometry, initial guesses, iteration,
existence and branch logic for multiple revolutions, and velocity reconstruction. For each
component it states where the idea comes from and how it was validated. All references to
code are to `include/glam/glam.hpp` unless noted otherwise. The sections up to 6 describe the solver of 2.0, which the C++ headers use on their own;
in the C library, Python, MATLAB and C++ with `glam::tables` the tables of §7 (2.1) come first. What changed between 1.0 and 2.0, and the
measurements: [version_2.md](version_2.md).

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

## 3. Zero-revolution initial guess (`guess.hpp`, table `guess_table.hpp`)

**Requirement.** The error must be small enough that one quartic step reaches machine precision, and
as little work as possible may stand between T and the guess, because everything after it waits.

**Coordinates.**
- **T inside each power of two.** For T in [2^e, 2^(e+1)), e = −12 … 40, the row is e, read from
  the exponent bits of T, and the coordinate is T itself. No region split, division, cube root
  or logarithm is needed. (Version 1.0 used T/T1 and (T1/T)^(1/3) in two regions.)
- **u = λ/(1 + σ)** = tan(asin(λ)/2) for every λ. In λ itself the solution has a square-root
  singularity at λ = ±1; in u it has none.
- **Value.** w = 1 + x, so that x → −1 (long flights) keeps its precision in single precision storage.

**Cells.** The cell in u is found from 32 bins of σ² for each sign of λ, so it is known before u is.
`tools/tablegen/gen_table.py` merges bins while one degree 5×5 polynomial meets the tolerance (7.5e-5 of
the scale on which T(x) varies) and splits a cell in T where it does not: 269 cells of 40 floats plus
a 64×53 index, 49 KB. Nine cells next to λ = −1 with T between 2 and 4 stay above the tolerance:
y = sqrt(σ² + λ²x²) has a kink of width ~σ at x = 0 there. They cost a second step, never accuracy.

**Outside the table** (`guess_outside`): for T ≥ 2^41, x = (π/T)^(2/3)/2 − 1, whose relative error is
O(1 + x); for T < 2^−12, Izzo's starters (Izzo 2015, Eq. 30), with T(0) = acos λ + λσ evaluated as
2 asin(sqrt(σ²/(2(1 + λ)))) + λσ for λ > 0.

**Origin.** Tabulated guesses for this problem are prior work (Russell 2019, 2022), and indexing a table by
exponent bits is standard in mathematical libraries. See [version_2.md](version_2.md) §7.

## 4. Iteration (`iterate`)

This section describes the safeguarded solver. Since 2.0 most problems are solved by the kernel of §4b;
the safeguarded solver takes those it does not accept, and all problems on processors without
fused multiply-add.

- **Householder step.** The quartic-order step of Izzo (2015), Sec. 4.1, using T, T', T''
  and T'''. The derivatives come from Izzo's recursions (Eq. 22), with σ² supplied exactly and
  the first one rewritten without cancellation: 2 − 2λ³x/y = 2(η + σ²λx)/y, η = y − λx (the plain
  form has no correct digits for λ → 1; `docs/failure_analysis.md` §3, B).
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
  zero-rev with x ≥ 0. The base tolerance is 1e-4, justified by quartic convergence. Since 2.0 the step
  must also pass the acceptance test of the kernel (§4b): the remainder of the step, about dx⁴/ρ³, must be below
  rounding, where ρ is the distance over which T(x) changes, as small as σ for nearly coincident endpoints. The
  tolerance is tightened to 1e-14 in edge zones, where convergence may be only linear:
  - |x − 1| < 1e-6, where the derivative error eps/|x² − 1| starts to matter;
  - σ² < 1e-4;
  - near the multi-rev minimum.

  A wider parabolic zone (5e-4) forces a second iteration on 3% of near-parabolic cases for
  no accuracy benefit.

**Validated.** Sweeping the tolerance from 1e-4 to 1e-12 does not change the maximum error
on the main and hyperbolic sets. The loose tolerance is therefore
not a source of error there. For nearly coincident endpoints it was, until the ρ test was added
([failure_analysis.md](failure_analysis.md) §3, C4).

## 4b. The kernel (`kernel.hpp`, `simd.hpp`)

One solve without problem-dependent branches, written once for any number of lanes.

- **Time of flight.** T = ηK + G as in `tof_formulation.md`, with the shorter
  ηK = (1 + λ)σ²/(y + x) for x > 0 and (1 + λ)(y − x)/(1 − x²) otherwise. It is algebraically the
  same K and has no cancelling subtraction (1 + λ is σ²/(1 − λ) when λ < 0).
  This form came from an outside contributor. G uses fitted polynomials
  (`tools/tablegen/gen_kernel_poly.py --check` reproduces them).
- **Step.** With f = T(x) − T, the correction is an inverse Taylor series in f to fourth order. Its
  derivatives come from Izzo's recursions started at the *target* T, which is known before T(x), and
  corrected exactly for f. Near the parabola, or when the step is not small, the Householder
  quotient is used instead.
- **Velocities** are evaluated at the last iterate and carried over the final correction by a
  Taylor series, except for σ < 0.03.
- **Acceptance.** The remainder of a quartic step is bounded by dx⁴ over the cubed distance to the nearest
  singularity; it must be below rounding level. Up to 8 steps are made; a lane still
  unaccepted goes to the safeguarded solver.
- **Same bits.** All lanes perform the same IEEE operations, so a problem's result does not depend on the
  register width or its neighbours. This needs the compiler not to fuse multiply-adds on
  its own across expressions: GCC needs `-ffp-contract=off` ([install.md](install.md)).
- **M ≥ 1.** The minimum of T(x) comes from `xm_table.hpp` and Halley steps. `solve_pair` solves both
  branches in two lanes.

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
precision and the branch iterations use the tight tolerance. In plain double precision
every solver tested reaches only about 1e-9 to 1e-8 there (`docs/generalisation.md`). Since 2.0, within
1e-6 (relative) of the minimum, geometry and T(x) are evaluated in double-double arithmetic
(`nearmin.hpp`; Dekker 1971, Knuth), which brings the error down to rounding level and settles existence.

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

**Radial terms.** With radii of very different size the terms λy ∓ x and ρ(λy ± x) nearly cancel. For c > 0.05(R1 + R2)
and |ρ| > 0.5 the jets use a form without that cancellation; on shorter chords the plain form is the more accurate
one ([failure_analysis.md](failure_analysis.md) §3, C3). The returned velocities come from `velocities` (§6), as in `solve`.

**Transverse coefficient.** In both paths vt/|h| is computed in a form where |h| cancels
analytically when r1·r2 > 0: γ (y + λx) sqrt(2/(R1R2 + r1·r2))/c. Near θ = 0 this took the
second-derivative error from 2e-11 to 4e-15.

## 7. The direct solver of 2.1 (`src/glam_direct.cpp`)

In the C library and Python; since 2.1.1 also in MATLAB and, with `glam::tables`, in C++. It reads x from a table to full precision and never evaluates T(x). The idea of reading the solution from a table is
Russell's (ivLam). What it does, step by step:

| step | zero revolutions | M ≥ 1 |
|---|---|---|
| geometry | λ, σ², T and the exact r1 × r2, as in §2 | the same |
| existence | always | T against T_min(λ), from a table of its own |
| coordinates | λ and T; the unknown is T·x, less σ² for λ > 0 | λ and h = tan(φ/2) with cos φ = (T_min/T)^(1/3), in which both branches are one smooth curve |
| cell | from the exponent bits of T and σ²/λ²; no logarithm, no division | from λ and h |
| polynomial | 96 coefficients, 1,693 cells | tables for M = 1 and 2; one series in 1/M for every M ≥ 3, reduced to a table per M when that M is used often |
| velocities | linear in x and y = √(σ² + λ²x²), as in §6 | the same |

- **Each cell was checked by its generator** against 80-bit values and is used only if it met the tolerance (2e-16 in x). A cell that did not is marked, and its problems go to the solver of §4–5.
- **Handed to the 2.0 solver:** \|λ\| above about 0.985 with M ≥ 1, times within 1e-5 of the minimum, extreme times, `plane_normal`, and derivatives.
- **Same bits everywhere.** Alone, in a batch, on any number of threads: the same operations in the same order.

More, with the numbers: [version_2_1.md](version_2_1.md) §1. What it gains over §4: [ablation.md](ablation.md) §2.

## 8. Validation and limits

- Accuracy: [validation.md](validation.md), [generalisation.md](generalisation.md). Which part does what: [ablation.md](ablation.md).
- **Compared with other solvers on two computers:** an Apple M2 and an AMD Ryzen 5 5500 ([results_ryzen.md](results_ryzen.md)). No Intel processor.
- **Hand-tuned constants.** The kernel's thresholds (0.02 around the parabola, 5e-4 for the inverse
  series, 0.03 for σ, 1e-6 for double-double) and the table tolerances were chosen by experiment. All
  are visible in the generators and the solver.

# Independence of the accuracy references

**Question a reviewer will ask:** g-lam's errors are measured against a 60-digit reference. If
that reference used g-lam's own formulation, a mistake in the formulation could be present in
both, and the error tables would hide it.

**Answer:**
1. The original reference never used g-lam's formulation.
2. We built a second reference that shares *nothing* with g-lam or with the first reference:
   not the variable, not the equation, not the velocity formulas, not the root finder.
3. On every accuracy set (21 sets, 64,000 problems) the two references agree to the last bit
   of the double-precision result.
4. They make the same existence decision for every multi-revolution case.
5. Every second-reference solution is checked by an independent Kepler propagation of both
   arrival position and arrival velocity. The worst residual is 1.8e-51.

Status: **[M]**. Reproduce with `zsh validation/run_uvref.sh`, which writes
`results/ref_independence.txt`.

---

## 1. What each component uses

| | g-lam (double precision) | Reference A: `src/bench/ref.py`, `ref_mrev.py` (60 digits) | Reference B: `src/bench/ref_uv.py` (80 digits) |
|---|---|---|---|
| unknown | Lancaster–Izzo x | Lancaster–Izzo x | universal variable z = χ²/a (Bate–Mueller–White; Vallado) |
| time equation | **T = ηK + G** (new regrouping, closed-form K, series P(u)) | Izzo 2015 Eq. 18 (acos/acosh form, zero rev); atan2 Lagrange form (multi-rev) | √μ t = χ³S(z) + A√y, with Stumpff functions C, S |
| geometry | cancellation-free λ, σ² = c/s | λ = sqrt(1 − c/s) at 60 digits | A = ±sqrt(R1R2 + r1·r2) |
| velocities | Izzo's radial/transverse reconstruction, rewritten without cancellation | Izzo's reconstruction (plain form, 60 digits) | Lagrange coefficients f, g, ġ: v1 = (r2 − f r1)/g, v2 = (ġ r2 − r1)/g |
| root finding | table guess + quartic Householder + bracket | bisection, then Newton with numerical derivative | pure bisection (270 halvings); golden-section search for the multi-rev minimum |
| branch labelling (multi-rev) | x < x_M or x > x_M | x < x_M or x > x_M | by semi-major axis a = y/(C z), a purely physical criterion |
| verification | — | universal-variable Kepler propagation, position only | **eccentric/hyperbolic-anomaly** Kepler propagation, position **and** velocity |

- **g-lam and A** share only the *variable* x and the textbook velocity reconstruction.
  A uses neither T = ηK + G nor any of g-lam's cancellation-free rewrites. At 60 digits the
  cancellations that g-lam avoids cost A nothing.
- **B shares nothing with either.** It has a different unknown, a different time equation,
  different velocity formulas, a different root finder and a different verification
  propagator.

## 2. Results
`results/ref_independence.txt`:

| sets | problems | max \|A − B\| / \|A\| (after rounding to double) | existence mismatches | worst B verification residual (position and velocity, relative) |
|---|---|---|---|---|
| 8 zero-rev sets (main, hyperbolic, nearpara, longtof, near180, near0, near360, nearsame) | 40,000 | **0** | — | 9.9e-54 |
| 13 multi-rev sets (M = 1 … 1e5, near-minimum, near ±1, nearly coincident endpoints) | 23,500 | **0** | **0** | 1.8e-51 |

**"0" means every one of the 12 velocity components per case was identical after rounding to
double**, not merely close. Since B can serve as the reference with no change in any table,
the published accuracy figures do not depend on which reference is used.

## 3. What this rules out
- **A formulation error shared by g-lam and its reference.** It would have to also appear in an
  unrelated formulation (universal variables with Lagrange coefficients) and produce the same
  bits.
- **An error in Izzo's velocity reconstruction** (shared by g-lam and A). B never uses it, and
  B's velocities match.
- **A wrong branch assignment in multi-revolution references.** B assigns branches by
  semi-major axis, and its assignment matches A's in every case. It also fixes the branch
  naming convention (§4).
- **Existence decisions borrowed from g-lam's own bound.** B decides existence by locating the
  minimum of t(z) directly, without using T_min ≥ Mπ.

## 4. Branch names
Reference B labels branches physically. In every one of the 8,700 reference cases checked, the
root with x < x_M is the **shorter-period** solution (smaller semi-major axis) and the x > x_M
root is the longer-period one.

g-lam names the branches by this physical meaning: `branch="long"` is x > x_M, the larger
semi-major axis, in the C header, C++, Python, MATLAB and docs. During development the names
had been the other way round (the numbers were always correct); B is what showed it, and the
CHANGELOG records the change. A regression test, `tests/python/test_glam.py`
(`test_branch_names_follow_semi_major_axis`), checks on 286 cases that "long" has the larger
semi-major axis.

ivLam's labels are inverted in the same way. Its source comment says a positive revolution
count gives the "short period" solution, but in 1927 of 1927 cases tested (`build/diag_fail
branch`) that call returns the solution with the larger semi-major axis. That is why the
multi-rev harness reports ivLam's branches as "swapped" relative to the reference order.

## 5. Limits
- The references treat the double inputs as exact. That is the right definition for measuring
  a solver's error, but it does not measure the problem's conditioning. Conditioning is
  reported separately: the conditioning floor κ (`docs/validation.md`, `docs/limitations.md` §2).
- Both references are mpmath programs. A bug in mpmath's elementary functions would affect
  both, but A and B use different functions:
  - A: acos, acosh, atan2;
  - B: sin and cos of the Stumpff arguments, sinh, cosh and asinh in the propagator.

# Using g-lam

g-lam solves Lambert's problem. Given two positions r1, r2, a time of flight tof and the
gravitational parameter mu, it returns the velocities v1 (at r1) and v2 (at r2) of the two-body
(Keplerian) arc that connects them. Any consistent units can be used: km, s and km³/s², or
canonical units with mu = 1.

Installation: `docs/install.md`. Worked examples: `examples/` (start with
`examples/python/01_first_transfer.py`).

## Conventions (every interface)

| | meaning |
|---|---|
| **direction** | prograde (default): the motion is counter-clockwise seen from +z (the angular momentum has a positive z component). Retrograde is the opposite. This picks the transfer angle: below 180° if the shortest way from r1 to r2 is counter-clockwise, otherwise above. |
| **plane normal** (optional) | a reference axis that replaces +z in the definition of the direction: prograde is counter-clockwise about it. Useful for polar or arbitrary-plane transfers, where the angular momentum's z component is near zero and "about +z" is ill-defined. For **antipodal** r1, r2 (exactly 180°, or within rounding of it, where r1 × r2 carries no information) the transfer plane is the one through r1 and r2 whose normal is closest to it (its component perpendicular to r1). C++ `Options::plane_normal`, C `glam_solve_plane`, Python `plane_normal=`; not yet in the MATLAB interface or the batch forms. |
| **revolutions M** | number of complete revolutions before arrival (0, 1, 2, ...). |
| **branch** | for M ≥ 1 there are two solutions or none. *short* (−1): the short-period solution (smaller semi-major axis). *long* (+1): the long-period solution (larger semi-major axis). Ignored for M = 0. |
| **sensitivities** | z = (v1, v2) has 6 entries, y = (r1, r2, tof) has 7. J[j][i] = ∂z_j/∂y_i; H[j][i][k] = ∂²z_j/∂y_i∂y_k. Derivatives with respect to mu follow exactly from these (`mu_sensitivities`, see `docs/sensitivities.md`). |
| **existence** | M = 0 always has exactly one solution (for valid, non-collinear input). M ≥ 1 has solutions iff tof ≥ T_min(M); `max_revolutions` and `minimum_tof` answer that question directly. |

### Status codes

| code | name | meaning | Python exception | MATLAB error id |
|---|---|---|---|---|
| 0 | ok | solved | — | — |
| 1 | no_solution | M ≥ 1 and tof is below the minimum time of flight for M revolutions | `NoSolutionError` | `glam:noSolution` |
| 2 | invalid_input | non-finite value, tof ≤ 0, mu ≤ 0, M < 0, a zero position vector, bad order, malformed array | `InvalidInputError` | `glam:invalidInput` |
| 3 | degenerate_geometry | r1 and r2 collinear to within rounding (transfer angle 0°, or 180° without a plane normal; \|r1 × r2\| ≤ 2ε\|r1\|\|r2\|, or a plane normal parallel to r1): the transfer plane is undefined. Sensitivities at antipodal endpoints are also reported here: the derivatives with respect to r1, r2 do not exist there | `DegenerateGeometryError` | `glam:degenerateGeometry` |
| 4 | not_converged | the iteration failed (please report the inputs); or the derivatives overflow, which happens in `sensitivities` at times of flight outside about 1e-76 to 1e24 of the time scale (`docs/limitations.md` §4) | `ConvergenceError` | `glam:notConverged` |

**On error, outputs are never written.** The Python and MATLAB batch forms return NaN for
failed problems.

**Near-collinear geometry** (transfer angle within about 1e-8 rad of 0° or 180°) is solved, not
rejected, unless it is collinear to within rounding (about 4e-16 rad, status 3 above). There, the transfer plane is defined only by the rounding of r1 × r2. The answer is
as accurate as the inputs allow (see `docs/limitations.md`).

**Units.** Any consistent units work, however far from 1 their magnitudes are. Internally the
problem is rescaled by exact powers of two, which introduces no rounding:
- length, r → 2^p r, when |r| is far outside the range in which |r|⁴ (in |r1 × r2|²) is
  representable;
- time, t → 2^q t, when mu (after the length scaling) is far from 1, including subnormal mu;
- mu → 2^(3p − 2q) mu, so that the answer is exactly v → 2^(p − q) v.

Typical units (km, m, AU; s, days) need neither scaling and are passed through bit for bit.
A problem is rejected as `invalid_input` only when its answer cannot be represented: a
dimensionless time of flight beyond the double range, velocities that overflow (or underflow
below the smallest normal double), or, for sensitivities, a derivative that overflows when converted to your
units (one that underflows is returned as 0). Derivatives that overflow already in dimensionless form give `not_converged`. Tested with independent length and time
scalings from 2^−1000 to 2^1000 (`tests/cpp/test_glam.cpp`, suite `units`).

**Error estimate.** `error_estimate` gives, from the first derivatives, a relative error that the returned
velocities should not exceed. It was above the true error on all 1.4 million solutions of the reference sets, and is
typically about twenty times larger. It is not a proven bound, it does not cover errors already in
your inputs, and it is not in the MATLAB interface yet ([version_2.md](version_2.md) §5).

**Batches** solve several problems at a time in vector registers, on all cores unless told otherwise. A
problem gives the same bits in a batch as alone (header-only C++ with GCC: compile with
`-ffp-contract=off`, [install.md](install.md)).

## Python

```python
import geelam

v1, v2 = geelam.solve(r1, r2, tof, mu=398600.4418)                 # zero revolutions
v1, v2 = geelam.solve(r1, r2, tof, mu, M=3, branch="short")        # 3 revolutions, short-period
v1, v2 = geelam.solve(r1, r2, tof, mu, retrograde=True)
v1, v2 = geelam.solve(r1, -2 * r1, tof, mu, plane_normal=[0, 0, 1])   # antipodal: plane from the normal

for s in geelam.solve_all(r1, r2, tof, mu, Mmax=20):               # every solution, M = 0..20
    print(s.M, s.branch, s.v1, s.v2)                             # Solution(M, branch, v1, v2)

m = geelam.max_revolutions(r1, r2, tof, mu)                        # largest feasible M
t = geelam.minimum_tof(r1, r2, M=2, mu=mu)                         # minimum tof for M = 2

v1, v2, J = geelam.sensitivities(r1, r2, tof, mu, order=1)         # J: (6, 7)
v1, v2, J, H = geelam.sensitivities(r1, r2, tof, mu, order=2)      # H: (6, 7, 7)
dz_dmu, d2z_dmu2, d2z_dy_dmu = geelam.mu_sensitivities(v1, v2, J, tof, mu, H)   # derivatives in mu

e = geelam.error_estimate(r1, r2, tof, v1, v2, J)                  # upper estimate of the relative error of v1, v2

# batches: r1, r2 of shape (n, 3), tof scalar or (n,), solved on all cores
V1, V2, status = geelam.solve(R1, R2, TOF, mu)                     # status: (n,) codes, NaN rows on failure
V1, V2, J, H, status = geelam.sensitivities(R1, R2, TOF, mu, order=2)
V1, V2, status = geelam.solve(R1, R2, TOF, MU, M=MS, branch=BR, retrograde=CW)   # one value per problem: arrays of shape (n,)

# both solutions with M >= 1 at once, for less than the price of two calls: single or batch (then also status)
s1, s2, l1, l2 = geelam.solve_both(r1, r2, tof, mu, M=2)           # short-period v1, v2, then long-period v1, v2
```

Inputs may be lists, tuples or NumPy arrays. Malformed input raises `InvalidInputError`:
- arrays of the wrong shape;
- a non-integer M;
- a branch name other than "short" or "long";
- a `retrograde` other than `True` or `False` (or 1 or 0), such as the text "no";
- complex numbers, masked entries of a NumPy masked array, and numbers too large for double precision.

Every exception derives from `geelam.GlamError`. The ones for bad input also derive from
`ValueError`.

Independent validation of the installed package: `python -m geelam.validate --help`, and
`geelam.validate.reference_solution(r1, r2, tof, mu, M, retrograde)` for a 50-digit reference
on any problem of your own.

## C++ (header-only)

```cpp
#include <glam/lambert.hpp>

glam::Vec3 r1{5000, 10000, 2100}, r2{-14600, 2500, 7000};
glam::Result s = glam::solve(r1, r2, 3600.0, 398600.0);
if (!s) std::puts(glam::to_string(s.status));        // explicit operator bool
use(s.v1, s.v2);                                     // std::array<double, 3>

glam::Options o;
o.revolutions = 2;
o.branch = glam::Branch::short_period;
o.direction = glam::Direction::retrograde;
glam::Result m = glam::solve(r1, r2, 30 * 3600.0, 398600.0, o);

glam::Options p;
p.plane_normal = {0, 0, 1};                          // reference axis; also the plane for antipodal r1, r2
glam::Result a = glam::solve({7000, 0, 0}, {-42164, 0, 0}, 5 * 3600.0, 398600.0, p);

glam::SolutionSet all = glam::solve_all(r1, r2, tof, mu, /*max_revs=*/20);
int mmax = glam::max_revolutions(r1, r2, tof, mu);
double tmin = glam::minimum_tof(r1, r2, mu, /*M=*/2);

glam::Sensitivities d = glam::sensitivities(r1, r2, tof, mu, o, /*order=*/2);
double dv1x_dtof = d.jacobian[0][6];
double d2 = d.d2(0, 6, 6);                           // d2 v1x / d tof2
glam::MuSensitivities dm = glam::mu_sensitivities(d, tof, mu);   // dz/dmu, d2z/dmu2, d2z/dy dmu

double err = glam::error_estimate(r1, r2, tof, mu, o);           // upper estimate of the relative error; NaN if none

// allocation-free pointer forms
double v1[3], v2[3];
glam::Status st = glam::solve(r1.data(), r2.data(), tof, mu, o, v1, v2);

// batches over threads
glam::solve_batch(n, r1s, r2s, tofs, mu, o, v1s, v2s, statuses, /*nthreads=*/0);
```

- **Errors:** every function is `noexcept` and reports through `glam::Status`. The one
  exception is `solve_all`, which can throw `std::bad_alloc`.
- **Threads:** all functions are reentrant and thread-safe. There is no global mutable state;
  the lookup tables are compile-time constants.
- **Stability:** `lambert.hpp` is the stable API. The lower-level functions in `glam.hpp` and
  `sens.hpp` (`solve0`, `solveM`, `solve_sens`) skip input validation; the benchmarks use them.

## C (shared library `libglam`)

```c
#include <glam/glam_c.h>

double v1[3], v2[3];
int st = glam_solve(r1, r2, tof, mu, /*retrograde=*/0, /*M=*/0, GLAM_LONG_PERIOD, v1, v2);
if (st != GLAM_OK) puts(glam_status_string(st));
```

| function | returns |
|---|---|
| `glam_solve` | status |
| `glam_solve_plane(r1, r2, tof, mu, normal, retrograde, M, branch, v1, v2)` | status; `normal` as the plane normal above ({0, 0, 0}: same as `glam_solve`) |
| `glam_solve_all(..., Mmax, cap, v1, v2, Ms, branches)` | number of solutions written, or −status |
| `glam_max_revolutions` | largest feasible M, or −1 |
| `glam_minimum_tof` | minimum time for M revolutions, or NaN |
| `glam_solve_sens(..., order, v1, v2, dz[42], d2z[294])` | status |
| `glam_error_estimate(r1, r2, tof, v1, v2, dz)` | upper estimate of the relative error of v1, v2, from the `dz` of `glam_solve_sens`; NaN if not finite |
| `glam_solve_both(..., M, v1_short, v2_short, v1_long, v2_long)` | status; both solutions with M ≥ 1 |
| `glam_solve_rows` | as `glam_solve_batch`, with `mu`, `retrograde`, `M` and `branch` as arrays, one value per problem |
| `glam_solve_both_batch` | as `glam_solve_batch`, both solutions of every problem |
| `glam_solve_batch`, `glam_solve_sens_batch` | number solved; per-problem status array |
| `glam_uses_tables` | 1 if the solution tables are built in and this processor can use them, else 0 |
| `glam_version`, `glam_status_string` | strings |

Arrays are row-major:
- `dz[j*7 + i] = ∂z_j/∂y_i`
- `d2z[(j*7 + i)*7 + k] = ∂²z_j/∂y_i∂y_k`

On Windows, define `GLAM_STATIC` if you link the object code statically instead of through
`glam.dll`.

## MATLAB / GNU Octave

```matlab
[v1, v2] = glam_solve(r1, r2, tof, mu);                    % 3x1 vectors, or 3xn for n problems
[v1, v2] = glam_solve(r1, r2, tof, mu, 3, 'short');        % M = 3, short-period branch
[v1, v2, status] = glam_solve(R1, R2, TOF, mu);            % with a status output: no error thrown
[V1, V2, M, branch] = glam_solve_all(r1, r2, tof, mu, 20);
m = glam_max_revolutions(r1, r2, tof, mu);
t = glam_minimum_tof(r1, r2, 2, mu);
[v1, v2, J, H] = glam_sensitivities(r1, r2, tof, mu);      % J 6x7, H 6x7x7
```

Build with `glam_build`, test with `glam_test`. The tests pass in GNU Octave 10.3, both
locally and in CI (Linux). The MEX source is standard, but it has not been run in MATLAB itself.

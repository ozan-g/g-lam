# Changelog

Versions follow [Semantic Versioning](https://semver.org/). The stable interface is:
- `include/glam/lambert.hpp` (C++);
- `include/glam/glam_c.h` (C);
- the `geelam` Python package (`pip install g-lam`, `import geelam`);
- the `glam_*` MATLAB functions.

Breaking changes to these interfaces bump the major version.

## 1.0.0 — unreleased

First public release candidate. Versions before 1.0.0 were internal development versions and
were not released. The defects found and fixed during development are listed below for the
record.

- **Fixed: `not_converged` for nearly coincident endpoints on the short way at a near-parabolic
  time of flight** (λ → +1 with σ below about 1e-4, |x − 1| below about 1e-3). The first
  derivative of T(x) lost all its digits there to cancellation; it is now computed from the
  exact identity y − λ³x = η + σ²λx. Found by a targeted search (`validation/hunt.py`), not by
  the constructed sets; regression set `data/acc_hunt_nearpar*.bin` (also in the unit tests). Results
  elsewhere change only within the conditioning floor; the largest change is the worst multi-rev
  error, 7.8e-11 → 7.3e-10 at κ = 5.4e-10 (`docs/failure_analysis.md` §4). Zero-rev solves are 2–6%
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

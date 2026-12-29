# Independent validation guide

This page is for someone who has never met the authors and wants to decide whether to trust
g-lam. It lists:
- every claim we make;
- the evidence behind it;
- how to check it yourself, in increasing order of effort.

Nothing in levels 1 and 2 depends on our benchmark harness, data files or other solvers.

## Level 1: does it give correct answers on my machine? (10 minutes)

```bash
git clone https://github.com/ozan-g/g-lam.git && cd g-lam
python -m pip install ".[test]"
python -m pytest tests/python                 # 65 tests, incl. 3,248 high-precision reference cases
python -m geelam.validate --n 20000             # independent validation, see below
```

To also check the C/C++ build on your compiler:

```bash
cmake -S . -B build && cmake --build build && ctest --test-dir build --output-on-failure
```

**What `python -m geelam.validate` does.** It shares no code or formulation with the solver.
1. **Construct a problem from a known orbit.** Draw an orbit, pick two points on it, and
   compute the time of flight in closed form by Kepler's equation in the forward direction.
   No root finding is involved, so the true orbit is known exactly (50 digits).
2. **Round** the positions and time to double precision. This is the problem g-lam is given.
3. **Re-solve the rounded problem at 50 digits** with a different formulation. It uses
   universal variables and Stumpff functions with a bracketed root finder; for multi-rev, a
   golden-section search for the minimum time, so that both branches get a reference.
4. **Measure the conditioning floor κ** of each problem: how much the exact answer moves when
   any input changes by one rounding. No double-precision solver can beat it.
5. **Grade g-lam.** Errors are compared with 1e-8, and with max(1e-8, 10κ).

**Expected output:** `PASS`, with zero unsolved problems and zero errors beyond
max(1e-8, 10κ) in all five families:
- zero-revolution;
- multi-revolution;
- near-singular;
- extreme hyperbolic;
- extreme time of flight.

Some near-singular problems exceed 1e-8: those have κ > 1e-9, i.e. the inputs themselves do
not determine the answer to 1e-8. The `beyond_10kappa` column is the one that must be zero.

**Test your own problem.** Compute a 50-digit reference for any Lambert problem:

```python
from geelam.validate import reference_solution
import geelam
[(v1_ref, v2_ref)] = reference_solution(r1, r2, tof, mu)          # zero revolutions
short, long_ = reference_solution(r1, r2, tof, mu, M=2)           # both 2-revolution solutions
v1, v2 = geelam.solve(r1, r2, tof, mu, M=2, branch="short")
```

## Level 2: is it at least as good as the solvers I already use? (30 minutes)

```bash
pip install lamberthub                    # and/or: conda install -c conda-forge pykep
python validation/crosscheck_pip.py --n 5000
```

This grades g-lam alongside those packages, called through their own public APIs, on the same
constructed problems with the same 50-digit references. Speeds printed by this script include
Python call overhead and are not a benchmark (see level 3).

## Level 3: reproduce the published tables (a day, mostly unattended)

`docs/reproducing.md` gives the full procedure:
1. fetch the third-party solvers;
2. build the C++/Fortran harness;
3. generate every data set from its seed;
4. compute references;
5. run the accuracy, ablation and timing studies.

Every table in the documentation names the script and the result file it came from.

## Claims ledger

Status codes used throughout the documentation:
- **[M]** measured; reproducible with the named command.
- **[P]** proved; the derivation is in the named document.
- **[O]** open; not yet verified. These are listed in `docs/limitations.md`.

| # | claim | status | evidence | check it with |
|---|---|---|---|---|
| 1 | No unsolved problem and no error beyond max(1e-8, 10κ), where κ is the conditioning floor of the inputs, in 2.6 million constructed problems (3.7 million solutions). A targeted search of 416,000 further problems at the solver's thresholds and feature combinations found one defect, in a corner none of those sets covered (nearly coincident endpoints, short way, near-parabolic time: `not_converged`). It is fixed and has its own regression set; versions before the fix fail there. | [M] | `docs/validation.md`, `results/accuracy_all_m2.csv`, `docs/failure_analysis.md` §4 | `python -m geelam.validate`; level 3 for the full count; `validation/hunt.py` |
| 2 | Median relative velocity error 3.3e-16, median error 1.06 κ. Worst cases: 5e-14 on 1M zero-rev problems, 7.3e-10 on multi-rev (an ill-conditioned problem, κ = 5.4e-10; 7.8e-11 before the near-parabolic fix); the largest ratio is 64.5 κ, in a family whose largest error is 7.3e-13 | [M] | `docs/validation.md` §3, `results/kappa_ratio.txt` | `validation/kappa_ratio.py` |
| 3 | The references are independent of g-lam: two formulations (Lancaster/Izzo at 60 digits; universal variables at 80) agree bit for bit on 64,000 problems; the constructed-problem references use a third route (Kepler's equation forward) | [M] | `docs/reference_independence.md` | `validation/run_uvref.sh` |
| 4 | Existence decisions for multi-revolution problems are correct wherever the double inputs decide them. On the tight near-minimum set, every decision that differs from the 50-digit reference has a time of flight within 4.4e-16 (2 ulps) of T_min. None differs beyond 1e-15. | [M] | `docs/validation.md`, `results/tight_existence.txt` | `ctest -R branches`; `pytest -k minimum_tof`; `validation/tight_existence.py` |
| 5 | Exact first and second derivatives, validated against independent 60-digit finite differences on 55,000 solutions in five families. Median error is 7e-16 (J) and 2e-15 (H); every solution returned finite derivatives. With 1.0 the largest errors (J 6.0e-5, H 0.42; 2.0: J 4.2e-11, H 0.42) are in the near-singular family and are the problems' own conditioning: the worst cases there and in the multi-rev family are within 0.4–4.2× a derivative conditioning floor. In the other three families H is not at its floor (worst ratios 3,536× zero-rev, 4,473× hyperbolic, 109,224× extreme TOF; J 480×, 67×, 7.5×), but those errors are small: at most 1.5e-12, and 1.2e-9 at extreme TOF. H at very short chords degrades as about 5·ε·R/c (a stated limitation). | [M] | `docs/sensitivities.md`, `results/sensitivities_validation.txt`, `results/sens_conditioning.txt` | `validation/sens_validate.py`, `validation/sens_condition.py` |
| 6 | On one Apple M2 core, in the same harness and with the same compiler, g-lam is the fastest of the solvers that solve every problem (including EXCALI, the one other such solver, which takes 1.15–2.1× g-lam's time): on every constructed set under GCC, and on all but three under clang (ivLam1, zero-rev only with a 68 MB table, is 2–10% faster on near-parabolic, near-0° and near-180°). It is fastest on every multi-revolution set (1.3–1.7× ahead) and on 37 of 40 real-body scenario slices. Faster times by solvers that decline many problems (ivLam1/ivLam2 on long-TOF and near-same) are reported with their failure rates. | [M] (M2 only) | `docs/benchmark_fairness.md` §7, `docs/scenarios.md` §2, `results/timing_same_m2.csv` | `validation/run_timing_same.sh`; x86 is **[O]** |
| 7 | The speed comes from the starting-guess tables; the accuracy from the time-of-flight formula and the cancellation-free geometry; the robustness from the bracket, the stopping test and the compact table domain | [M] | `docs/ablation.md` | `build_abl.sh && validation/run_ablation.sh` |
| 8 | The tables generalise: no failure far outside their fitted domain (TOF ratios 1e-9 to 1e18, radius ratios 1e±6, M up to 1e8) | [M] | `docs/generalisation.md` | `validation/run_extreme_refs.sh` |
| 9 | T_min(M) > Mπ, so `solve_all` and `max_revolutions` need at most one existence test | [P] (classical) | `docs/tmin_bound.md` | `validation/verify_tmin.py` |
| 10 | Competitor failures are real, not harness artefacts | [M] | `docs/failure_analysis.md`, `docs/benchmark_fairness.md` §3 | `validation/fidelity_lamberthub.py`, `crosscheck_pip.py` |
| 11 | Thread-safe | [M] | `tests/cpp` suite `threads` (also under ThreadSanitizer in CI), `tests/python` | `ctest -R threads` |
| 12 | Works on Linux, macOS and Windows with GCC, Clang and MSVC | [M] GitHub Actions on every push (`ci.yml`; results in the repository's Actions tab), 13 jobs: Ubuntu GCC and Clang (each also with AVX2), macOS (Apple Silicon) Clang, Windows MSVC, ASan/UBSan and TSan, Python 3.9 and 3.13 on Linux and 3.12 on macOS and Windows, Octave MEX. Intel macOS is covered only by the release workflow, which builds the wheel and runs the Python tests and a short `geelam.validate` | `.github/workflows/ci.yml` | CI logs |
| 13 | Robustness is **shared**, not unique: of 20 other open solvers benchmarked, EXCALI (2026) also has zero failures on the stress sets and on all 2.6 M constructed problems. g-lam's worst-case errors are smaller (5.0e-14 vs 5.7e-9 on 1 M typical zero-rev problems) and, unlike EXCALI, it provides derivatives | [M] | `docs/solver_survey.md`, `results/survey/` | `validation/fetch_baselines.sh && ./build_survey.sh && tools/run_survey.sh` (minutes) and `tools/run_survey_val.sh` (2.6 M sets) |
| 14 | Optional plane normal: the direction axis, and the transfer plane for antipodal endpoints, where the answer equals the limit of nearly antipodal transfers in that plane | [M] | `docs/usage.md`, `docs/limitations.md` §2.1 | `ctest -R plane` |
| 15 | Any units: exact power-of-two rescaling of length and time, bit-identical results for typical units; unrepresentable answers are reported, never returned as inf | [M] | `docs/usage.md` (Units) | `ctest -R units` |

Claims 1, 2, 5–8 and 13 were established with 1.0 or earlier. For 2.0:

| # | claim | status | evidence | check it with |
|---|---|---|---|---|
| 16 | On the 36 reference sets 2.0 has no error above 1e-8, no wrong existence decision, and returns the same bits for single and batch calls | [M] | `results/v2/accuracy.txt` | `bash validation/v2/run.sh` |
| 17 | `error_estimate` is above the true error on all 1.4 million solutions of those sets | [M], not proved | `results/v2/error_estimate.txt` | `bash validation/v2/run.sh`; `ctest -R error_estimate` |
| 18 | On one Apple M2 core, with Clang and with GCC, 2.0 is the fastest solver per call on 53 of 54 timing sets (with Clang level with ivLam1 on longtof). On the other, nearsame, only solvers that decline 69% of the problems are faster | [M] | `docs/results_v2.md` §1–2, `results/v2/timing_same_m2.csv`, `survey_time.csv` | `validation/v2/campaign_timing.sh` |
| 19 | No failure (error above 1e-8, unsolved, or wrong existence) on 2.6 million constructed problems, 29 stress sets and 21 mission scenarios | [M] | `docs/results_v2.md` §4, `results/v2/accuracy_all_m2.csv` | `validation/v2/campaign_accuracy.sh` |
| 20 | The targeted search on 336,784 new problems found no failure in the final code. An earlier run of it found two defects, now fixed | [M] | `results/hunt/hunt_summary_v2_final_20261228.txt`, `docs/failure_analysis.md` §5 | `validation/hunt.py` |
| 21 | 2.0 is faster than 1.0 on x86-64: single calls 11–39%, batches 3.0–6.2 times, on three server processors | [M], shared cloud machines | `results/v2/x86_speed.txt` | `validation/v2/versions/run.sh` |
| 22 | Jacobians near 0° and 180° (1e-7 to 0.05 rad) at radius ratios up to 1e18, and at chords down to 1e-9, are accurate to 1.3e-12 in every block (3,240 problems), and the velocities returned with them are within `error_estimate` | [M] | `results/v2/sens_extreme.txt` | `python validation/sens_extreme.py`; `ctest -R sens_extreme` |
| 23 | The safeguarded solver stays within `error_estimate` for nearly coincident endpoints, with and without FMA (5.3 million answers each) | [M], not proved | `results/v2/backup_solver.txt` | `validation/v2/backup_solver.cpp`; `ctest -R backup` |
| 24 | `solve_all` returns the bits of `solve` in any units | [M] | `tests/cpp` suite `same_bits` | `ctest -R same_bits` |

For the direct solver of 2.1 ([version_2_1.md](version_2_1.md)):

| # | claim | status | evidence | check it with |
|---|---|---|---|---|
| 25 | On 58 reference sets the C library has no error above 1e-8, no wrong existence decision, the same bits through all five kinds of call, and no error above `glam_error_estimate` | [M] | `results/v21/accuracy.txt` | `bash validation/v21/run.sh` |
| 26 | Its tables give x within 7.2e-16 and the minimum time within 4.5e-16 (relative) | [M] at 0.78 million points | `results/v21/tables.txt` | `validation/v21/tables.cpp` (x86-64) |
| 27 | On one Apple M2 core the C library is the fastest, per call, of 14 solvers on 13 of 14 timing sets; on the other, nearsame, only a solver that leaves 69% of the problems unsolved is faster. Single calls only | [M] | `docs/results_v2_1.md`, `results/v21/compare_time_*.csv` | `zsh validation/v21/compare.sh` |
| 27 | It agrees with 2.0 within rounding on 55 million random problems | [M] | `results/v21/against_v2.txt` | `validation/v21/against_v2.py` |

## Where to look hardest

Areas where a solver is most likely to go wrong, and where independent eyes help most:
- **Geometry edges:** transfer angles within 1e-8 rad of 0°, 180° or 360°; r2 nearly equal to
  r1 (chord ≪ |r|); one radius much larger than the other.
- **Time edges:** times of flight just above the multi-revolution minimum; extremely short
  hyperbolic and extremely long elliptic transfers; M from 1 to 1e8.
- **The direct solver of 2.1:** problems next to the edges of its table cells, |λ| near 0.985, M ≥ 3, transfer angles within 1e-7 rad of 180°.
- **The 2.0 core:** x86-64 with AVX2 (unit tests only), problems next to the edges of the
  starting-guess table (T near 2^−12 and 2^41), and any problem whose error exceeds `error_estimate`.
- **The 1.0 additions:** the plane normal (antipodal and polar transfers) and extreme units
  (positions, times or mu far from 1, including subnormal mu).
- **Platforms:** x86-64 Linux and Windows, where correctness has been checked only in CI (and
  the 2.73 M accuracy run on a GitHub Windows machine, `results/windows_github/`) and speed only
  against 1.0; Linux on ARM; the AVX-512 code, which nobody has run; Intel Macs, which only the release build covers; speed on your own hardware relative to the
  solvers you use.
- **Derivatives:** first and second derivatives against your own finite differences, especially
  near the minimum time and at short chords (the known H limitation).

## What would falsify these claims

Reports of any of the following are bugs, and we want them (open an issue with the inputs,
printed with 17 significant digits):
- a problem where g-lam's error exceeds max(1e-8, 10κ), where κ is computed with
  `geelam.validate.conditioning`;
- a `not_converged` status, except from `sensitivities` at times of flight outside about 1e-76 to 1e24 of the time scale
  (`docs/limitations.md` §4);
- a multi-revolution solution that exists, per `reference_solution`, but which g-lam reports
  as `no_solution`, for a time of flight more than 1e-12 relative above the minimum;
- different results from the same inputs on different threads;
- a finite answer returned where the true answer cannot be represented in double precision, or
  `invalid_input` for a problem whose answer can (see `docs/usage.md`, Units);
- with a plane normal, a solution outside the plane through r1 and r2 closest to that normal, or
  moving clockwise about it when prograde was requested.

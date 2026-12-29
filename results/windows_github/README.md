# Windows x86-64 accuracy runs on GitHub Actions

Two runs of the workflow *Windows accuracy (2.6 M)* (`.github/workflows/windows-accuracy.yml`), in the development repository:

1. **g-lam 2.1.1 with its tables**, 29 December 2026, three compilers: `v2_1_1/`.
2. **An older one, of code from before release 1.0.0**, 29 November 2026, with the other solvers: every other file here.

## 1. g-lam 2.1.1 (`v2_1_1/`)

The C library as Windows users get it, on all 58 reference sets (3.9 million solutions, including the 2.6 million constructed problems),
graded by `validation/v21/accuracy.cpp` exactly as on the M2 (`results/v21/accuracy.txt`).

| | Microsoft 19.52 | Clang 22.1 (clang-cl) | GCC 15.2 |
|---|---|---|---|
| sets | 58 | 58 | 58 |
| errors above 1e-8 | **0** | **0** | **0** |
| existence decided wrongly | 0 | 0 | 0 |
| problems with a bit different between the five ways of asking | 0 | 0 | 0 |
| errors above the error estimate | 0 | 0 | 0 |
| unit tests | 38 of 38 | 38 of 38 | 38 of 38 |
| C++ headers with `glam::tables` against the C library | same bits | same bits | same bits |

`timing_*.txt` compares the library without the tables (A) and with them (B), in cycles. The machines were shared and may differ from one
compiler to the next, so compare only A with B in one file, and roughly: single calls take 38–61% fewer cycles, one-branch batches 28–64% fewer.

### The benchmark kit (`v2_1_1/kit/`)

The kit in `windows/`, repaired in 2.1.1, run in full on the same day (46 minutes, steps `build`, `acc`, `sens`; AMD EPYC 7763; GCC 16.2.0 and Clang 23.1.5).
Its code is development commit 77bd815, just before the release; the solver gives the same answers. The kit uses the C++ headers without the tables.
Of the 2,730,028 problems g-lam has **0** errors above 1e-8 with either compiler, and no derivative failed. The other solvers' rows are in the same files.
The kit's unit tests and timing steps were not run.

## 2. The run of 29 November 2026 (before 1.0.0)

- **Run:** 46 minutes, steps `build`, `acc`, `sens`.
- **Code:** commit 7d5de29, before the near-parabolic derivative fix (`docs/failure_analysis.md`
  §3, B). See "Code version" below.
- **Machine:** AMD EPYC 7763, GitHub `windows-latest` (Windows Server 2025), 2 logical
  processors (`sysinfo.txt`).
- **Compilers:** GCC 16.2.0 (w64devkit 2.11.0) and Clang 23.1.5 (llvm-mingw 20261104).
- **Problems:** 2,730,028 for each build: the 2.6 M constructed problems, the stress sets and the
  mission scenarios, all solvers. Derivatives were checked against the 60-digit references.
- **Not run:** the unit tests (`summary.txt` says "no result" for that reason; CI runs them on
  Windows with MSVC) and every timing step. Timing needs a quiet machine.

Files are copied unchanged from the results zip, except for line endings. The console log is left
out.

### Result for g-lam

| | Clang | GCC | Apple M2, clang (`results/accuracy_all_m2.csv`) |
|---|---|---|---|
| sets | 57 | 57 | 57 |
| problems | 2,730,028 | 2,730,028 | 2,730,028 |
| errors beyond 10κ, all sets except mrev_tight | **0** | **0** | 0 |
| errors beyond 10κ on mrev_tight (deliberately ill-posed, `docs/limitations.md` §2) | 118 | 116 | 117 |
| sets whose counts (fails, n, existence mismatches, beyond 10κ) equal the M2's | 56 of 57 (all but mrev_tight) | 53 of 57 | — |
| existence mismatches outside mrev_tight | 0 | 0 | 0 |
| derivatives (J, H) failed | 0 | 0 | 0 |

"fails" in the CSV files counts errors above 1e-8. It includes the near-singular sets, where the
inputs allow no better (all those errors are within 10κ).

- **Clang build:** it reproduces the M2's counts on every set except mrev_tight, where
  tof is within 1e-16…1e-14 of T_min and one ulp decides existence.
- **GCC build:** it differs from the M2's clang build in the last bits, for a different
  compiler and libm. Its counts differ on x_sigma_tiny, near_singular_zero and near_singular_mrev
  (errors above 1e-8 but within 10κ) and on mrev_tight, with 0 errors beyond 10κ outside
  mrev_tight.
- **Derivatives:** `sensitivities.txt` matches the M2 summary
  (`results/sensitivities_validation.txt`) to the printed digits, except for the largest J error
  on sens_zero under GCC, which is 5.7e-14 against 9.6e-14.

### Code version

The fix changes only the first derivative T'(x) used by the iteration, in the region σ < ~1e-4 with
|x − 1| < ~1e-3. On the M2, before and after the fix, the same 2.73 M problems give 0 failures
and an unchanged err/κ distribution (`results/hunt/hunt_fix_verification_20261129.txt` §3). This
run therefore stands for the fixed code as well. For the current version see section 1.

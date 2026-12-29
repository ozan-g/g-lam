# Windows x86-64 accuracy run on GitHub Actions

- **Workflow:** *Windows accuracy (2.6 M)* (`.github/workflows/windows-accuracy.yml`), run
  on 29 November 2026 in the development repository, 46 minutes, steps `build`, `acc`, `sens`.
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

## Result for g-lam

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

## Code version

The fix changes only the first derivative T'(x) used by the iteration, in the region σ < ~1e-4 with
|x − 1| < ~1e-3. On the M2, before and after the fix, the same 2.73 M problems give 0 failures
and an unchanged err/κ distribution (`results/hunt/hunt_fix_verification_20261129.txt` §3). This
run therefore stands for the fixed code as well. A rerun at the release commit is simple: run the
workflow by hand.

# Benchmark on your own PC (Windows or Linux, x86-64)

**Windows:** double-click `RUN_ME.bat`. **Linux:** `sh windows/linux.sh` (its first lines name the packages it needs).
Both build all solvers, time them on one core, check their accuracy, and leave one results file.

Scripts that repeat the Apple M2 campaign on Windows x86-64, with **GCC 16.2** (the same version
as on the M2) and **Clang (LLVM 23)**. `RUN_ME.bat` starts `windows/kit.ps1`, which runs the steps
of `windows/bench.sh`.

**Where they run.** The GitHub Actions workflow **Windows accuracy (2.6 M)**
(`.github/workflows/windows-accuracy.yml`, started by hand) runs them with the steps `build`,
`acc` and `sens` on a GitHub Windows machine. Its data (`data/val/`) comes from the release
`val-data`, made by `zsh tools/make_val_data.sh upload`, and every file is checked against
`data/val.SHA256SUMS`. Results: `results/windows_github/`.

The timing steps need a quiet PC of your own. Results from one, an AMD Ryzen 5 5500: [`docs/results_ryzen.md`](../docs/results_ryzen.md). Run `RUN_ME.bat` from a clone of the repository.
The timing sets are generated during the build by the same programs and seed as on the M2 (the
mission scenarios are timed only if `data/scenarios/timing/` has been made as described in
`docs/reproducing.md`). `-Quick` uses small sets.

Third-party solvers are not in the repository. The scripts download them at fixed versions, each
checked by SHA-256:

- w64devkit 2.11.0 (GCC 16.2, gfortran, CMake);
- llvm-mingw 20261104 (LLVM 23.1.5, MSVCRT);
- the Fortran Astrodynamics Toolkit at a6da9b0;
- ivLam2 2.41, plus ivLam1 1.06 with its 68 MB table;
- EXCALI 5eea3af, ConfluentContour 8b0194a, Exact-Solution-Comparison 1827e07 and Fastlambert ffe5dfc.

Addresses and checksums: `downloads.txt`.

The source archives are identical to the checkouts used for the M2 results.

## What a run does

1. **Checks:**
   - 64-bit Windows, 10 GB free on C:, on mains power, internet;
   - other programs using the processor.
2. **Downloads** the tools and solvers into `C:\glam_bench`, about 450 MB, once.
3. **Runs the steps** (`windows/bench.sh <step>`), each with its own time limit. If the PC
   restarts, starting `RUN_ME.bat` again continues after the last finished step.
   `GLAM_KIT_STEPS=build,acc,sens` runs only the named steps; `-Quick` uses small sets and one
   repetition.

| step | what | as on the M2 |
|---|---|---|
| `build` | Fortran solvers (gfortran); every C++ harness and solver twice, by GCC and by Clang (Clang compiles against GCC's libstdc++, so one runtime links both with the Fortran objects) | `build.sh`, `build_same.sh`, `build_survey.sh` |
| `unittest` | CMake + CTest suites, GCC and Clang builds | `ctest` |
| `tables_<c>` | size and cache behaviour of g-lam's tables, and the time at their edges, twice (`src/bench/table_cost.cpp`) | the same program |
| `time_<c>` | every solver in one program, 8 zero-rev + 6 multi-rev sets, 9 repetitions, in two link orders (the better one counts); real-body scenario slices if present, 5 repetitions | `validation/v21/compare.sh time` |
| `extra_<c>` | derivative timing vs ivLam2; multi-thread throughput (8 threads, and all) | `timing_extra` |
| `acc` | accuracy and failures of every solver on the stress sets and mission scenarios, and on the 2.6 M constructed problems when `data/val/` is present, both builds, on all cores | `validation/run_accuracy_all.sh`, `tools/run_survey_val.sh` |
| `sens` | only with `data/val/`: J and H against the 60-digit references (`src/bench/sens_grade.cpp`, a C++ port of `validation/sens_validate.py grade` that reproduces the M2 summary to every printed digit) | `validation/sens_validate.py grade` |

Timing steps wait for a quiet PC and are pinned to logical processor 2, so the thread stays on one
core.

**Robust builds.** Every build starts from an empty build folder. The unpacked Fortran Toolkit is
checked against its zip on every run, and after each Fortran compile the build checks that the
module files exist (rebuilding in a second folder if not). `events.log` records any of this, and
`sysinfo.txt` names the antivirus.

**Not included:**
- generating the references and computing κ. These are high-precision Python, independent of the
  hardware.
- the Python package. It is tested on Windows in CI (`.github/workflows/ci.yml`).
- MSVC. It is tested for correctness in CI.

## Results

`C:\glam_bench\out` is zipped to the Desktop as `g-lam-results-<PC>-<date>.zip`. The file names
follow the M2 results:

- `timing_<c>.txt` (the table to read), `timing_<c>.csv`, `table_cost_<c>.txt`, `timing_extra_<c>.txt`;
- `accuracy_all_<c>.csv`, `survey_acc_<c>.csv`, `sensitivities.txt`, `unittest_<c>.txt`;
- `sysinfo.txt`, `summary.txt`, `events.log` (time limits, busy-machine waits, build retries), and `logs/`.

On the Mac (same compiler), the accuracy step reproduces every row of
`results/accuracy_all_m2.csv` and `results/survey/acc.csv` for the stress and scenario sets.

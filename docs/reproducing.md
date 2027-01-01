# Reproducing the published results

Everything in the documentation was produced by scripts in this repository. Each table names the
script and the result file it came from. This page gives the full sequence.

**For checking g-lam itself, you do not need any of this:** `docs/independent_validation.md`
(levels 1–2) is self-contained. This page reproduces the *comparison* with other solvers and the
studies behind the design claims.

## 0. Requirements

| need | used for | tested with |
|---|---|---|
| C++17 compiler | g-lam, harness | Apple clang 21, GCC 16.2 |
| gfortran | ivLam1, ivLam2, Fortran Astrodynamics Toolkit | gfortran 16.2 |
| Python ≥ 3.9 with numpy, mpmath (gmpy2 strongly recommended: 3–5× faster) | references, validation | Python 3.12, mpmath 1.4 |
| zsh, git, curl, unzip | scripts | macOS 27 |
| Octave (optional) | MATLAB interface | Octave 10.3 |

The scripts locate the repository from their own path. Environment variables:

| variable | meaning |
|---|---|
| `PY` | the Python to use |
| `GLAM_NOSPACE_ROOT` | a space-free alias (symlink) of the repository. GCC's driver breaks on spaces in paths; only needed for `build_gcc.sh` and `build_same.sh`. |
| `GLAM_TOOLCHAIN` | prefix of the GCC 16 / gfortran toolchain for `build_same.sh`. It defaults to `env/lam` in the repository, an optional project-local conda environment (`env.sh` puts it on `PATH`). |
| `GLAM_IVLAM_TREE`, `GLAM_IVLAM1_DIR` | ivLam coefficient files, if not in the default `baselines/` locations |

All timings in the documentation were measured on an Apple M2, one core, with the load average
below 4. Other machines will give different absolute numbers; compare ratios.

## 1. Third-party solvers

```bash
sh validation/fetch_baselines.sh
```

This downloads the exact versions used: git commits, and Zenodo records with SHA-256 checks.
Licences are listed in `THIRD_PARTY.md`. The original solver packages are not redistributed
here; only the benchmark ports in `src/baselines/` and `src/survey/` are, under their original
licences (`LICENSES/`).

## 2. Build

```bash
./build.sh bench bench_mrev bench_sens gencases gencases_mrev gencases_extreme gencases_scenarios sens_dump_ivlam diag_fail
./build_same.sh        # one harness, every solver: build/same_clang, same_gcc (all-GCC), same1_* (with ivLam1)
pip install ".[test]"  # the g-lam Python package (used by the validation scripts)
```

## 3. Inputs

The accuracy sets are committed in `data/`, together with their 60-digit references
(`*.ref.bin`), the independent 80-digit references (`*.uvref.bin`) and the conditioning floors
(`*.cond.bin`). Check them against `data/SHA256SUMS` with `shasum -a 256 -c data/SHA256SUMS`.

They can be regenerated from the generators with these seeds:

| sets | command |
|---|---|
| main, hyperbolic, nearpara, longtof, near180, near0, near360, nearsame | `build/gencases <set> 5000 101 data/acc_<set>.bin` |
| mrev1, mrev5, mrev20, mrev100 | `build/gencases_mrev M 2000 (300+M) data/acc_mrevM.bin` |
| mrev1000, mrev10000, mrev100000 | `build/gencases_mrev M 1000 S data/acc_mrevM.bin`, S = 930, 909, 990 |
| x_sigma_tiny | `build/gencases_extreme sigma_tiny 3000 4242 data/acc_x_sigma_tiny.bin` |
| hunt_nearpar (regression set) | `python validation/make_hunt_regression.py`, then `src/bench/ref.py`, `validation/condition.py zero` and `src/bench/ref_uv.py zero` on it (commands in the script header) |
| timing sets | `build/gencases <set> 1000000 7 data/time_<set>.bin` (multi-rev: `gencases_mrev M 200000 7`) |
| scenarios | `build/gencases_scenarios`, `python validation/gen_scenarios_real.py` |

The remaining out-of-domain sets (x_ultralong, x_ultrafast, x_ratio, x_mrev_*) and the
near-minimum/far/nearsame multi-rev sets were generated with earlier versions of the
generators. The committed files are the canonical inputs. New instances with any seed can be
made with the current generators and graded with the same scripts.

**Large constructed sets** (2.6 million problems, about 3 h on the 8 cores of an M2, not committed):

```bash
PY=python zsh validation/run_construct.sh > data/val_construct.log 2>&1   # per-family counts; ends with DONE
```

Every case is a deterministic function of (family, seed, index), so the sets are identical on
every machine.

## 4. References and conditioning

```bash
zsh validation/run_uvref.sh            # independent 80-digit references; agreement report: results/ref_independence.txt
zsh validation/run_extreme_refs.sh     # same for the out-of-domain sets
PY=python zsh validation/run_heavy.sh  # conditioning floors, real-body scenarios, derivative validation, all-solver accuracy
```

## 5. Studies

| study | command | output | document |
|---|---|---|---|
| accuracy, every solver, every set | §5b (other solvers) and §5c (g-lam, EXCALI) | `results/v2/`, `results/v21/` | `docs/validation.md`, `docs/scenarios.md`, `docs/generalisation.md` |
| failure categories | `build/same_clang why ...` (see the script header) | `results/failure_categories_m2.txt` | `docs/failure_analysis.md` |
| ablation | `bash validation/ablation/run.sh build`, then `acc`, `time` (about 1 minute each) | `results/v21/ablation_*.csv` | `docs/ablation.md` |
| references of the out-of-domain sets | `zsh validation/run_extreme_refs.sh` | `data/acc_x_*` | `docs/generalisation.md` |
| derivatives | `python validation/sens_validate.py ...` | `results/v2/sensitivities.txt` (1.0: `results/sensitivities_validation.txt`) | `docs/sensitivities.md` |
| derivatives with radii of very different size, short chords | `python validation/sens_extreme.py --n 120 --seed 11` (1 minute) | `results/v2/sens_extreme.txt` | `docs/sensitivities.md` |
| safeguarded solver against its error estimate | `validation/v2/backup_solver.cpp` (command in its header; seconds) | `results/v2/backup_solver.txt` | `docs/version_2.md` §5 |
| timing, clang and all-GCC, natural and shuffled order | `zsh validation/run_timing_same.sh` (2 h on an M2; waits for a quiet machine) | `results/timing_same_m2.csv` | 1.0 only; 2.0: §5b, 2.1: §5c |
| solver survey as run for 1.0 (current: §5b, §5c) | `validation/fetch_baselines.sh && ./build_survey.sh && tools/run_survey.sh`, then `tools/run_survey_val.sh` (2.6 M sets) | `results/survey/` | `docs/solver_survey.md` |
| T_min bound | `python validation/verify_tmin.py` | console | `docs/tmin_bound.md` |
| fidelity of the ports | `python validation/fidelity_lamberthub.py ...` | console | `docs/benchmark_fairness.md` §3 |
| pip-installable solvers | `python validation/crosscheck_pip.py` | console | `docs/independent_validation.md` |

## 5b. g-lam 2.0 figures

```bash
bash validation/v2/run.sh        # accuracy, batch = single, error estimate on the 36 sets (about 1 minute once built)
python tools/tablegen/gen_table.py /tmp/t.hpp && cmp /tmp/t.hpp include/glam/guess_table.hpp
python tools/tablegen/gen_kernel_poly.py --check
```

The first writes `results/v2/accuracy.txt` and `error_estimate.txt`. The comparison with every other solver needs the builds of §1–2
(`build_same.sh`, `build_survey.sh`, with `baselines/fastlambert` for that solver):

```bash
validation/v2/campaign_accuracy.sh    # accuracy_all_m2.csv, survey_acc.csv; about 1.5 h
validation/v2/campaign_timing.sh      # survey_time.csv, timing_same_m2.csv, timing_extra_m2.txt; about 2 h, quiet machine
python tools/report_v2.py             # docs/results_v2.md from these files
bash validation/v2/versions/run.sh old/include   # against another version of g-lam, on any machine; minutes
```

The remaining files in `results/v2/` came from development harnesses that are not in this repository; each says how it was made.

## 5c. g-lam 2.1 figures

```bash
bash validation/v21/run.sh       # accuracy.txt; about a minute once built
# against the other solvers; needs their builds (§1-2). Quiet machine; `time` takes an hour
for step in build acc time porkchop scenarios scenarios_ivlam1 kappa; do zsh validation/v21/compare.sh $step; done
for step in build acc time; do bash validation/ablation/run.sh $step; done   # docs/ablation.md
python tools/doc_tables.py       # docs/results_v2_1.md, and the tables of every other page; --check compares only
python tools/make_figures.py     # docs/figures/
```

Its header shows the timing command. `validation/v21/against_v2.py` and `validation/v21/tables.cpp` say how to run them; the tables themselves:
[version_2_1.md](version_2_1.md) §5.

## 6. Windows / x86

`windows/README.md`: `RUN_ME.bat` fetches portable GCC 16.2 and Clang (LLVM 23) toolchains and
the third-party solvers, builds everything with both compilers and repeats the M2 campaign: unit
tests, same-harness timing, survey, accuracy on all 2.6 M problems, derivatives. The
hand-started workflow **Windows accuracy (2.6 M)** runs its accuracy steps on a GitHub Windows
machine: `results/windows_github/`. The timing steps have been run on one PC, an AMD Ryzen 5 5500:
`results/ryzen5500/`, summarised by `python tools/report_ryzen.py` in `docs/results_ryzen.md`.

## Measured run times (Apple M2, 8 cores, 27 November 2026)

| phase | command | wall time |
|---|---|---|
| constructed sets with references and κ | `validation/run_construct.sh` | 3.05 h (zero 42 min, mrev 106 min, near-singular 23 min, hyperbolic 5 min, tof 8 min) |
| conditioning floors, all accuracy sets | first block of `validation/run_heavy.sh` | 6 min |
| real-body scenarios with references and κ | `validation/gen_scenarios_real.py` | 4 min |
| derivative validation, 55,000 solutions | `validation/sens_validate.py build/grade` | 26 min |
| every solver on every accuracy set | `validation/run_accuracy_all.sh` | 34 min (`tof_mrev` alone 29 min, mostly Gooding at M up to 1e8) |
| timing, clang and GCC, derivatives, threads | `validation/run_timing_same.sh` | 2 h 01 min |

`validation/run_overnight.sh` waits for the `DONE` line in `data/val_construct.log`, then runs the
remaining steps (about 6.5 h in all). Every step is time-limited;
limit hits and long waits for a quiet machine are logged to `results/chain_events.log` (created by the run).

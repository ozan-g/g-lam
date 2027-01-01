# Code versions behind the results

g-lam was developed in a private repository. This public repository starts at the 1.0.0
release, exported from one development commit; the release commit's message names it. Some
result files name a development commit (a 7-character ID), and they were made at different
points of development. This page lists, for every result file, the code that produced it and
what has changed in the solver since then. A development ID cannot be checked out here.

## Solver versions

Only changes to the solver itself (`include/glam/`, `src/glam_c.cpp`) count here. Changes to
benchmarks, documentation or tooling do not change a result.

| version | development commits | solver changes it contains |
|---|---|---|
| **A** (26 Nov 2026, before 20:52) | up to 857b742, 961c919, e27c3df | the pre-1.0 solver |
| **B** (26 Nov 23:42 – 27 Nov 13:30) | 4d500db, 2464863, 37c7b93, 1e41029, 21cf38c, 4da34e7 (identical solver) | A + the 1.0 API work (status codes, non-convergence detection, residual stop near the multi-rev minimum, power-of-two rescaling, early exit for T ≤ Mπ) + the two 1.0 accuracy fixes (velocity reconstruction at extreme radius ratios; a Newton correction near the parabola) |
| **C** (27 Nov 23:11 – 29 Nov 17:34) | 31aad57 … 7d5de29, 6dbf3bb (identical solver) | B + `plane_normal` for antipodal endpoints, internal scaling of extreme units |
| **D** = release 1.0.0 | b607476 and later | C + the near-parabolic derivative fix (`docs/failure_analysis.md` §3, B) |
| **E** (prepared as 1.0.1, never released) | after 1.0.0 | D + collinear input rejected to within rounding; thread-start failures handled in batches. Output is bit-for-bit that of D on all 36 accuracy and validation sets |
| **F** = 2.0.0 | after E | the new core: kernel, starting guess, exact cross product, double-double near the minimum, error estimate ([version_2.md](version_2.md)). Results differ from D and E in the last digits, and by much more where those lost accuracy |
| **G** = 2.1.0 | after F | the direct solver in the C library ([version_2_1.md](version_2_1.md)). The C++ headers are those of F |
| **H** = 2.1.1 | after G | the same solver, now also in Windows builds with any compiler, in the C++ headers with `glam::tables`, and in MATLAB. The C library gives the bits of G on the 58 sets on the M2 |
| **I** = 2.2.0 | after H | the same solver, same bits; derivatives of multi-revolution flights of extreme length (T about 1e19) corrected; `glam_uses_tables` |
| **J** = 2.2.1 | after I | the same solver, same bits; in MinGW builds `solve_batch` gives its threads the x87 setting of the caller |

## Result files

| file(s) | version | still valid for the release because |
|---|---|---|
| `accuracy_all_m2.csv`, `heavy.log`, `overnight.log`, `kappa_ratio.txt`, `conditioning.txt` | B | Version C on Windows (`windows_github/`) gives the same counts per set on all but the ill-posed mrev_tight. Version D, rerun per problem, gives the same err/κ distribution (`hunt/hunt_fix_verification_20261129.txt` §3). κ does not depend on the solver. |
| `timing_same_m2.csv`, `timing_extra_m2.txt` | B | C and D were timed against B's sets: −6% to +2.2% (verification file §5; `api_overhead.txt` for the public API). Replaced by `v2/` and `v21/`. |
| `fix_cost_ab.txt` | the solvers before and after the 1.0 fixes (6c3d465, 21cf38c) | It measures exactly that difference. |
| `sensitivities_validation.txt`, `sens_shortchord.txt`, `tight_existence.txt`, `scenarios_real_gen.txt` | B | Version C on Windows reproduces the derivative summary (`windows_github/sensitivities.txt`). The others are about the problems and references, not the solver. |
| `failure_categories_m2.txt`, `generalisation_m2.txt`, `scenarios_acc_m2.txt` | A | They are mainly about the other solvers. Their g-lam lines show the pre-1.0 solver: `generalisation_m2.txt` still has 16 g-lam failures on x_ultrafast and 2.1e-12 on x_ratio. Version B fixed both. The current values are in `v21/`; the documents use those. |
| `v21/` | G; `interfaces_m2.txt`: H | The figures of 2.1: the C library against the reference sets, against 2.0 and against the other solvers (`compare_*`), and the ablation (`ablation_*`). |
| `v2/` | F | All of g-lam 2.0's own figures. The files below and above were made with earlier versions and are **not** 2.0 results. Two solver changes came after the campaign. Bitwise selects (`simd.hpp`) leave every result bit for bit the same (36 sets) and do not change the Clang build on ARM, so only the GCC timings were repeated. The last fixes (`docs/failure_analysis.md` §3, C3–C7) leave the accuracy and error-estimate summaries of the 36 sets and of the 22 scenario sets unchanged, and `solve` and typical derivative times within 1%, so the timings were not repeated; `sensitivities.txt`, `sens_extreme.txt`, `sens_shortchord.txt` and `backup_solver.txt` were made with the final code. The rows of hunt_nearpar were graded again on 29 December 2026 against corrected references ([results_v2.md](results_v2.md)). |
| `hunt/hunt_summary_v2_final_20261228.txt` | final 2.0 | The targeted search on the code as released, and on a build with only the safeguarded solver. |
| `hunt/hunt_summary_v2_20261228.txt` | F | The same search with other problems, before the last fixes (`docs/failure_analysis.md` §3, C3–C7). |
| `ref_independence.txt`, `ref_independence_extreme.txt`, `scenario_refs.txt` | none | They check references against each other. No g-lam code is involved. |
| `survey/`, `api_overhead.txt` | C | The survey's 35 g-lam rows are identical to those of `accuracy_all_m2.csv` (version B), so C did not change them. D changes them as above. |
| `windows_github/` | C (7d5de29) and H (`v2_1_1/`) | See its README. |
| `hunt/hunt_summary_20261129.txt`, `hunt/nearpar_tinychord_scan_20261129.txt` | C | They record the defect that D fixes, so they show version C's behaviour on purpose. |
| `hunt/hunt_fix_verification_20261129.txt` | C (6dbf3bb) against D | It compares the two. |

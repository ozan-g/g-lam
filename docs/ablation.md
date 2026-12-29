# Ablation: what each part of g-lam buys

**Question a reviewer will ask:** "Why is it faster and more robust? Which part is responsible for which gain?"

**Method.** The C library of version 2.1 is built 14 times, each time without one component or with the conventional alternative in its place
(switches `GLAM_ABL_*`, listed in `include/glam/glam.hpp`). Every build is called through the same public functions on the same problems, in turns.
Accuracy is measured against the high-precision references.

**Status:** [M], 29 December 2026. One core of an Apple M2, Clang 21, `-O3`; fastest of 5 runs. Differences of a few per cent are noise or code placement.
Raw data: [`ablation_time.csv`](../results/v21/ablation_time.csv), [`ablation_accuracy.csv`](../results/v21/ablation_accuracy.csv). Reproduce (minutes):

```bash
for step in build acc time; do bash validation/ablation/run.sh $step; done && python tools/doc_tables.py
```

This study replaces one of November 2026, made before 1.0, when the solver was a different one.

## 1. The layers of the solver

A problem goes through up to three solvers. Each is there for a reason, and each can be taken away:

| layer | what it is | who uses it |
|---|---|---|
| **tables** (2.1) | the solution is read from a table; no iteration | every interface (C++: when `glam::tables` is linked), except on x86-64 without AVX2 and FMA |
| **kernel** (2.0) | a guess from a small table, then a step or two of an iteration written without branches | what the tables leave open; the C++ headers alone |
| **safeguarded solver** | an iteration kept in a bracket | what the kernel leaves open; processors without fused multiply-add |

## 2. Speed

Nanoseconds per call. "− tables" is the solver of 2.0; every further column takes one more part from *that* build, and its percentage is against it.
For M ≥ 1 a call returns one solution.

<!-- table ablation-speed -->
| set | **as shipped** | − tables | − guess table | − exact cross product | − kernel | batch, **as shipped** | batch, − tables | batch, − vector registers |
|---|---|---|---|---|---|---|---|---|
| main | 60 | 90 | 172 (+90%) | 90 (-1%) | 138 (+54%) | 25 | 36 | 82 (+125%) |
| hyperbolic | 59 | 88 | 141 (+60%) | 88 (0%) | 153 (+74%) | 24 | 38 | 80 (+108%) |
| nearpara | 55 | 92 | 142 (+54%) | 96 (+4%) | 122 (+32%) | 20 | 40 | 83 (+109%) |
| longtof | 54 | 78 | 519 (+566%) | 78 (0%) | 125 (+61%) | 19 | 35 | 69 (+99%) |
| near180 | 53 | 88 | 165 (+88%) | 87 (-1%) | 140 (+59%) | 19 | 36 | 79 (+119%) |
| near0 | 54 | 86 | 172 (+100%) | 86 (0%) | 129 (+49%) | 20 | 35 | 78 (+123%) |
| near360 | 59 | 85 | 165 (+94%) | 85 (-1%) | 125 (+47%) | 25 | 36 | 77 (+113%) |
| nearsame | 59 | 110 | 185 (+68%) | 109 (-1%) | 155 (+41%) | 25 | 60 | 100 (+67%) |
| mrev1 | 90 | 182 | — | 182 (0%) | 319 (+75%) | 25 | 66 | 166 (+153%) |
| mrev100 | 90 | 168 | — | 168 (0%) | 267 (+59%) | 25 | 69 | 153 (+122%) |
| mrev100000 | 90 | 168 | — | 168 (0%) | 266 (+58%) | 25 | 68 | 152 (+123%) |
<!-- end -->

- **The tables** make a single call 1.4–2.0 times faster, and a batch 1.4–2.8 times.
- **The guess table** matters most without them: 1.5–2 times on ordinary problems, more than 6 times on very long flights.
- **The kernel** saves 24–43% of the time of the safeguarded solver.
- **Vector registers** make batches about twice as fast (two problems per register on this processor).
- **The exact cross product costs nothing measurable.** It is there for accuracy (§3).

## 3. Accuracy

Largest relative velocity error; in brackets the errors above 1e-8 / of these, not explained by rounding of the inputs. Columns as in §2.

<!-- table ablation-accuracy -->
| set | as shipped | − tables | − guess table | − exact cross product | − double-double | − kernel |
|---|---|---|---|---|---|---|
| main | 7.0e-15 | 1.0e-14 | 6.8e-15 | 1.0e-14 | 1.0e-14 | 1.0e-14 |
| hyperbolic | 1.1e-15 | 2.3e-15 | 1.3e-15 | 2.3e-15 | 2.3e-15 | 1.3e-15 |
| near180 | 9.9e-16 | 1.4e-15 | 1.6e-15 | 2.8e-12 | 1.4e-15 | 1.2e-15 |
| near0 | 1.8e-13 | 6.5e-14 | 4.1e-14 | 4.2e-13 | 6.5e-14 | 2.5e-14 |
| nearsame | 2.4e-13 | 2.4e-13 | 3.3e-13 | 2.9e-09 | 2.4e-13 | 2.7e-13 |
| x_sigma_tiny | 1.8e-13 | 1.8e-13 | 2.1e-13 | 4.0e-05 (821 / 0) | 1.8e-13 | 7.7e-14 |
| near_singular_zero | 1.7e-13 | 1.7e-13 | 9.6e-12 | 7.2e-05 (42,714 / 0) | 1.7e-13 | 1.7e-13 |
| near_singular_mrev | 1.8e-11 | 1.8e-11 | 1.8e-11 | 7.7e-05 (16,087 / 0) | 1.8e-11 | 1.8e-11 |
| mrev_nearmin10 | 4.0e-12 | 4.0e-12 | 4.0e-12 | 4.0e-12 | 8.3e-08 (10 / 0) | 3.4e-12 |
| x_mrev_tight | 9.5e-16 | 9.5e-16 | 9.5e-16 | 9.5e-16 | no answer for some (464 / 36) | 9.5e-16 |
<!-- end -->

- **The exact cross product** is what makes nearly singular geometry accurate. Without it, 42,714 of 163,849 near-singular answers without revolutions have errors above 1e-8,
  and the largest error near 180° is 2,000 times larger. Rounding of the inputs could explain every one of these errors, so other solvers are not wrong to have them; g-lam avoids them.
- **Double-double arithmetic next to the minimum time** decides whether a solution exists. On x_mrev_tight, 554 of those decisions are wrong without it.
- **The tables and the guess table are for speed.** Taking them away does not cause a single failure. Without the guess table the largest error
  grows on extreme problems, but stays below 1e-11.
- **The kernel costs no accuracy** against the slower safeguarded solver, and brings none.

## 4. Inside the safeguarded solver

The parts below are older. They are studied in the build without tables and kernel, where this solver answers everything.

| id | part | replaced by |
|---|---|---|
| **S1** | time of flight from T = ηK + G ([tof_formulation.md](tof_formulation.md)) | Izzo's T(x), which switches between Lancaster's, Lagrange's and Battin's forms |
| **S2** | starting guesses from tables | Izzo's analytic ones |
| **S3** | geometry and velocities without cancelling subtractions | the textbook formulas |
| **S4** | a first step without loop bookkeeping | the general loop for every problem |
| **R1** | a bracket around the root | plain steps, wherever they land |
| **R2** | a stopping test scaled by the distance to the ends of the branch, with a tight tolerance at the edges | \|Δx\| < 1e-4 everywhere |
| **R4** | T_min(M) > Mπ in `solve_all` ([tmin_bound.md](tmin_bound.md)) | trying every M |

Nanoseconds per call without the part (change):

<!-- table ablation-safe-speed -->
| set | safeguarded solver | S1 time formula | S2 guess tables | S3 geometry | S4 fast path | R1 bracket | R2 stopping test |
|---|---|---|---|---|---|---|---|
| main | 138 | 130 (-6%) | 243 (+75%) | 127 (-9%) | 147 (+6%) | 139 (0%) | 135 (-3%) |
| hyperbolic | 153 | 146 (-5%) | 193 (+26%) | 144 (-6%) | 150 (-2%) | 159 (+4%) | 178 (+17%) |
| nearpara | 122 | 170 (+40%) | 161 (+32%) | 118 (-3%) | 128 (+5%) | 130 (+7%) | 107 (-12%) |
| longtof | 125 | 123 (-2%) | 392 (+213%) | 116 (-7%) | 132 (+5%) | 126 (+1%) | 107 (-14%) |
| near180 | 140 | 129 (-8%) | 241 (+72%) | 130 (-7%) | 150 (+7%) | 141 (+1%) | 129 (-8%) |
| near0 | 129 | 126 (-2%) | 237 (+84%) | 122 (-5%) | 135 (+5%) | 129 (0%) | 136 (+5%) |
| near360 | 125 | 119 (-5%) | 224 (+79%) | 118 (-5%) | 133 (+6%) | 125 (0%) | 132 (+6%) |
| nearsame | 155 | 787 (+408%) | 230 (+49%) | 146 (-5%) | 165 (+7%) | 153 (-1%) | 128 (-17%) |
| mrev1 | 319 | 323 (+1%) | 832 (+161%) | 308 (-3%) | 307 (-4%) | 319 (0%) | 294 (-8%) |
| mrev100 | 267 | 263 (-1%) | 748 (+180%) | 258 (-4%) | 270 (+1%) | 268 (0%) | 266 (-1%) |
| mrev100000 | 266 | 262 (-1%) | 513 (+93%) | 257 (-3%) | 268 (+1%) | 267 (0%) | 265 (0%) |
<!-- end -->

Accuracy without the part, as in §3:

<!-- table ablation-safe-accuracy -->
| set | safeguarded solver | S1 time formula | S2 guess tables | S3 geometry | R2 stopping test |
|---|---|---|---|---|---|
| main | 1.0e-14 | 4.9e-13 | 8.1e-15 | 3.6e-13 | 1.0e-14 |
| hyperbolic | 1.3e-15 | 1.1e-13 | 1.3e-15 | 4.2e-13 | 1.3e-15 |
| nearpara | 2.8e-15 | 8.8e-13 | 2.2e-15 | 3.6e-13 | 1.3e-12 |
| near180 | 1.2e-15 | 4.3e-14 | 1.4e-15 | 1.3e-10 | 1.2e-15 |
| near0 | 2.5e-14 | 2.6e-11 | 4.9e-14 | 4.1e-10 | 2.5e-14 |
| nearsame | 2.7e-13 | no answer for some (957 / 951) | 2.7e-13 | 1.9e-08 (19 / 17) | 2.7e-13 |
| x_ultrafast | 1.1e-15 | 8.6e-01 (29 / 29) | 1.1e-15 | 3.6e-13 | 1.1e-15 |
| x_ratio | 2.9e-14 | 4.7e-14 | 2.7e-14 | 2.8e-08 (2 / 2) | 2.9e-14 |
| near_singular_zero | 1.7e-13 | no answer for some (53,483 / 33,743) | 9.6e-12 | no answer for some (44,355 / 2,256) | 9.7e-12 |
| mrev1 | 2.1e-14 | 1.5e-14 | 3.8e-14 | 3.5e-12 | 2.1e-14 |
| mrev_far1 | 8.0e-16 | 8.0e-16 | 8.0e-16 | 4.4e-14 | 4.6e-12 |
| mrev_nearsame1 | 9.5e-13 | no answer for some (86 / 86) | 1.8e-12 | 1.7e-08 (9 / 9) | 3.7e-12 |
<!-- end -->

- **S2, the guess tables, is where this solver's speed comes from.** S4 and R1 are within a few per cent, close to noise. S1 and S3 cost up to 9% on ordinary problems and are there for accuracy;
  with nearly coincident endpoints S1 is also 5 times faster, because the other formula makes the iteration wander.
- **S1 is the most important part for robustness.** With Izzo's formula instead, 957 of 5,000 problems with nearly coincident endpoints and 53,483 near-singular ones fail or lose
  accuracy. g-lam's stopping test was tuned for the accurate formula, so this is not a measurement of Izzo's own solver, which is in [results_v2_1.md](results_v2_1.md).
- **S3** makes the largest error 10,000 to 100,000 times smaller near 0° and 180°, and removes failures at short chords.
- **R2** gives a factor of 5,000 to 6,000 on multi-revolution solutions close to x = ±1, and about 60 on near-singular problems.
- **R1, the bracket, changes nothing on any of these sets.** It is insurance: it contained the damage of two defects found during development ([failure_analysis.md](failure_analysis.md) §3, A).

**R4** makes the cost of `solve_all` independent of the number of revolutions asked for, with identical results:

<!-- table ablation-all -->
| ns per call of `solve_all` | up to 10 revolutions | 100 | 1,000 |
|---|---|---|---|
| as shipped | 565 | 605 | 569 |
| safeguarded solver only | 774 | 902 | 907 |
| the same, without the bound (R4) | 1,458 | 9,589 | 87,254 |
<!-- end -->

## 5. Summary

| claim | evidence |
|---|---|
| Reading the answer from the tables is the largest gain in speed for single calls | §2 |
| Batches gain from vector registers on top of it | §2 |
| The accuracy comes from the time-of-flight formula, the geometry without cancellation and the exact cross product | §3, §4 |
| Correct existence decisions at the minimum time come from double-double arithmetic | §3 |
| No part that is there for speed is needed for a correct answer | §3 |
| The bracket is not needed on any measured set | §4 |

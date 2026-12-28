# What changed in g-lam 2.0

Version 2.0 rebuilds the solver core. The interfaces are those of 1.0 plus an error estimate; code
written for 1.0 needs no change, unless it relied on input that is now refused ([CHANGELOG](../CHANGELOG.md)). Results agree with 1.0 within the error of 1.0, not bit for bit.

This page says what was changed, what each change gained, what was tried and rejected, whose ideas
were used, and what has not been checked. Raw results: [`results/v2/`](../results/v2).

## 1. Summary

| | 1.0 | 2.0 |
|---|---|---|
| zero-revolution solve, 8 timing sets, CPU cycles | 350–610 | **263–365** (17–40% fewer) |
| both multi-revolution solutions, cycles | 833–967 | **571–683** (29–31% fewer) |
| batch, one thread, zero revolutions, cycles per problem | 354–615 | **118–204** (2.8–3.3× the throughput) |
| batch, one thread, one multi-revolution branch | 870–1,003 | **223–233** (3.7–4.5×) |
| batch, zero revolutions, 1 / 4 / 8 threads, million solves per second | 8.6 / 32.0 / 34.9 | **27.7 / 102.9 / 122.6** |
| single calls on three x86-64 server processors | | **11–39% less time** (§3) |
| batch, one thread, on the same | | **3.0–6.2×** the throughput |
| errors above 1e-8 on the near-singular constructed problems (236,151 solutions) | 56,727 | **0** |
| largest error on the constructed sets (3.7 M solutions) | 4.8e-5 | **1.8e-11** |
| wrong decisions on whether a multi-revolution solution exists (mrev_tight, tof within 1e-14 of the minimum), problems | 276 | **0** |
| starting-guess table for zero revolutions | 69 KB | **49 KB** |
| error estimate for each answer | no | **yes** |

100 cycles take about 29 ns on the test machine (one Apple M2 performance core, about 3.5 GHz). The
errors above 1e-8 in 1.0 were all within 10κ, that is, no larger than what rounding the *inputs* can
cause (κ: [validation.md](validation.md) §1). 2.0 returns the exact answer for the given doubles more
closely; it does not make uncertain inputs certain.

![Largest error of g-lam 1.0 and 2.0 on each constructed family](figures/accuracy_v1_v2.png)

## 2. What was changed

**One straight-line kernel for single calls and batches** (`kernel.hpp`, `simd.hpp`). The solve is
written once as a template without branches that depend on the problem. It is compiled for one lane
(single calls), and for registers of 2 (ARM NEON) or 4 doubles (AVX2 with FMA). Any lane that
does not meet the acceptance test goes to the safeguarded solver of 1.0, which is still there. A
problem gives the same bits alone and in a batch, whatever the batch size or the number of threads.
The C library, and so the Python and MATLAB packages, picks AVX2 at run time. Without hardware
fused multiply-add, the 1.0 solver does all the work.

**A starting guess read from the exponent of T** (`guess.hpp`, `tools/tablegen/gen_table.py`). The
table has one row for each power of two of the dimensionless time of flight T. The row number is the
exponent field of the floating-point number, so no logarithm, cube root or division stands between T
and the guess. Compared with the same 2.0 kernel using the 1.0 table, it saves 13–17% of a
single solve, 38% with nearly coincident endpoints, and 6–20% (37%) of a batch solve.

**Less waiting.** Much of a solve is a chain in which each operation needs the previous result. We
restructured the last step so that more of it can run in parallel: the velocity terms are
computed at the last iterate and carried over the final correction by a short Taylor series, and
the correction itself is an inverse Taylor series built from quantities known before the time of
flight is finished.

**No unpredictable jumps.** Which formula applies depends on the signs of λ and x, which is a coin flip for the processor's
branch predictor. The kernel computes both and selects. GCC, and Clang on x86-64, turned these selections back into jumps, so
they are now written as bitwise selects, and the square root no longer goes through the C library's error handling. The results are
the same bit for bit. On the M2 with GCC this saves up to 24% of a solve (median of 54 sets: 14%); without it, 2.0 was *slower* than 1.0 on two
sets there. On x86-64 it saves 4–20% with Clang; with GCC between −10% and +10%, depending on set and compiler version.

**Both multi-revolution solutions at once.** They share the geometry and the minimum, so they are
solved in the two lanes of one register.

**Exact cross product.** r1 × r2 is computed with compensated products (about 1 unit in the last
place), which removes the largest error near transfer angles of 0° and 180°.

**A shorter formula for ηK**, one of the two parts of the time of flight
([solver_design.md](solver_design.md) §4b). It has no subtraction that loses digits.

**Double-double arithmetic next to the minimum time** (`nearmin.hpp`). Within 1e-6 (relative) of the
minimum time of flight for M revolutions, geometry and T(x) are evaluated with about 32 digits,
because the two solutions merge there and ordinary double precision keeps only about half the digits.

**An error estimate** (`error_estimate`, `glam_error_estimate`, `geelam.error_estimate`): §5.

## 3. Speed against other solvers

CPU cycles per solve, one problem per call, same harness and compiler flags
([`results/v2/timing.txt`](../results/v2/timing.txt)):

| set | g-lam 2.0 | g-lam 1.0 | ivLam1 | Izzo | ivLam2 | EXCALI | ConfluentContour | Fastlambert | Gooding |
|---|---|---|---|---|---|---|---|---|---|
| main | **304** | 378 | 403–420 | 497 | 588 | 666 | 665 | 645 | 997 |
| hyperbolic | **296** | 330 | 427–443 | 337 | 583 | 707 | 662 | 630 | 845 |
| longtof | **264** | 324 | 265–268 (declines 65%) | 580 | 654 | 593 | 557 | 686 | 957 |
| nearpara | **291** | 363 | 324 | 523 | 558 | 605 | 502 | 564 | 1,116 |
| near0 | **289** | 377 | 359 | 499 | 600 | 687 | 665 | 605 | 970 |
| near180 | **296** | 381 | 366–371 | 469 | 597 | 660 | 679 | 653 | 912 |
| near360 | **286** | 345 | 348–354 | 504 | 571 | 629 | 623 | 641 | 968 |
| nearsame | **366** | 585 | 185 (declines 69%) | 585 (8% fail) | 325 (declines 69%) | 677 | 1,631 | 778 | 870 |
| both solutions, M = 1 | **683** | 967 | — | 1,288 | 1,341 | 1,275 | 1,256 | — | 2,273 |
| both solutions, M = 20 | **576** | 838 | — | 1,235 | 1,302 | 1,395 | 1,703 | — | 2,213 |
| both solutions, M = 1000 | **571** | 833 | — | 1,234 | 1,296 | 1,389 | 1,701 | — | 5,125 |

Two runs agree within 1% for every solver except ivLam1 (4%; both values shown). On nearsame, ivLam1
and ivLam2 are faster only because they decline most of the problems. On longtof, ivLam1 is level
with g-lam.

**Wall-clock campaign.** Every solver, 14 benchmark sets and 40 slices of mission scenarios, Clang and GCC:
[results_v2.md](results_v2.md) §1–2. With Clang, g-lam 2.0 is the fastest on 53 of the 54 sets, 11–38% faster than 1.0. The
exception is nearsame, as above. (Exact v22 returns in 13 ns on the hyperbolic set, but solves none of it; it is not counted.) With GCC it is also the fastest on 53 of 54 (same exception),
6–41% faster than 1.0. The first GCC run of the campaign, before the change described in §2 ("No unpredictable jumps"), had shown 2.0 up to
14% *slower* than 1.0 on two sets. All GCC timings were then repeated. Between the two runs the other solvers' times differ by at most 5%,
except ivLam1 (up to 19%), so small differences to ivLam1 mean little.

**x86-64.** Measured only against g-lam 1.0, not against other solvers, and on virtual machines of GitHub Actions, which are shared, so
these are indications ([`x86_speed.txt`](../results/v2/x86_speed.txt); `validation/v2/versions/run.sh`). Nanoseconds per typical
problem, 1.0 → 2.0:

| processor, compilers | single, GCC | single, Clang | batch, GCC | batch, Clang |
|---|---|---|---|---|
| AMD EPYC 7763, GCC 13 / Clang 18 | 205 → **159** | 212 → **141** | 214 → **49** | 214 → **45** |
| Intel Xeon 8573C, GCC 15 / Clang 21 | 188 → **145** | 197 → **143** | 197 → **55** | 198 → **52** |
| Intel Xeon 8370C, GCC 11 / Clang 14 | 195 → **136** | 194 → **132** | 196 → **56** | 195 → **49** |

**Batches.** The table compares single calls with single calls. g-lam's batch figures (§1) must not be
set against other solvers' single calls. What other solvers offer:
- **ivLam2** has batch routines. They are an OpenMP loop over the single solver, so on one thread
  their speed is the ivLam2 column above, about five times g-lam's batch time.
- **Fastlambert** has a vector batch mode for AVX-512 on Linux. It cannot run on the test machine, so
  there is **no comparison**. Its authors report 15.1–24.2 million solves per second (41–66 ns each)
  on a server processor; g-lam's 34–59 ns on an M2 is a different processor and different problems.
- **EXCALI** offers OpenMP batches, which were not timed here.
- The other solvers in the table have no batch mode that we know of.

## 4. Accuracy

Largest relative velocity error, 2.0 against 1.0 and against the best of seven other solvers (ivLam1,
ivLam2, Izzo, Gooding, EXCALI, ConfluentContour and Fastlambert; ivLam1 on zero-revolution sets only), from
[`results/v2/accuracy_all_solvers.txt`](../results/v2/accuracy_all_solvers.txt):

| set | 2.0 | 1.0 | best other |
|---|---|---|---|
| main | 1.0e-14 | 1.1e-14 | **4.0e-15** Fastlambert |
| hyperbolic | **2.3e-15** | 2.9e-15 | 3.8e-15 Fastlambert |
| longtof | **7.2e-16** | 1.8e-14 | 2.1e-15 Fastlambert |
| nearpara | **1.8e-15** | 1.8e-14 | 3.2e-15 Fastlambert |
| near0 | **6.5e-14** | 4.0e-13 | 2.8e-13 ivLam2 |
| near180 | **1.4e-15** | 1.2e-12 | 2.3e-15 Fastlambert |
| near360 | 8.3e-13 | **3.4e-13** | 7.5e-13 ConfluentContour |
| nearsame | **2.4e-13** | 1.6e-9 | 4.8e-9 EXCALI |
| mrev1 / 5 / 20 | **2.3e-14 / 1.0e-14 / 1.4e-14** | 6.0e-14 / 3.5e-14 / 2.8e-14 | 6.0e-14 / 3.8e-14 Gooding / 1.7e-13 ConfluentContour |
| mrev100 | 2.3e-13 | 4.8e-13 | **1.5e-13** Izzo |
| mrev1000 | 5.8e-14 | 3.8e-14 | **1.5e-14** EXCALI |
| constructed: zero (1 M) | 8.4e-14 | 5.0e-14 | **2.2e-14** Fastlambert |
| constructed: hyperbolic | **1.4e-15** | 3.0e-14 | 2.0e-14 Fastlambert |
| constructed: tof, zero-rev | **5.6e-15** | 7.3e-13 | 1.0e-14 Fastlambert |
| constructed: near-singular, zero-rev | **1.7e-13** | 4.8e-5 | 1.8e-5 Fastlambert |
| constructed: near-singular, multi-rev | **1.8e-11** | 4.3e-5 | 1.6e-4 EXCALI |
| constructed: mrev (2 M solutions) | **7.3e-13** | 7.3e-10 | 5.4e-10 Izzo |

- **All sets, all solvers** (57 sets with solutions, 17 other solvers: [results_v2.md](results_v2.md) §4). g-lam 2.0 has the smallest
  *median* error on 52 and the smallest *largest* error on 34. On the other 23 its largest error is at most 8.3e-13. It is **not the most accurate on every set**. On the mission scenarios
  others have a smaller largest error on 14 of 21, all of it at rounding level (g-lam: at most 3.5e-13). That page lists every such set.
- It is the only solver tested with no error above 1e-8 on any set.
- Under the fairer max(1e-8, 10κ) criterion, EXCALI is level with it on the 2.6 million constructed problems and on all but two
  stress sets. On those, EXCALI fails 46 of 308 near-parabolic problems with nearly coincident endpoints and 586 of 1,053 at the
  minimum time. The first set was collected around a defect of g-lam 1.0's development, the second is ill-posed by design.
- **On 16 of the 56 sets measured with both versions, the largest error is larger than in 1.0**: near360 (3.4e-13 → 8.3e-13), constructed
  zero (5.0e-14 → 8.4e-14), multi-revolution sets with M ≥ 1000 (at most 5.8e-14) and ten mission scenarios (at most
  3.5e-13), among others. No median error is larger. The new starting guess moved single worst cases both ways. Mean
  errors with the old and the new table agree within 8% on the eight zero-revolution sets compared.

Single and batch calls agree bit for bit on all 36 sets, on ARM, x86-64 with AVX2 and generic x86-64
([`results/v2/accuracy.txt`](../results/v2/accuracy.txt); `bash validation/v2/run.sh`).

## 5. The error estimate

```
estimate = 8 eps (1 + C),   C = max over v1, v2 of  sqrt( sum_ij (dv_j/dy_i |y_i|)^2 ) / |v|
```

with y = (r1, r2, tof) and the exact first derivatives. C is the condition number of the problem:
rounding inside the solver acts like a relative change of a few eps in the inputs.

- **Coverage.** The true error of `solve` was below the estimate for every one of the 1.4 million
  solutions checked on the 36 sets ([`results/v2/error_estimate.txt`](../results/v2/error_estimate.txt)),
  and on 3,000 flat, axis-aligned problems made for the purpose. The closest came to 0.67 of it
  (0.64 in the targeted search, §8).
- **Two gaps found and closed before the release.** Both came from a later search for defects
  ([failure_analysis.md](failure_analysis.md) §5):
  - *Velocities returned by `sensitivities`* near 0° and 180° with radii of very different size could be far above the
    estimate. They now come from the same formulas as those of `solve`. On 3,240 problems at radius ratios up to 1e18 the
    largest is 0.30 of the estimate ([`sens_extreme.txt`](../results/v2/sens_extreme.txt)).
  - *The safeguarded solver*, which takes over for extreme units, for what the kernel leaves open and in builds without
    hardware FMA, was above the estimate on 4,333 of 5.3 million answers for nearly coincident endpoints, by up to 40×
    (largest error 1.7e-9). Now none is, with or without FMA; the largest is 0.56 of it
    ([`backup_solver.txt`](../results/v2/backup_solver.txt)). The fix costs builds without FMA 1–6% of a single solve.
- **Tightness.** The median error is about 1/20 of the estimate.
- **How the factor was chosen.** 4 missed 11 solutions of the first 16 sets, by up to 1.3×. It was
  doubled, and then also checked on the other 20 sets. It is an **estimate, not a proven bound**.
- **What it does not say.** Nothing about errors already in r1, r2, tof or mu. To propagate those, use
  the derivatives themselves.
- **Cost.** It needs the first derivatives: 981 cycles instead of 296, plus 71 for the estimate. The derivative code was not
  made faster in 2.0: solve + first derivatives takes 263 ns (258 in 1.0; ivLam2 288), with second derivatives 862 (854; ivLam2 1,339).
- **Not available** (NaN) for antipodal endpoints with a plane normal, where the derivatives do not exist.

## 6. Tried and rejected

**Warm starts on a departure × arrival grid (porkchop plots).** The starting x of each problem was
extrapolated from the four previous departure dates
([`results/v2/grid_warm_start.txt`](../results/v2/grid_warm_start.txt)):

| grid step | change in batch time |
|---|---|
| 1 day | −20% |
| 2 days | −17% |
| 5 days | −8% |
| 10 days | +6% |

A starting guess that cost nothing would save 19%, so this is close to all there is. It pays only on
fine grids, and an answer's last digits would depend on its neighbours, which breaks the guarantee
that batches and single calls agree. Computing each radius once per row and column saved nothing. For
grids, use the ordinary batch call.

**A finer starting-guess table** (tolerance 3e-5 instead of 7.5e-5) did not lower the worst errors.

## 7. Whose ideas

- **Variables, derivative recursions, the general approach:** Lancaster & Blanchard (1969), Izzo (2015).
  Several cancellation-free forms: Gooding (1990).
- **Exact cross product:** the difference of products with fused multiply-add is W. Kahan's method. The
  idea of using it for r1 × r2 in a Lambert solver came from
  [Fastlambert](https://github.com/lundeen06/fastlambert) (Lundeen Cahilly, MIT licence). The
  implementation here is our own.
- **The short formula for ηK** was sent to us by an outside contributor who is not named here.
- **Double-double arithmetic:** Dekker (1971), Knuth.
- **Tabulated starting guesses for Lambert's problem** are not new: Russell (2019, 2022) and EXCALI use
  them, and so did g-lam 1.0. Indexing a table by the exponent bits of a floating-point number is an old
  technique in mathematical libraries. A short literature search (December 2026) did not find it used
  for a Lambert solver; that is not evidence that nobody has, and we do not claim it as new.
- **Doing independent work in parallel, vector registers, inverse Taylor series, condition numbers** are
  textbook techniques.

## 8. What else was checked

- **Targeted search for defects** (`validation/hunt.py`, extended to the switch points of the new core,
  existence at the minimum time, single against batch, and the error estimate). It found two defects, one of them a wrong
  answer reported as solved; both were fixed and are in the unit tests
  ([failure_analysis.md](failure_analysis.md) §5). On the final code, with new random problems: 336,784 problems (212,464 with the
  library as shipped, 124,320 with a build that uses only the safeguarded solver), no failure, no difference between single
  and batch calls, no error above its estimate (largest 0.64 of it), largest error 15 κ (101 κ in the same search on 1.0).
  50 digits were not enough for the reference on some extremely short flights; those were graded again with 150 or more
  ([summary](../results/hunt/hunt_summary_v2_final_20261228.txt)). An earlier run on 331,174 other problems, before the last
  fixes, was also clean ([summary](../results/hunt/hunt_summary_v2_20261228.txt)).
- **A limit found by that search:** `sensitivities` returns `not_converged` for times of flight above about 1e24 or below
  about 1e-76 of the problem's time scale, as in 1.0 ([limitations.md](limitations.md)).
- **Derivatives** against 60-digit differences, 55,000 solutions ([`sensitivities.txt`](../results/v2/sensitivities.txt)): no failure;
  the largest error of a multi-revolution Jacobian fell from 1.9e-7 to 1.7e-10, and on near-singular problems the median fell from
  1.1e-11 to 5.2e-16 and the largest from 6.0e-5 to 4.2e-11.
- **Derivatives near 0° and 180° and at short chords**, 3,240 problems against 160-digit differences
  ([`sens_extreme.txt`](../results/v2/sens_extreme.txt)): Jacobian errors at most 1.3e-12 in every block, at radius ratios from 1 to 1e18.
  In 1.0 they grow with the ratio: median 1e-10 at 1e4 near 0°, meaningless from about 1e12.
- **Error against the conditioning floor**, 3,735,725 solutions ([`kappa_ratio.txt`](../results/v2/kappa_ratio.txt)):
  median 0.99 κ (1.06 in 1.0), 99.9% below 5.1 κ, largest 69 κ, on an extreme time of flight with an error below 1e-14.
- **Platforms.** The unit tests pass with GCC and Clang on Linux, MSVC on Windows and Apple Clang on ARM macOS, under the
  address, undefined-behaviour and thread sanitizers, and through Python 3.9 to 3.13 and Octave.

## 9. Not checked

- **Speed against other solvers on anything but one Apple M2.** On x86-64 only g-lam 1.0 and 2.0 were compared, on shared cloud
  machines (§3). No timing with MSVC. The 8-lane AVX-512 code is off by default (`GLAM_ENABLE_AVX512`) and has never been run.
- **The 2.6 million problems on Windows** were run with 1.0 only. The ablation study and the survey of Python solvers
  were not repeated either ([code_versions.md](code_versions.md)).
- **Independent validation.** Still none.

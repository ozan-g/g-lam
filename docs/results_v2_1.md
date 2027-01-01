# g-lam 2.1 next to other solvers

Written by `tools/report_v21.py` from [`results/v21/`](../results/v21) and, for the accuracy of solvers whose code has not changed,
[`results/v2/`](../results/v2). Measured on 29 December 2026.

## How to read this page

- **One computer.** One performance core of an Apple M2, otherwise idle. The order may be different on other processors. A similar run on an AMD Ryzen 5 5500: [results_ryzen.md](results_ryzen.md). No Intel processor was timed.
- **What g-lam 2.1 is here:** the C library, called one problem at a time through its public functions (Python uses the same library). The column
  "C++ headers" is the headers without the tables, that is, the slower 2.0 solver.
- **Everyone is timed the same way:** in one program, on the same problems, in shuffled order, at `-O3 -mcpu=native` (Clang 21; Fortran by gfortran 16.2).
  In earlier runs, where the linker puts code moved one solver's time by up to 28%, so three programs were built with different layouts, one of them with exactly
  the authors' own flags for EXCALI, ConfluentContour and Fastlambert. Every solver, g-lam included, gets its best median of the three.
  The slowest solvers, which this cannot help enough to matter, were timed in one, and ivLam1 in a program of its own, in two layouts.
- **Newer version not measured.** EXCALI was changed on 30 December 2026 (8662799), after these measurements. Its authors report 16–23% less time per `excali_solve` call on an Apple M1 Pro, and it can now return first derivatives. We have not measured that version.
- **Versions.** EXCALI 5eea3af (22 December 2026), ConfluentContour 8b0194a, Fastlambert 0.2.0 (ffe5dfc), ivLam2 2.41 (2.50 gave the same accuracy and
  was no faster), ivLam1 1.06. The others are ports of published code, not the authors' own programs; which ones, and what was changed, is in
  [benchmark_fairness.md](benchmark_fairness.md).
- **Not tested:** Fastlambert's AVX-512 batch version, which is the one its author recommends and cannot run on this machine; ivLam built with Intel Fortran, which its author
  uses; the batch calls of EXCALI, ConfluentContour, ivLam and Fastlambert, which are faster per problem than their single calls. So nothing here
  compares batch speed.

## 1. Speed

Median nanoseconds per problem. † has failures on that set (§2); a solver that declines a problem returns quickly.

### Zero revolutions

| set | g-lam 2.1 | g-lam C++ headers | EXCALI | ConfluentContour | Fastlambert (portable) | Izzo | ivLam2 | ivLam1 | Gooding | Arora (toolkit) | McElreath | Vallado | Battin | Avanzini | Gauss |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| main | 59 | 89 | 130 | 195 | 189 | 146 | 172 | 115 | 292 | 223 | 814† | 514† | 1052† | 1380 | 55705† |
| hyperbolic | 59 | 87 | 121 | 194 | 185 | 99 | 170 | 126 | 247 | 680 | 2260† | 899† | 758† | 1463† | 37068† |
| nearpara | 52 | 86 | 106 | 147 | 165 | 153 | 163 | 96 | 326 | 285 | 2505† | 421† | 944† | 1864† | 50797† |
| longtof | 54 | 78 | 116 | 164 | 201 | 170† | 191 | 79† | 280 | 300 | 798 | 1243† | 1527† | 1164 | 16434† |
| near180 | 53 | 87 | 132 | 199 | 191 | 137 | 175 | 109 | 267 | 211† | 815† | 456† | 1109† | 1054 | 7920† |
| near0 | 54 | 85 | 129 | 195 | 177 | 147 | 176 | 106 | 285 | 220 | 834† | 609† | 871† | 3083† | 32486† |
| near360 | 58 | 84 | 119 | 183 | 188 | 148 | 167 | 104 | 283 | 235 | 926† | 522† | 1109† | 2743† | 65276† |
| nearsame | 59 | 107 | 146 | 478 | 227† | 172† | 95† | 56† | 254 | 722† | 3086† | 1206† | 1497† | 3053† | 32159† |
| earth_mars_zero | 52 | 77 | 109 | 166 | 172 | 135 | 157 | 88 | 261 | 172 | — | — | — | — | — |
| earth_mars_zero_shuf | 56 | 85 | 125 | 186 | 189 | 158 | 183 | 116 | 292 | 193 | — | — | — | — | — |

earth_mars_zero is an Earth–Mars porkchop grid in its natural order; `_shuf` is the same grid shuffled.

### Multiple revolutions: both solutions of one M

g-lam, Izzo, ivLam2, Gooding and McElreath return both solutions from one call. EXCALI and ConfluentContour return one per call, so they need two; g-lam 2.1
is therefore also shown with two calls, which is the like-for-like comparison with them, and the one that counts if only one solution is needed.

| set | g-lam 2.1 | g-lam 2.1, two calls | g-lam C++ headers | EXCALI | ConfluentContour | Izzo | ivLam2 | Gooding | McElreath |
|---|---|---|---|---|---|---|---|---|---|
| mrev1 | 85 | 186 | 202 | 319 | 369 | 379 | 393 | 664 | 2093 |
| mrev5 | 86 | 188 | 172 | 318 | 500 | 366 | 383 | 651 | 2071 |
| mrev20 | 86 | 188 | 171 | 318 | 501 | 363 | 382 | 646 | 2073 |
| mrev100 | 86 | 188 | 170 | 317 | 501 | 363 | 381 | 706† | 2084† |
| mrev1000 | 86 | 188 | 168 | 317 | 500 | 362 | 380 | 1488† | 2058 |
| mrev100000 | 86 | 188 | 168 | 313 | 499 | 361 | 407 | 86898† | 2050 |

## 2. Failures

Errors above 1e-8 or no answer / of these, not explained by the conditioning of the problem (above 10 κ, [limitations.md](limitations.md) §2). Solvers without
multiple revolutions were given only the zero-revolution problems.

| solver | 2.6 M constructed problems | attempted | stress sets with a failure beyond the floor | mission sets with one |
|---|---|---|---|---|
| g-lam 2.1 | 0 / 0 | 2,600,000 | 0 of 29 | 0 of 21 |
| EXCALI | 61,206 / 0 | 2,600,000 | 3 of 29 | 0 of 21 |
| ConfluentContour | 67,549 / 9,629 | 2,600,000 | 7 of 29 | 0 of 21 |
| Fastlambert (portable) | 1,538 / 0 | 1,464,275 | 3 of 13 | 0 of 13 |
| Izzo | 160,081 / 103,154 | 2,600,000 | 10 of 29 | 0 of 21 |
| ivLam2 | 146,230 / 130,693 | 2,600,000 | 10 of 29 | 2 of 21 |
| ivLam1 | 238,535 / 227,391 | 1,464,275 | 6 of 13 | 1 of 13 |
| Gooding | 513,472 / 460,810 | 2,600,000 | 8 of 29 | 0 of 21 |
| Arora (toolkit) | 189,780 / 189,780 | 1,464,275 | 6 of 13 | 0 of 13 |
| McElreath | 313,953 / 303,209 | 2,600,000 | 21 of 29 | 12 of 21 |
| Vallado | 465,873 / 460,882 | 1,464,275 | 13 of 13 | 12 of 13 |
| Battin | 185,602 / 181,075 | 1,464,275 | 13 of 13 | 8 of 13 |
| Avanzini | 87,692 / 42,541 | 1,464,275 | 10 of 13 | 8 of 13 |
| Gauss | 1,282,442 / 1,282,442 | 1,464,275 | 13 of 13 | 12 of 13 |

Many stress problems are far from anything a mission needs, and several of these methods were not designed for them. McElreath, Avanzini and Gauss were
tested through ports of lamberthub's versions, so their counts may not represent the authors' own code ([benchmark_fairness.md](benchmark_fairness.md) §3);
why each solver fails where it does: [failure_analysis.md](failure_analysis.md).

**EXCALI** has failures on 3 stress sets: hunt_nearpar, x_mrev_tight, x_ultrafast.
- x_mrev_tight is ill-posed by design: the flight time is within rounding of the minimum.
- hunt_nearpar was collected by searching for weak points of g-lam, near the parabola and with endpoints as close as 1e-15 rad.
- On x_ultrafast, 697 of 3,000 answers are off by up to 4e-04, with a success status. They are
  extremely fast arcs (flight times of 6e-10 to 5e-5 √(r³/μ)) longer than 180°. They appear with every compiler setting tried, down to no optimisation. EXCALI's version of
  27 November (6e51944) had none on this set.

## 3. Where another solver is better

**Speed.** Faster than g-lam 2.1: ivLam1 on nearsame (56 against 59 ns, leaving 69% of the problems unsolved or wrong).

**Accuracy.** g-lam 2.1 has the smallest largest error on 46 of 57 sets and the smallest median error on 42. The others, all at rounding level:

| set | g-lam 2.1 | best | solver |
|---|---|---|---|
| main (largest) | 7.0e-15 | 4.0e-15 | Fastlambert (portable) |
| mrev100 (largest) | 6.5e-13 | 1.5e-13 | Izzo |
| near0 (largest) | 1.8e-13 | 6.8e-14 | EXCALI |
| x_mrev_hugeM (largest) | 8.2e-14 | 7.5e-14 | EXCALI |
| x_ratio (largest) | 2.6e-14 | 1.4e-14 | Fastlambert (portable) |
| earth_comet_zero (largest) | 1.5e-14 | 6.3e-15 | Fastlambert (portable) |
| earth_jupiter_zero (largest) | 1.5e-14 | 6.9e-15 | Gooding |
| earth_mars_zero (largest) | 9.8e-15 | 5.6e-15 | ConfluentContour |
| leo_debris_mrev (largest) | 4.1e-14 | 3.6e-14 | ConfluentContour |
| oumuamua_mrev (largest) | 6.0e-14 | 5.9e-14 | Izzo |
| saturn_moons_zero (largest) | 3.0e-15 | 2.8e-15 | Gooding |
| constructed hyperbolic (median) | 2.89e-16 | 1.72e-16 | ivLam1 |
| hyperbolic (median) | 2.77e-16 | 2.39e-16 | ivLam1 |
| longtof (median) | 2.60e-16 | 2.03e-16 | EXCALI |
| main (median) | 2.76e-16 | 2.56e-16 | EXCALI |
| mrev_far1 (median) | 2.79e-16 | 2.72e-16 | EXCALI |
| mrev_far10 (median) | 2.83e-16 | 2.75e-16 | EXCALI |
| near0 (median) | 3.10e-16 | 2.16e-16 | ivLam1 |
| near360 (median) | 3.21e-16 | 2.47e-16 | EXCALI |
| x_mrev_edge (median) | 2.83e-16 | 2.72e-16 | EXCALI |
| earth_neo_zero (median) | 2.69e-16 | 2.59e-16 | Gooding |
| geo_reloc_mrev (median) | 3.70e-16 | 3.64e-16 | Izzo |
| geo_reloc_zero (median) | 2.59e-16 | 2.26e-16 | Gooding |
| leo_debris_zero (median) | 2.68e-16 | 2.36e-16 | EXCALI |
| oumuamua_mrev (median) | 3.66e-16 | 3.55e-16 | Izzo |
| saturn_moons_zero (median) | 2.72e-16 | 2.54e-16 | Gooding |

## 4. Error against the conditioning floor

Error divided by κ, the change of the exact answer when one input moves by one unit in the last place.

| family | solutions | median err/κ | p99 | p99.9 | max |
|---|---|---|---|---|---|
| zero | 1,000,000 | 1.03 | 3.5 | 5.1 | 23.0 |
| hyperbolic | 200,000 | 1.05 | 3.7 | 5.1 | 29.2 |
| tof_zero | 100,426 | 1.26 | 4.6 | 7.6 | 69.2 |
| near_singular_zero | 163,849 | 0.00 | 2.5 | 4.0 | 12.2 |
| mrev | 2,000,000 | 1.04 | 3.4 | 4.5 | 8.2 |
| tof_mrev | 199,148 | 1.03 | 3.3 | 4.5 | 10.1 |
| near_singular_mrev | 72,302 | 0.00 | 0.0 | 0.1 | 1.4 |
| **all** | 3,735,725 | 1.00 | 3.4 | 4.8 | 69.2 |

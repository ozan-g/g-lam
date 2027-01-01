# g-lam 2.2 next to other solvers on an AMD Ryzen

Written by `tools/report_ryzen.py` from [`results/ryzen5500/`](../results/ryzen5500/README.md): one run of the benchmark kit in [`windows/`](../windows/README.md) on 31 December 2026.
The comparison on an Apple M2, with more solvers and more explanation, is [results_v2_1.md](results_v2_1.md).

**In short:** on this computer too, g-lam is the fastest on all 14 timing sets among the solvers that solve at least 99% of the set, 2.0 to 4.2 times
faster than the next one (on the M2: 1.7 to 3.7 times). First derivatives are the exception: there ivLam2 is a little faster in the GCC build (§3).

## How to read this page

- **The computer.** An AMD Ryzen 5 5500 (6 cores, Zen 3) with Windows 10, at home, not a shared server. Timing ran on one processor. It is one AMD model; **no Intel processor has been measured.**
- **Two builds,** GCC 16.2 and Clang 23.1.5, both `-O3 -march=native`; the Fortran solvers by gfortran in both. Every solver, g-lam included, gets the better median of the two
  builds, each linked in two layouts (ivLam1: one).
- **Do not read the M2 and Ryzen columns as a comparison of the two chips:** compilers and program layouts differ.
- **Single calls only.** The batch functions of the other solvers, and Fastlambert's AVX-512 mode (which this processor does not have), were not timed.
- **Versions of the other solvers** as on the M2; EXCALI's is that of 22 December 2026 (5eea3af). EXCALI was changed on 30 December 2026 (8662799), after these measurements. Its authors report 16–23% less time per `excali_solve` call on an Apple M1 Pro, and it can now return first derivatives. We have not measured that version.
- **Another program** was busy on another core during the first half hour of the GCC timing. Every time is a median of 9 repetitions.
- † has failures on that set (§2). A solver that declines a problem returns quickly, so its time is then no measure.

## 1. Speed

Median nanoseconds per problem.

### Zero revolutions

| set | g-lam 2.2 | g-lam C++ headers | EXCALI | ConfluentContour | Fastlambert (portable) | Izzo | ivLam2 | ivLam1 | Gooding |
|---|---|---|---|---|---|---|---|---|---|
| main | 78 | 125 | 213 | 337 | 275 | 228 | 283 | 202 | 534 |
| hyperbolic | 76 | 123 | 241 | 380 | 276 | 218 | 324 | 237 | 508 |
| nearpara | 67 | 130 | 172 | 279 | 189 | 333 | 253 | 132 | 466 |
| longtof | 69 | 118 | 192 | 294 | 320 | 209† | 318 | 110† | 537 |
| near180 | 68 | 125 | 225 | 344 | 281 | 225 | 298 | 165 | 536 |
| near0 | 69 | 119 | 182 | 321 | 230 | 244 | 280 | 153 | 519 |
| near360 | 74 | 124 | 211 | 332 | 280 | 224 | 279 | 167 | 541 |
| nearsame | 73 | 159 | 252 | 896 | 341† | 274† | 144† | 75† | 526† |

### Multiple revolutions: both solutions of one M

EXCALI and ConfluentContour return one solution per call, so they need two calls; "two calls" is the like-for-like column for them, and there g-lam is 2.4 times faster than EXCALI.

| set | g-lam 2.2 | g-lam 2.2, two calls | g-lam C++ headers | EXCALI | ConfluentContour | Izzo | ivLam2 | Gooding |
|---|---|---|---|---|---|---|---|---|
| mrev1 | 109 | 190 | 263 | 461 | 593 | 619 | 470 | 1097 |
| mrev5 | 109 | 188 | 238 | 459 | 704 | 555 | 458 | 1073 |
| mrev20 | 109 | 188 | 236 | 459 | 704 | 548 | 455 | 1050 |
| mrev100 | 109 | 188 | 236 | 459 | 703 | 546 | 454 | 1088† |
| mrev1000 | 109 | 188 | 235 | 457 | 702 | 545 | 454 | 1859† |
| mrev100000 | 109 | 188 | 235 | 458 | 703 | 543 | 641 | 84491† |

### The two builds, and the lead over the next solver

| set | g-lam, GCC | g-lam, Clang | next best on the Ryzen | lead on the Ryzen | lead on the M2 |
|---|---|---|---|---|---|
| main | 78 | 86 | ivLam1 | 2.6× | 1.9× |
| hyperbolic | 76 | 85 | Izzo | 2.9× | 1.7× |
| nearpara | 67 | 78 | ivLam1 | 2.0× | 1.8× |
| longtof | 69 | 82 | EXCALI | 2.8× | 2.1× |
| near180 | 68 | 79 | ivLam1 | 2.4× | 2.1× |
| near0 | 69 | 80 | ivLam1 | 2.2× | 2.0× |
| near360 | 74 | 88 | ivLam1 | 2.3× | 1.8× |
| nearsame | 73 | 86 | EXCALI | 3.4× | 2.5× |
| mrev1 | 130 | 109 | EXCALI | 4.2× | 3.7× |
| mrev5 | 130 | 109 | ivLam2 | 4.2× | 3.7× |
| mrev20 | 130 | 109 | ivLam2 | 4.2× | 3.7× |
| mrev100 | 138 | 109 | ivLam2 | 4.2× | 3.7× |
| mrev1000 | 130 | 109 | ivLam2 | 4.2× | 3.7× |
| mrev100000 | 130 | 109 | EXCALI | 4.2× | 3.6× |

For multiple revolutions the lead is that of one call returning both solutions. Clang's build of g-lam is slower than GCC's without revolutions, and faster with them.

## 2. Failures

Errors above 1e-8, or no answer. The stress sets and the mission scenarios: 50 sets with 130,028 problems. The 2.6 million constructed problems were not
part of this run; they were checked on another Windows machine ([`results/windows_github/`](../results/windows_github/README.md)).

| | problems | GCC | Clang |
|---|---|---|---|
| **g-lam 2.2** | 130,028 | **0** | **0** |
| **g-lam C++ headers** | 130,028 | **0** | **0** |
| EXCALI | 130,028 | 2,166 | 2,166 |
| ConfluentContour | 130,028 | 3,262 | 3,262 |
| Izzo | 130,028 | 4,574 | 4,589 |
| Gooding | 130,028 | 7,599 | 7,597 |
| ivLam2 | 130,028 | 14,491 | 14,491 |
| Fastlambert (portable) | 91,000 | 9 | 9 |
| ivLam1 | 91,000 | 14,979 | 14,979 |

Many of the other solvers' failures lie in the stress sets, outside what they were made for. Fastlambert and ivLam1 were given only the problems without revolutions.

**Unit tests:** all 42 pass in the GCC build. In the Clang build of 2.2.0 two of 42 failed, both the same check; fixed in 2.2.1: see [limitations.md](limitations.md) §3, "Threads in one Clang kit for Windows".

## 3. Derivatives and batches

Nanoseconds per solve with derivatives, problems without revolutions:

| | first order, GCC | Clang | first and second order, GCC | Clang |
|---|---|---|---|---|
| g-lam | 430 | **362** | **1,406** | **1,381** |
| ivLam2 | **404** | 400 | 1,838 | 1,840 |

g-lam's batch function, million problems per second (no other solver's batch function was timed):

| threads | 1 | 2 | 4 | 8 | 12 |
|---|---|---|---|---|---|
| GCC | 35 | 68 | 112 | 121 | 121 |
| Clang | 39 | 73 | 98 | 107 | 113 |

## 4. Where g-lam is slower here

- **First derivatives, GCC build:** 430 ns against ivLam2's 404.
- **Outside the tables.** On the longest flights with revolutions a solve takes up to about 950 ns where EXCALI takes 222 (`table_cost_gcc.txt`; the M2 shows the same pattern, [generalisation.md](generalisation.md) §5).

# Results of g-lam 2.0

> **Older versions.** This page is about g-lam 2.0 and EXCALI as of 27 November 2026 (6e51944). EXCALI has been rewritten since and is up to a third
> faster: the current comparison is in [results_v2_1.md](results_v2_1.md).

Every table on this page is written by `tools/report_v2.py` from the raw files in [`results/v2/`](../results/v2) (2.0, December
2026) and `results/` (1.0, November 2026). What changed and why: [version_2.md](version_2.md). How the solvers were chosen, configured
and built: [benchmark_fairness.md](benchmark_fairness.md).

One Apple M2 performance core; Clang 21 or GCC 16.2, `-O3 -mcpu=native`; Fortran solvers by gfortran 16.2. Every solver runs in the
same harness, interleaved in random order. The 1.0 columns are from the 1.0 campaign, on the same machine, sets and harness.

## 1. Speed, one problem per call

Median ns per call. Multi-revolution: both solutions of one M. Bold: fastest in the row. **Read these with the failures in §4**: ivLam1
and ivLam2 decline 65–69% of the longtof and nearsame problems, which is quick.

### Clang

| set | g-lam 2.0 | g-lam 1.0 | change | Izzo | Gooding | ivLam2 | ivLam1 | McElreath | Arora (toolkit) | Avanzini | Vallado | Battin | Gauss | EXCALI | ConfluentContour | Fastlambert |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| main | **89** | 111 | −20% | 146 | 293 | 173 | 115 | 815 | 224 | 1383 | 514 | 1067 | 55699 | 197 | 197 | 190 |
| hyperbolic | **87** | 97 | −11% | 99 | 248 | 171 | 123 | 2266 | 679 | 1464 | 898 | 755 | 37124 | 208 | 194 | 185 |
| nearpara | **86** | 107 | −20% | 153 | 327 | 164 | 96 | 2511 | 283 | 1859 | 419 | 945 | 50869 | 177 | 148 | 167 |
| longtof | **78** | 95 | −18% | 169 | 281 | 192 | 80 | 800 | 300 | 1167 | 1243 | 1531 | 16465 | 174 | 164 | 202 |
| near180 | **87** | 111 | −22% | 138 | 269 | 176 | 109 | 817 | 209 | 1053 | 455 | 1101 | 7934 | 194 | 199 | 192 |
| near0 | **85** | 111 | −23% | 145 | 286 | 177 | 106 | 835 | 215 | 3042 | 601 | 860 | 32615 | 203 | 196 | 177 |
| near360 | **84** | 101 | −17% | 147 | 284 | 167 | 103 | 922 | 235 | 2746 | 522 | 1108 | 65242 | 185 | 184 | 188 |
| nearsame | 107 | 174 | −38% | 167 | 253 | 96 | **56** | 3084 | 724 | 3029 | 1191 | 1502 | 32124 | 198 | 482 | 228 |
| mrev1 | **202** | 287 | −30% | 379 | 666 | 393 | — | 2089 | — | — | — | — | — | 375 | 369 | — |
| mrev5 | **171** | 251 | −32% | 367 | 650 | 384 | — | 2062 | — | — | — | — | — | 369 | 500 | — |
| mrev20 | **171** | 248 | −31% | 365 | 647 | 382 | — | 2066 | — | — | — | — | — | 410 | 502 | — |
| mrev100 | **169** | 247 | −31% | 364 | 712 | 382 | — | 2078 | — | — | — | — | — | 409 | 501 | — |
| mrev1000 | **169** | 246 | −32% | 362 | 1486 | 380 | — | 2054 | — | — | — | — | — | 408 | 501 | — |
| mrev100000 | **169** | 246 | −32% | 357 | 86872 | 408 | — | 2048 | — | — | — | — | — | 412 | 501 | — |

EXCALI, ConfluentContour and Fastlambert were timed in the survey harness, about two hours or less apart from the others. Four
more solvers (Thorne, Der, Oldenhuis, Exact v22) are only in the raw files; none is faster than g-lam on a set it solves.

### GCC, every solver

Run after a last change of g-lam that affects only GCC and x86-64 builds ([version_2.md](version_2.md) §2, "No unpredictable jumps"). ivLam1's times vary by up to 19% between runs, all others by at most 5%.

| set | g-lam 2.0 | g-lam 1.0 | change | Izzo | Gooding | ivLam2 | ivLam1 | McElreath | Arora (toolkit) | Avanzini | Vallado | Battin | Gauss |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| main | **80** | 106 | −24% | 147 | 278 | 171 | 115 | 840 | 220 | 1410 | 549 | 1156 | 56333 |
| hyperbolic | **82** | 88 | −8% | 101 | 231 | 168 | 124 | 1796 | 666 | 1507 | 871 | 830 | 37422 |
| nearpara | **89** | 94 | −6% | 156 | 272 | 162 | 95 | 2490 | 281 | 1933 | 470 | 1031 | 51292 |
| longtof | **73** | 94 | −23% | 172 | 274 | 191 | 79 | 876 | 299 | 1205 | 1349 | 1641 | 16618 |
| near180 | **77** | 105 | −27% | 138 | 254 | 171 | 108 | 838 | 208 | 1087 | 492 | 1204 | 8003 |
| near0 | **83** | 105 | −21% | 147 | 271 | 174 | 105 | 873 | 217 | 3184 | 658 | 962 | 32911 |
| near360 | **76** | 95 | −21% | 149 | 267 | 168 | 102 | 979 | 233 | 2866 | 553 | 1217 | 65959 |
| nearsame | 102 | 171 | −41% | 171 | 244 | 95 | **57** | 3205 | 718 | 3173 | 1331 | 1595 | 32428 |
| mrev1 | **203** | 274 | −26% | 347 | 649 | 390 | — | 2358 | — | — | — | — | — |
| mrev5 | **175** | 239 | −27% | 332 | 637 | 384 | — | 2332 | — | — | — | — | — |
| mrev20 | **173** | 238 | −27% | 330 | 637 | 382 | — | 2335 | — | — | — | — | — |
| mrev100 | **172** | 237 | −27% | 331 | 702 | 381 | — | 2350 | — | — | — | — | — |
| mrev1000 | **172** | 236 | −27% | 329 | 1467 | 380 | — | 2316 | — | — | — | — | — |
| mrev100000 | **170** | 236 | −28% | 324 | 86820 | 399 | — | 2301 | — | — | — | — | — |

## 2. Speed on mission scenarios

Clang. `_shuf`: the same problems in random order. Scenarios: [scenarios.md](scenarios.md).

| set | g-lam 2.0 | g-lam 1.0 | change | Izzo | Gooding | ivLam2 | ivLam1 | Arora (toolkit) | McElreath |
|---|---|---|---|---|---|---|---|---|---|
| earth_mars_zero | **78** | 92 | −16% | 136 | 261 | 156 | 89 | 172 | 689 |
| earth_mars_zero_shuf | **85** | 106 | −20% | 155 | 286 | 182 | 117 | 191 | 722 |
| earth_venus_zero | **77** | 92 | −17% | 139 | 262 | 148 | 92 | 170 | 687 |
| earth_venus_zero_shuf | **83** | 104 | −20% | 161 | 286 | 174 | 117 | 183 | 705 |
| earth_jupiter_zero | **77** | 91 | −16% | 134 | 261 | 147 | 88 | 177 | 674 |
| earth_jupiter_zero_shuf | **84** | 103 | −19% | 155 | 284 | 169 | 112 | 192 | 699 |
| jupiter_moons_zero | **91** | 104 | −12% | 133 | 277 | 176 | 132 | 200 | 869 |
| jupiter_moons_zero_shuf | **89** | 105 | −15% | 132 | 277 | 178 | 128 | 201 | 855 |
| leo_debris_zero | **83** | 111 | −25% | 158 | 290 | 174 | 151 | 220 | 718 |
| leo_debris_zero_shuf | **82** | 111 | −26% | 158 | 293 | 176 | 172 | 218 | 731 |
| geo_iod_zero | **79** | 90 | −12% | 158 | 264 | 173 | 86 | 177 | 505 |
| geo_iod_zero_shuf | **77** | 90 | −15% | 157 | 259 | 170 | 85 | 177 | 505 |
| geo_reloc_zero | **77** | 107 | −28% | 160 | 277 | 166 | 109 | 201 | 643 |
| geo_reloc_zero_shuf | **76** | 108 | −30% | 162 | 280 | 165 | 120 | 202 | 648 |
| earth_neo_zero | **81** | 105 | −23% | 163 | 287 | 166 | 117 | 196 | 703 |
| earth_neo_zero_shuf | **81** | 106 | −23% | 164 | 290 | 167 | 122 | 195 | 706 |
| earth_comet_zero | **81** | 109 | −25% | 160 | 295 | 163 | 122 | 205 | 699 |
| earth_comet_zero_shuf | **81** | 109 | −25% | 160 | 289 | 163 | 125 | 211 | 703 |
| oumuamua_zero | **89** | 103 | −14% | 124 | 275 | 174 | 123 | 226 | 900 |
| oumuamua_zero_shuf | **90** | 103 | −13% | 123 | 281 | 175 | 129 | 226 | 902 |
| saturn_moons_zero | **80** | 110 | −27% | 162 | 288 | 160 | 126 | 198 | 711 |
| saturn_moons_zero_shuf | **80** | 110 | −27% | 166 | 293 | 161 | 129 | 197 | 711 |
| cislunar_zero | **85** | 104 | −18% | 146 | 284 | 173 | 104 | 219 | 710 |
| cislunar_zero_shuf | **86** | 104 | −18% | 151 | 284 | 173 | 103 | 222 | 714 |
| gto_geo_zero | **83** | 106 | −22% | 161 | 289 | 169 | 119 | 184 | 708 |
| gto_geo_zero_shuf | **83** | 106 | −21% | 162 | 291 | 170 | 121 | 188 | 708 |
| jupiter_moons_mrev | **166** | 224 | −26% | 304 | 523 | 276 | — | — | 1563 |
| jupiter_moons_mrev_shuf | **173** | 236 | −27% | 315 | 540 | 286 | — | — | 1611 |
| leo_debris_mrev | **179** | 250 | −29% | 357 | 657 | 370 | — | — | 2030 |
| leo_debris_mrev_shuf | **178** | 264 | −33% | 368 | 663 | 373 | — | — | 2060 |
| geo_reloc_mrev | **188** | 256 | −27% | 361 | 616 | 358 | — | — | 1917 |
| geo_reloc_mrev_shuf | **187** | 268 | −30% | 368 | 639 | 361 | — | — | 1933 |
| earth_neo_mrev | **180** | 236 | −23% | 318 | 547 | 298 | — | — | 1643 |
| earth_neo_mrev_shuf | **183** | 244 | −25% | 324 | 552 | 304 | — | — | 1645 |
| earth_comet_mrev | **171** | 229 | −25% | 322 | 568 | 306 | — | — | 1745 |
| earth_comet_mrev_shuf | **171** | 239 | −29% | 328 | 571 | 309 | — | — | 1758 |
| saturn_moons_mrev | **179** | 247 | −27% | 348 | 632 | 353 | — | — | 1896 |
| saturn_moons_mrev_shuf | **187** | 259 | −28% | 360 | 660 | 358 | — | — | 1954 |
| gto_geo_mrev | **173** | 215 | −20% | 299 | 510 | 264 | — | — | 1515 |
| gto_geo_mrev_shuf | **175** | 219 | −20% | 303 | 521 | 262 | — | — | 1550 |

## 3. Derivatives and batches

```
== sensitivities (bench_sens, main set: g-lam vs ivLam2)
g-lam vs ivLam2 derivatives on 4000 cases: max rel. difference 1st 4.5e-10, 2nd 6.9e-10
ns per call   plain solve   + 1st order   + 1st & 2nd order
g-lam              86.3         263.1               861.8
ivLam2                -         287.5              1339.1
== multi-thread throughput (bench_threads, main set)
threads   Msolves/s (zero-rev, 1000000 problems per call)
      1        27.7
      2        53.9
      4       102.9
      8       122.6
first-order sensitivities, 8 threads: 15.5 M/s
DONE Mon Dec 28 04:42:56 CET 2026
```

The same file for 1.0:

```
== sensitivities (bench_sens, main set: g-lam vs ivLam2)
g-lam vs ivLam2 derivatives on 4000 cases: max rel. difference 1st 4.5e-10, 2nd 6.9e-10
ns per call   plain solve   + 1st order   + 1st & 2nd order
g-lam             107.0         257.8               854.1
ivLam2                -         287.7              1337.0
== multi-thread throughput (bench_threads, main set)
threads   Msolves/s (zero-rev, 1000000 problems per call)
      1         8.6
      2        16.7
      4        32.0
      8        34.9
first-order sensitivities, 8 threads: 16.0 M/s
DONE Fri Nov 27 11:23:19 CET 2026
```

Accuracy of the derivatives against 60-digit differences:

```
sens_zero: 20000 solutions (error = max |entry error| / max |entry|, per solution)
  g-lam   J: median 6.3e-16 p99.9 7.4e-15 max 9.3e-14 | H: median 1.6e-15 p99.9 4.1e-13 max 1.4e-12 | failed 0
  ivLam2  J: median 8.8e-16 p99.9 1.8e-10 max 2.4e-07 | H: median 1.8e-15 p99.9 3.7e-10 max 6.3e-07 | failed 0
sens_mrev: 20000 solutions (error = max |entry error| / max |entry|, per solution)
  g-lam   J: median 7.1e-16 p99.9 1.4e-11 max 1.7e-10 | H: median 1.9e-15 p99.9 4.2e-11 max 5.1e-10 | failed 0
  ivLam2  J: median 8.3e-16 p99.9 9.3e-11 max 1.0e+00 | H: median 1.4e-15 p99.9 2.8e-10 max 1.0e+00 | failed 2
sens_near_singular: 5000 solutions (error = max |entry error| / max |entry|, per solution)
  g-lam   J: median 5.2e-16 p99.9 2.3e-12 max 4.2e-11 | H: median 2.7e-15 p99.9 2.3e-01 max 4.2e-01 | failed 0
  ivLam2  J: median 3.0e-10 p99.9 5.6e+00 max 1.3e+01 | H: median 5.6e-10 p99.9 5.5e+01 max 2.1e+02 | failed 3264
sens_hyperbolic: 5000 solutions (error = max |entry error| / max |entry|, per solution)
  g-lam   J: median 4.8e-16 p99.9 7.4e-15 max 1.3e-14 | H: median 7.0e-16 p99.9 2.7e-13 max 1.5e-12 | failed 0
  ivLam2  J: median 5.6e-13 p99.9 4.7e-07 max 4.3e-05 | H: median 4.2e-12 p99.9 8.5e-07 max 6.4e-05 | failed 191
sens_tof: 5000 solutions (error = max |entry error| / max |entry|, per solution)
  g-lam   J: median 6.7e-16 p99.9 7.4e-12 max 1.3e-10 | H: median 1.9e-15 p99.9 3.2e-11 max 3.7e-10 | failed 0
  ivLam2  J: median 1.2e-15 p99.9 1.4e-10 max 2.2e-09 | H: median 2.1e-15 p99.9 3.8e-10 max 6.6e-09 | failed 0
```

## 4. Accuracy

Each cell: largest relative velocity error (failures: error above 1e-8 or unsolved / of these, not explained by the conditioning of the
problem, above max(1e-8, 10 κ)). No number: some problems were unsolved, or errors above 100.

### Problems constructed from known orbits (2.6 million)

| set | n | g-lam 2.0 | g-lam 1.0 | Izzo | Gooding | ivLam2 | ivLam1 | McElreath | Arora (toolkit) | Avanzini | Vallado | Battin | Gauss | EXCALI | ConfluentContour | Fastlambert |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hyperbolic | 200000 | 1.4e-15 (0 / 0) | 3.0e-14 (0 / 0) | 1.0e-12 (0 / 0) | 1.5e-13 (0 / 0) | (7419 / 7419) | (548 / 548) | (2929 / 2929) | 9.5e+01 (8258 / 8258) | 2.5e-12 (0 / 0) | (167572 / 167572) | 2.0e+00 (37217 / 37217) | (200000 / 200000) | 8.8e-14 (0 / 0) | 2.6e-11 (0 / 0) | 2.0e-14 (0 / 0) |
| near_singular_zero | 163849 | 1.7e-13 (0 / 0) | 4.8e-05 (41167 / 0) | (68266 / 25301) | 2.5e-04 (47242 / 0) | (108673 / 97529) | (118079 / 106935) | (143022 / 134933) | (118272 / 118272) | (72014 / 26863) | (129039 / 124048) | (111854 / 107327) | (149464 / 149464) | 1.7e-04 (48020 / 0) | (49254 / 518) | 1.8e-05 (1538 / 0) |
| tof_zero | 100426 | 5.6e-15 (0 / 0) | 7.3e-13 (0 / 0) | (57318 / 57318) | 7.3e-13 (0 / 0) | 4.5e-11 (0 / 0) | (95686 / 95686) | (32615 / 32615) | (52757 / 52757) | (4965 / 4965) | (94668 / 94668) | (19461 / 19461) | (100426 / 100426) | 2.6e-12 (0 / 0) | 1.7e-12 (0 / 0) | 1.0e-14 (0 / 0) |
| zero | 1000000 | 8.4e-14 (0 / 0) | 5.0e-14 (0 / 0) | (19845 / 19845) | 1.9e-13 (0 / 0) | (16 / 16) | (24222 / 24222) | (89049 / 89049) | (10493 / 10493) | (10713 / 10713) | (74594 / 74594) | (17070 / 17070) | (832552 / 832552) | 5.7e-09 (0 / 0) | 3.6e-13 (0 / 0) | 2.2e-14 (0 / 0) |
| mrev | 1000000 | 7.3e-13 (0 / 0) | 7.8e-11 (0 / 0) | 5.4e-10 (0 / 0) | (341722 / 341722) | (122 / 122) | — | (1472 / 1472) | — | — | — | — | — | 1.8e-09 (0 / 0) | 1.6e-09 (0 / 0) | — |
| near_singular_mrev | 36151 | 1.8e-11 (0 / 0) | 4.2e-05 (11888 / 0) | (14652 / 690) | 1.9e+00 (24935 / 19515) | (29984 / 25591) | — | (29654 / 26999) | — | — | — | — | — | 1.6e-04 (13734 / 0) | (15466 / 6282) | — |
| tof_mrev | 99574 | 4.4e-13 (0 / 0) | 5.9e-12 (0 / 0) | 8.0e-12 (0 / 0) | (99573 / 99573) | (16 / 16) | — | (15212 / 15212) | — | — | — | — | — | 5.1e-11 (0 / 0) | 1.2e-07 (2829 / 2829) | — |

**Corrected on 29 December 2026:** the row hunt_nearpar gave 2.3e-11 for g-lam. That was the error of 17 of its 308 reference
answers, not of the solver: they had been computed with 60 digits, too few for endpoints 1e-15 rad apart. Recomputed with 160 digits,
they agree with the independent universal-variable references. No other set was affected.

Gooding's solver was not repeated on tof_mrev in the survey harness; its cell is from the main harness.

### Stress sets

| set | n | g-lam 2.0 | g-lam 1.0 | Izzo | Gooding | ivLam2 | ivLam1 | McElreath | Arora (toolkit) | Avanzini | Vallado | Battin | Gauss | EXCALI | ConfluentContour | Fastlambert |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hunt_nearpar | 308 | 1.3e-15 (0 / 0) | — | (308 / 13) | 6.6e-02 (298 / 0) | (308 / 308) | (308 / 308) | (308 / 308) | (308 / 302) | (308 / 209) | (308 / 308) | (308 / 295) | (308 / 308) | (292 / 46) | (303 / 46) | (46 / 46) |
| hyperbolic | 5000 | 2.3e-15 (0 / 0) | 2.9e-15 (0 / 0) | 4.2e-13 (0 / 0) | 4.4e-15 (0 / 0) | 2.3e-13 (0 / 0) | 1.6e-13 (0 / 0) | (1116 / 1116) | 7.2e-09 (0 / 0) | (50 / 50) | (3558 / 3558) | 4.4e-03 (1398 / 1398) | (5000 / 5000) | 4.4e-15 (0 / 0) | 1.6e-09 (0 / 0) | 3.8e-15 (0 / 0) |
| longtof | 5000 | 7.2e-16 (0 / 0) | 1.8e-14 (0 / 0) | (1789 / 1789) | 5.0e-14 (0 / 0) | 3.7e-13 (0 / 0) | (3250 / 3250) | 3.4e-13 (0 / 0) | 1.2e-10 (0 / 0) | 2.5e-11 (0 / 0) | (2217 / 2217) | (10 / 10) | (5000 / 5000) | 2.1e-14 (0 / 0) | 8.8e-15 (0 / 0) | 2.1e-15 (0 / 0) |
| main | 5000 | 1.1e-14 (0 / 0) | 1.1e-14 (0 / 0) | 4.9e-13 (0 / 0) | 1.6e-14 (0 / 0) | 2.8e-13 (0 / 0) | 3.8e-13 (0 / 0) | (6 / 6) | 6.2e-11 (0 / 0) | 4.4e-09 (0 / 0) | (420 / 420) | 7.5e-07 (31 / 31) | (4831 / 4831) | 1.8e-14 (0 / 0) | 1.5e-13 (0 / 0) | 4.0e-15 (0 / 0) |
| near0 | 5000 | 6.5e-14 (0 / 0) | 4.0e-13 (0 / 0) | 4.1e-10 (0 / 0) | 6.7e-13 (0 / 0) | 2.8e-13 (0 / 0) | 2.8e-13 (0 / 0) | (36 / 36) | 2.6e-09 (0 / 0) | (568 / 568) | (866 / 866) | 7.8e+01 (599 / 599) | (3918 / 3918) | 4.8e-13 (0 / 0) | 6.7e-13 (0 / 0) | 3.7e-13 (0 / 0) |
| near180 | 5000 | 1.4e-15 (0 / 0) | 1.2e-12 (0 / 0) | 7.2e-11 (0 / 0) | 1.2e-12 (0 / 0) | 2.5e-11 (0 / 0) | 2.5e-11 (0 / 0) | (10 / 10) | 1.6e-06 (30 / 30) | 9.6e-11 (0 / 0) | (20 / 20) | 1.8e+00 (401 / 401) | (5000 / 5000) | 4.7e-12 (0 / 0) | 4.7e-12 (0 / 0) | 2.3e-15 (0 / 0) |
| near360 | 5000 | 8.3e-13 (0 / 0) | 3.4e-13 (0 / 0) | 5.5e-11 (0 / 0) | 7.5e-13 (0 / 0) | 4.3e-10 (0 / 0) | 2.8e-10 (0 / 0) | (35 / 35) | 1.2e-10 (0 / 0) | (710 / 710) | (186 / 186) | (400 / 400) | (5000 / 5000) | 8.0e-13 (0 / 0) | 7.5e-13 (0 / 0) | 8.4e-13 (0 / 0) |
| nearpara | 5000 | 1.8e-15 (0 / 0) | 1.7e-14 (0 / 0) | 8.8e-13 (0 / 0) | 1.7e-14 (0 / 0) | 4.0e-13 (0 / 0) | 4.0e-13 (0 / 0) | (1132 / 1132) | 1.2e-10 (0 / 0) | (4 / 4) | (2 / 2) | 4.9e-07 (11 / 11) | (4318 / 4318) | 1.2e-10 (0 / 0) | 8.7e-15 (0 / 0) | 3.2e-15 (0 / 0) |
| nearsame | 5000 | 2.4e-13 (0 / 0) | 1.6e-09 (0 / 0) | (396 / 390) | 2.5e-08 (1 / 0) | (3457 / 3457) | (3457 / 3457) | (3654 / 3654) | (1629 / 1629) | (2318 / 2306) | (3365 / 3365) | (4176 / 4176) | (4343 / 4343) | 4.8e-09 (0 / 0) | 7.9e-09 (0 / 0) | (3 / 3) |
| x_ratio | 3000 | 4.3e-14 (0 / 0) | 4.6e-14 (0 / 0) | 2.8e-08 (2 / 2) | 1.6e-12 (0 / 0) | 4.1e-11 (0 / 0) | 4.1e-11 (0 / 0) | 1.1e-10 (0 / 0) | 1.5e-10 (0 / 0) | (367 / 367) | (554 / 554) | 2.0e+00 (475 / 475) | (2986 / 2986) | 6.8e-14 (0 / 0) | 9.7e-14 (0 / 0) | 1.4e-14 (0 / 0) |
| x_sigma_tiny | 3000 | 1.8e-13 (0 / 0) | 2.5e-05 (791 / 0) | (1295 / 710) | 8.8e-05 (930 / 0) | (3000 / 3000) | (3000 / 3000) | (2800 / 2800) | (2018 / 2018) | (1820 / 1201) | (2322 / 2322) | (2952 / 2705) | (2854 / 2854) | 2.3e-05 (612 / 0) | (948 / 326) | (6 / 6) |
| x_ultrafast | 3000 | 1.2e-15 (0 / 0) | 1.1e-15 (0 / 0) | (118 / 118) | 1.7e-15 (0 / 0) | (3000 / 3000) | (2270 / 2270) | (2685 / 2685) | (2414 / 2414) | (1381 / 1381) | (3000 / 3000) | (2723 / 2723) | (3000 / 3000) | 1.1e-15 (0 / 0) | (1287 / 1287) | 2.9e-15 (0 / 0) |
| x_ultralong | 3000 | 7.8e-16 (0 / 0) | 1.6e-14 (0 / 0) | (588 / 588) | 3.7e-14 (0 / 0) | 5.2e-13 (0 / 0) | (3000 / 3000) | (2498 / 2498) | (3000 / 3000) | (1019 / 1019) | (3000 / 3000) | (912 / 912) | (3000 / 3000) | 2.9e-14 (0 / 0) | 7.3e-15 (0 / 0) | 2.2e-15 (0 / 0) |
| mrev1 | 1959 | 2.3e-14 (0 / 0) | 6.0e-14 (0 / 0) | 3.4e-12 (0 / 0) | 6.0e-14 (0 / 0) | 3.0e-12 (0 / 0) | — | 3.5e-12 (0 / 0) | — | — | — | — | — | 6.5e-14 (0 / 0) | 6.5e-14 (0 / 0) | — |
| mrev100 | 1927 | 2.3e-13 (0 / 0) | 4.8e-13 (0 / 0) | 1.5e-13 (0 / 0) | 2.7e-05 (1715 / 1715) | 3.1e-13 (0 / 0) | — | (6 / 6) | — | — | — | — | — | 3.6e-13 (0 / 0) | 3.2e-13 (0 / 0) | — |
| mrev1000 | 964 | 5.8e-14 (0 / 0) | 3.8e-14 (0 / 0) | 1.6e-13 (0 / 0) | 3.5e-02 (883 / 883) | 1.5e-13 (0 / 0) | — | 2.6e-12 (0 / 0) | — | — | — | — | — | 1.5e-14 (0 / 0) | 9.3e-13 (0 / 0) | — |
| mrev10000 | 976 | 5.4e-14 (0 / 0) | 8.0e-15 (0 / 0) | 2.1e-13 (0 / 0) | 6.8e-01 (952 / 952) | 1.9e-13 (0 / 0) | — | 1.5e-11 (0 / 0) | — | — | — | — | — | 4.8e-14 (0 / 0) | 6.6e-12 (0 / 0) | — |
| mrev100000 | 959 | 4.9e-14 (0 / 0) | 1.6e-14 (0 / 0) | 2.4e-14 (0 / 0) | 3.2e+00 (959 / 959) | 3.8e-14 (0 / 0) | — | 2.1e-10 (0 / 0) | — | — | — | — | — | 2.8e-14 (0 / 0) | 1.2e-10 (0 / 0) | — |
| mrev20 | 1924 | 1.4e-14 (0 / 0) | 2.8e-14 (0 / 0) | 1.2e-12 (0 / 0) | 1.8e-10 (0 / 0) | 6.0e-12 (0 / 0) | — | 6.6e-12 (0 / 0) | — | — | — | — | — | 2.2e-13 (0 / 0) | 1.6e-13 (0 / 0) | — |
| mrev5 | 1927 | 1.0e-14 (0 / 0) | 3.5e-14 (0 / 0) | 1.2e-12 (0 / 0) | 3.8e-14 (0 / 0) | 1.1e-12 (0 / 0) | — | 1.2e-12 (0 / 0) | — | — | — | — | — | 2.4e-13 (0 / 0) | 7.9e-14 (0 / 0) | — |
| mrev_far1 | 1500 | 8.6e-16 (0 / 0) | 5.3e-15 (0 / 0) | 4.9e-14 (0 / 0) | 7.5e-14 (0 / 0) | 1.9e-13 (0 / 0) | — | (6 / 6) | — | — | — | — | — | 8.2e-15 (0 / 0) | 7.6e-15 (0 / 0) | — |
| mrev_far10 | 1500 | 7.2e-16 (0 / 0) | 2.1e-14 (0 / 0) | 6.3e-13 (0 / 0) | 8.1e-11 (0 / 0) | 2.5e-13 (0 / 0) | — | (3 / 3) | — | — | — | — | — | 5.9e-14 (0 / 0) | 4.3e-14 (0 / 0) | — |
| mrev_nearmin1 | 1500 | 9.5e-13 (0 / 0) | 6.5e-09 (0 / 0) | 3.7e-09 (0 / 0) | 5.3e-09 (0 / 0) | (951 / 951) | — | (867 / 867) | — | — | — | — | — | 8.1e-09 (0 / 0) | 5.6e-09 (0 / 0) | — |
| mrev_nearmin10 | 1500 | 4.0e-12 (0 / 0) | 3.7e-08 (6 / 0) | 2.9e-08 (6 / 0) | 1.3e-07 (16 / 2) | (930 / 930) | — | (837 / 835) | — | — | — | — | — | 1.3e-07 (7 / 0) | 1.3e-07 (12 / 0) | — |
| mrev_nearsame1 | 1500 | 2.1e-12 (0 / 0) | 1.2e-09 (0 / 0) | (65 / 65) | 1.7e-08 (1 / 0) | (1050 / 1050) | — | (1114 / 1114) | — | — | — | — | — | 3.0e-09 (0 / 0) | (89 / 89) | — |
| mrev_nearsame10 | 1500 | 6.8e-12 (0 / 0) | 2.1e-09 (0 / 0) | (16 / 16) | 1.2e-07 (49 / 42) | (1046 / 1046) | — | (1153 / 1153) | — | — | — | — | — | 2.0e-09 (0 / 0) | (138 / 138) | — |
| x_mrev_edge | 1500 | 7.0e-16 (0 / 0) | 6.4e-13 (0 / 0) | 1.8e-10 (0 / 0) | 7.1e-13 (0 / 0) | (1 / 1) | — | (1094 / 1094) | — | — | — | — | — | 5.0e-12 (0 / 0) | 5.0e-12 (0 / 0) | — |
| x_mrev_hugeM | 1448 | 2.1e-14 (0 / 0) | 6.6e-13 (0 / 0) | 1.8e-10 (0 / 0) | (1448 / 1451) | 1.4e-10 (0 / 0) | — | (304 / 304) | — | — | — | — | — | 5.2e-12 (0 / 0) | 6.5e-08 (34 / 34) | — |
| x_mrev_tight | 1053 | 9.5e-16 (0 / 0) | (325 / 117) | (298 / 91) | (640 / 441) | (1053 / 951) | — | (984 / 589) | — | — | — | — | — | 5.9e-06 (848 / 586) | 2.6e-06 (746 / 462) | — |

`x_mrev_tight` is ill-posed by design: the time of flight is within rounding of the minimum.

### Mission scenarios

| set | n | g-lam 2.0 | g-lam 1.0 | Izzo | Gooding | ivLam2 | ivLam1 | McElreath | Arora (toolkit) | Avanzini | Vallado | Battin | Gauss | EXCALI | ConfluentContour | Fastlambert |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cislunar_zero | 3000 | 1.1e-14 (0 / 0) | 7.4e-15 (0 / 0) | 2.6e-13 (0 / 0) | 7.3e-15 (0 / 0) | 7.7e-14 (0 / 0) | 7.7e-14 (0 / 0) | (3 / 3) | 3.0e-13 (0 / 0) | (6 / 6) | 3.7e-12 (0 / 0) | 4.3e-08 (3 / 3) | (3000 / 3000) | 3.2e-14 (0 / 0) | 3.7e-14 (0 / 0) | 6.8e-15 (0 / 0) |
| earth_comet_zero | 3000 | 8.4e-15 (0 / 0) | 2.5e-14 (0 / 0) | 4.8e-13 (0 / 0) | 1.3e-14 (0 / 0) | 3.0e-14 (0 / 0) | 3.0e-14 (0 / 0) | (3 / 3) | 8.3e-13 (0 / 0) | (2 / 2) | (2 / 2) | 4.7e-09 (0 / 0) | (2984 / 2984) | 9.1e-15 (0 / 0) | 9.6e-15 (0 / 0) | 6.3e-15 (0 / 0) |
| earth_jupiter_zero | 3000 | 1.6e-14 (0 / 0) | 4.8e-15 (0 / 0) | 2.1e-13 (0 / 0) | 6.9e-15 (0 / 0) | 9.4e-14 (0 / 0) | 9.4e-14 (0 / 0) | (4 / 4) | 3.0e-12 (0 / 0) | (7 / 7) | (1 / 1) | 3.5e-08 (3 / 3) | (2978 / 2978) | 1.8e-14 (0 / 0) | 2.3e-14 (0 / 0) | 1.4e-14 (0 / 0) |
| earth_mars_zero | 3000 | 9.8e-15 (0 / 0) | 7.6e-15 (0 / 0) | 1.6e-13 (0 / 0) | 6.7e-15 (0 / 0) | 1.2e-13 (0 / 0) | 1.2e-13 (0 / 0) | (1 / 1) | 3.5e-12 (0 / 0) | (3 / 3) | (2 / 2) | 2.3e-09 (0 / 0) | (2883 / 2883) | 5.8e-15 (0 / 0) | 5.6e-15 (0 / 0) | 6.3e-15 (0 / 0) |
| earth_neo_zero | 3000 | 4.3e-15 (0 / 0) | 2.7e-15 (0 / 0) | 2.2e-14 (0 / 0) | 7.9e-15 (0 / 0) | 4.8e-13 (0 / 0) | 4.0e-13 (0 / 0) | (1 / 1) | 3.6e-12 (0 / 0) | 1.3e-10 (0 / 0) | (9 / 9) | 1.1e-08 (2 / 2) | (2948 / 2948) | 3.4e-15 (0 / 0) | 7.2e-15 (0 / 0) | 3.1e-15 (0 / 0) |
| earth_venus_zero | 3000 | 4.2e-15 (0 / 0) | 5.3e-15 (0 / 0) | 2.9e-14 (0 / 0) | 7.4e-15 (0 / 0) | 3.4e-14 (0 / 0) | 3.4e-14 (0 / 0) | 2.2e-13 (0 / 0) | 7.9e-13 (0 / 0) | 1.0e-11 (0 / 0) | (56 / 56) | 2.2e-09 (0 / 0) | (2916 / 2916) | 1.1e-14 (0 / 0) | 2.1e-14 (0 / 0) | 8.7e-15 (0 / 0) |
| geo_iod_zero | 3000 | 1.0e-15 (0 / 0) | 1.0e-14 (0 / 0) | 2.4e-11 (0 / 0) | 5.1e-14 (0 / 0) | 1.2e-14 (0 / 0) | 1.2e-14 (0 / 0) | (21 / 21) | 6.7e-12 (0 / 0) | 1.2e-13 (0 / 0) | (163 / 163) | 2.1e-06 (34 / 34) | 1.2e-11 (0 / 0) | 3.1e-14 (0 / 0) | 6.0e-14 (0 / 0) | 2.3e-15 (0 / 0) |
| geo_reloc_zero | 3000 | 8.5e-16 (0 / 0) | 9.3e-15 (0 / 0) | 5.7e-13 (0 / 0) | 5.4e-14 (0 / 0) | (2 / 2) | (2 / 2) | 4.1e-09 (0 / 0) | 8.4e-09 (0 / 0) | 3.9e-04 (2 / 2) | (33 / 33) | (6 / 6) | (3000 / 3000) | 2.0e-14 (0 / 0) | 2.6e-14 (0 / 0) | 1.1e-15 (0 / 0) |
| gto_geo_zero | 3000 | 3.1e-15 (0 / 0) | 5.1e-15 (0 / 0) | 1.5e-14 (0 / 0) | 3.4e-15 (0 / 0) | 3.6e-13 (0 / 0) | 2.4e-13 (0 / 0) | (4 / 4) | 4.1e-13 (0 / 0) | 8.2e-12 (0 / 0) | (99 / 99) | 9.5e-09 (0 / 0) | (2899 / 2899) | 8.7e-15 (0 / 0) | 9.0e-15 (0 / 0) | 2.5e-15 (0 / 0) |
| jupiter_moons_zero | 3000 | 1.1e-14 (0 / 0) | 1.3e-14 (0 / 0) | 1.9e-13 (0 / 0) | 2.2e-14 (0 / 0) | 4.4e-13 (0 / 0) | 1.5e-13 (0 / 0) | (7 / 7) | 5.1e-11 (0 / 0) | (4 / 4) | (344 / 344) | 9.2e-07 (34 / 34) | (2847 / 2847) | 3.1e-14 (0 / 0) | 3.5e-13 (0 / 0) | 1.4e-14 (0 / 0) |
| leo_debris_zero | 3000 | 3.7e-15 (0 / 0) | 5.8e-15 (0 / 0) | 1.8e-13 (0 / 0) | 2.7e-14 (0 / 0) | 3.9e-12 (0 / 0) | 3.1e-12 (0 / 0) | (1 / 1) | 1.1e-11 (0 / 0) | (1 / 1) | (16 / 16) | 9.5e-09 (0 / 0) | (2847 / 2847) | 6.4e-15 (0 / 0) | 1.0e-14 (0 / 0) | 2.5e-15 (0 / 0) |
| oumuamua_zero | 3000 | 4.5e-15 (0 / 0) | 4.5e-15 (0 / 0) | 1.1e-13 (0 / 0) | 4.1e-15 (0 / 0) | 6.0e-14 (0 / 0) | 3.8e-14 (0 / 0) | (11 / 11) | 2.3e-13 (0 / 0) | 6.4e-11 (0 / 0) | (208 / 208) | 6.5e-07 (19 / 19) | (2980 / 2980) | 5.4e-15 (0 / 0) | 8.0e-13 (0 / 0) | 6.1e-15 (0 / 0) |
| saturn_moons_zero | 3000 | 3.9e-15 (0 / 0) | 3.9e-15 (0 / 0) | 1.9e-13 (0 / 0) | 2.8e-15 (0 / 0) | 8.5e-14 (0 / 0) | 8.5e-14 (0 / 0) | (2 / 2) | 4.1e-12 (0 / 0) | (1 / 1) | (391 / 391) | 2.0e+00 (2 / 2) | (2976 / 2976) | 5.7e-15 (0 / 0) | 7.9e-15 (0 / 0) | 2.9e-15 (0 / 0) |
| cislunar_mrev | 0 | (0 / 0) | (0 / 0) | (0 / 0) | (0 / 0) | (0 / 0) | — | (0 / 0) | — | — | — | — | — | (0 / 0) | (0 / 0) | — |
| earth_comet_mrev | 2083 | 3.5e-14 (0 / 0) | 3.7e-14 (0 / 0) | 1.1e-13 (0 / 0) | 6.2e-14 (0 / 0) | 1.6e-13 (0 / 0) | — | 1.5e-13 (0 / 0) | — | — | — | — | — | 1.0e-13 (0 / 0) | 6.6e-14 (0 / 0) | — |
| earth_neo_mrev | 1993 | 1.2e-14 (0 / 0) | 1.3e-14 (0 / 0) | 2.3e-14 (0 / 0) | 3.7e-14 (0 / 0) | 1.9e-12 (0 / 0) | — | 1.3e-12 (0 / 0) | — | — | — | — | — | 2.2e-14 (0 / 0) | 2.7e-14 (0 / 0) | — |
| geo_reloc_mrev | 2598 | 2.3e-14 (0 / 0) | 1.6e-13 (0 / 0) | 1.7e-12 (0 / 0) | 2.2e-12 (0 / 0) | (1 / 1) | — | (6 / 6) | — | — | — | — | — | 8.2e-13 (0 / 0) | 1.5e-13 (0 / 0) | — |
| gto_geo_mrev | 1071 | 2.5e-14 (0 / 0) | 1.8e-14 (0 / 0) | 2.2e-14 (0 / 0) | 3.1e-14 (0 / 0) | 3.6e-13 (0 / 0) | — | 4.5e-13 (0 / 0) | — | — | — | — | — | 1.9e-14 (0 / 0) | 2.7e-14 (0 / 0) | — |
| jupiter_moons_mrev | 1841 | 3.5e-13 (0 / 0) | 1.6e-13 (0 / 0) | 1.8e-12 (0 / 0) | 4.1e-13 (0 / 0) | 2.4e-13 (0 / 0) | — | 9.0e-13 (0 / 0) | — | — | — | — | — | 4.9e-14 (0 / 0) | 2.7e-13 (0 / 0) | — |
| leo_debris_mrev | 2727 | 4.1e-14 (0 / 0) | 2.6e-14 (0 / 0) | 1.3e-13 (0 / 0) | 5.2e-12 (0 / 0) | 1.6e-11 (0 / 0) | — | 2.7e-11 (0 / 0) | — | — | — | — | — | 6.4e-14 (0 / 0) | 3.6e-14 (0 / 0) | — |
| oumuamua_mrev | 475 | 1.6e-13 (0 / 0) | 7.2e-14 (0 / 0) | 5.9e-14 (0 / 0) | 1.2e-13 (0 / 0) | 2.1e-13 (0 / 0) | — | 3.4e-13 (0 / 0) | — | — | — | — | — | 9.2e-14 (0 / 0) | 2.3e-13 (0 / 0) | — |
| saturn_moons_mrev | 2603 | 6.6e-14 (0 / 0) | 4.0e-14 (0 / 0) | 4.1e-14 (0 / 0) | 5.3e-13 (0 / 0) | 1.2e-13 (0 / 0) | — | 6.2e-13 (0 / 0) | — | — | — | — | — | 6.5e-14 (0 / 0) | 7.3e-14 (0 / 0) | — |

### Where another solver is more accurate

Among all solvers of both harnesses, g-lam 2.0 has the smallest *largest* error on 34 of 57 sets and the smallest *median* error on 52 of 57. The others:

Largest error:

| set | g-lam 2.0 | best | solver |
|---|---|---|---|
| main | 1.1e-14 | 4.0e-15 | Fastlambert |
| mrev100 | 2.3e-13 | 1.5e-13 | Izzo |
| mrev1000 | 5.8e-14 | 1.5e-14 | EXCALI |
| mrev10000 | 5.4e-14 | 4.8e-14 | EXCALI |
| mrev100000 | 4.9e-14 | 2.4e-14 | Izzo |
| near360 | 8.3e-13 | 7.5e-13 | ConfluentContour |
| x_ratio | 4.3e-14 | 1.4e-14 | Fastlambert |
| x_ultrafast | 1.2e-15 | 1.1e-15 | EXCALI |
| cislunar_zero | 1.1e-14 | 6.8e-15 | Fastlambert |
| earth_comet_zero | 8.4e-15 | 6.3e-15 | Fastlambert |
| earth_jupiter_zero | 1.6e-14 | 6.9e-15 | Gooding |
| earth_mars_zero | 9.8e-15 | 5.6e-15 | ConfluentContour |
| earth_neo_zero | 4.3e-15 | 3.1e-15 | Fastlambert |
| gto_geo_zero | 3.1e-15 | 2.5e-15 | Fastlambert |
| leo_debris_zero | 3.7e-15 | 2.5e-15 | Fastlambert |
| oumuamua_zero | 4.5e-15 | 4.1e-15 | Gooding |
| saturn_moons_zero | 3.9e-15 | 2.8e-15 | Gooding |
| gto_geo_mrev | 2.5e-14 | 1.9e-14 | EXCALI |
| jupiter_moons_mrev | 3.5e-13 | 4.8e-14 | ConfluentContour |
| leo_debris_mrev | 4.1e-14 | 3.5e-14 | ConfluentContour |
| oumuamua_mrev | 1.6e-13 | 5.9e-14 | Izzo |
| saturn_moons_mrev | 6.6e-14 | 4.1e-14 | Izzo |
| zero | 8.4e-14 | 2.2e-14 | Fastlambert |

Median error:

| set | g-lam 2.0 | best | solver |
|---|---|---|---|
| hyperbolic | 2.92e-16 | 2.39e-16 | ivLam1 |
| near0 | 2.43e-16 | 2.16e-16 | ivLam1 |
| nearpara | 3.26e-16 | 3.12e-16 | EXCALI |
| x_ultrafast | 2.83e-16 | 2.38e-16 | EXCALI |
| hyperbolic | 2.98e-16 | 1.72e-16 | ivLam1 |

## 5. Error against the conditioning floor

Error divided by κ, the change of the exact answer when one input moves by one unit in the last place, on all 3,735,725 constructed solutions.

Version 2.0:

| family | solutions | median err/κ | p99 | p99.9 | max |
|---|---|---|---|---|---|
| zero | 1,000,000 | 1.07 | 3.7 | 5.5 | 16.4 |
| hyperbolic | 200,000 | 1.08 | 4.1 | 5.7 | 24.4 |
| tof_zero | 100,426 | 1.19 | 4.1 | 6.3 | 69.2 |
| near_singular_zero | 163,849 | 0.00 | 2.9 | 4.5 | 12.2 |
| mrev | 2,000,000 | 1.00 | 3.5 | 4.8 | 8.2 |
| tof_mrev | 199,148 | 1.00 | 3.5 | 4.9 | 7.2 |
| near_singular_mrev | 72,302 | 0.00 | 0.0 | 0.1 | 1.4 |
| **all** | 3,735,725 | 0.99 | 3.6 | 5.1 | 69.2 |

Version 1.0:

| family | solutions | median err/κ | p99 | p99.9 | max |
|---|---|---|---|---|---|
| zero | 1,000,000 | 1.17 | 4.0 | 6.0 | 23.6 |
| hyperbolic | 200,000 | 1.15 | 4.3 | 6.1 | 31.6 |
| tof_zero | 100,426 | 1.41 | 4.9 | 7.6 | 64.5 |
| near_singular_zero | 163,849 | 0.18 | 3.1 | 4.9 | 14.5 |
| mrev | 2,000,000 | 1.07 | 3.5 | 4.6 | 10.9 |
| tof_mrev | 199,148 | 1.08 | 3.5 | 4.6 | 9.3 |
| near_singular_mrev | 72,302 | 0.08 | 0.5 | 0.7 | 2.4 |
| **all** | 3,735,725 | 1.06 | 3.7 | 5.3 | 64.5 |

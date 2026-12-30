# What happens outside the tables?

**Question a reviewer will ask:** "g-lam's speed comes from tables. What happens where they end?"

**Short answer:** another part of the solver takes over, and the accuracy stays the same. Only the speed drops, to slightly less than that of 2.0. The edges themselves: §5.

## 1. Where the tables end

Lambert's problem reduces **exactly** to three numbers: λ ∈ (−1, 1) for the geometry, T ∈ (0, ∞) for the time of flight, and M ∈ {0, 1, 2, …}. Units and orientation drop out
([tof_formulation.md](tof_formulation.md) §1), so "outside" can only mean extreme T, λ close to ±1, times close to the minimum, or huge M.

| table | covers | beyond it |
|---|---|---|
| solutions, M = 0 (C library, Python) | every λ; extreme T excepted | the 2.0 kernel |
| solutions, M ≥ 1 (C library, Python) | \|λ\| up to about 0.985, every M, times more than 1e-5 (relative) above the minimum | the 2.0 kernel |
| guesses, M = 0 (2.0 kernel) | every λ; T from 2^−12 to 2^41 | formulas for very short and very long flights |
| guesses, M ≥ 1 (2.0 kernel) | σ ≥ 0.03, i.e. endpoints not too close together | an expansion about the minimum, or Izzo's formulas |

A solution table is only used where its generator has compared it with exact values ([version_2_1.md](version_2_1.md) §1, §3). A guess is always refined until a step meets an acceptance test, and
otherwise handed to an iteration inside a bracket. So a poor guess costs time, not correctness.

## 2. Out-of-domain sets
Generator: `src/bench/gencases_extreme.cpp`. References: 60-digit (A) **and** the independent
80-digit universal-variable reference (B). A and B agree exactly on every case and every
existence decision (`results/ref_independence_extreme.txt`).

| set | what lies outside | n |
|---|---|---|
| ultralong | TOF / T_parabolic ∈ [1e12, 1e18]; beyond the guess table | 3000 |
| ultrafast | TOF / T_parabolic ∈ [1e-9, 1e-3] | 3000 |
| ratio | \|r2\|/\|r1\| ∈ [1e-6, 1e6]; all other sets use [0.2, 5] | 3000 |
| sigma_tiny | σ = sqrt(c/s) ∈ [1e-6, 0.03] | 3000 |
| mrev_hugeM | M ∈ [1e6, 1e8] | 1500 |
| mrev_edge | x within 1e-12 … 1e-6 of ±1, i.e. T*/T_min up to ~1e17 | 1500 |
| mrev_tight | T* within ~1e-16 relative of T_min (x = x_M ± 1e-9 … 1e-7) | 1500 |

## 3. Results

g-lam is version 2.1 through its C library. Largest relative velocity error, then (errors above 1e-8 or no answer / of these, not explained by rounding of the inputs):

<!-- table generalisation -->
| set | n | g-lam 2.1 | EXCALI | ConfluentContour | Fastlambert (portable) | Izzo | ivLam2 | ivLam1 | Gooding | Arora (toolkit) | McElreath | Vallado | Battin | Avanzini | Gauss |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| x_ultralong | 3,000 | 7.8e-16 | 7.9e-15 | 7.3e-15 | 2.2e-15 | (588 / 588) | 5.2e-13 | (3,000 / 3,000) | 3.7e-14 | (3,000 / 3,000) | (2,498 / 2,498) | (3,000 / 3,000) | (912 / 912) | (1,019 / 1,019) | (3,000 / 3,000) |
| x_ultrafast | 3,000 | 1.2e-15 | 4.0e-04 (697 / 697) | (1,287 / 1,287) | 2.9e-15 | (118 / 118) | (3,000 / 3,000) | (2,270 / 2,270) | 1.7e-15 | (2,414 / 2,414) | (2,685 / 2,685) | (3,000 / 3,000) | (2,723 / 2,723) | (1,381 / 1,381) | (3,000 / 3,000) |
| x_ratio | 3,000 | 2.6e-14 | 6.2e-14 | 9.7e-14 | 1.4e-14 | 2.8e-08 (2 / 2) | 4.1e-11 | 4.1e-11 | 1.6e-12 | 1.5e-10 | 1.1e-10 | (554 / 554) | 2.0e+00 (475 / 475) | (367 / 367) | (2,986 / 2,986) |
| x_sigma_tiny | 3,000 | 1.8e-13 | 2.3e-05 (612 / 0) | (948 / 326) | (6 / 6) | (1,295 / 710) | (3,000 / 3,000) | (3,000 / 3,000) | 8.8e-05 (930 / 0) | (2,018 / 2,018) | (2,800 / 2,800) | (2,322 / 2,322) | (2,952 / 2,705) | (1,820 / 1,201) | (2,854 / 2,854) |
| x_mrev_hugeM | 1,448 | 8.2e-14 | 7.5e-14 | 6.5e-08 (34 / 34) | — | 1.8e-10 | 1.4e-10 | — | (1,448 / 1,448) | — | (304 / 304) | — | — | — | — |
| x_mrev_edge | 1,500 | 8.0e-16 | 4.2e-15 | 5.0e-12 | — | 1.8e-10 | (1 / 1) | — | 7.1e-13 | — | (1,094 / 1,094) | — | — | — | — |
| x_mrev_tight | 1,053 | 9.5e-16 | 5.9e-06 (849 / 586) | 2.6e-06 (746 / 462) | — | (298 / 91) | (1,053 / 951) | — | (640 / 441) | — | (984 / 589) | — | — | — | — |
<!-- end -->

- **g-lam has no error above 2e-13 on any of these sets**, and every decision on whether a solution exists agrees with the reference.
- **sigma_tiny and mrev_tight are ill-conditioned.** On sigma_tiny one rounding of the inputs moves the exact answer by up to 1.1e-4. On mrev_tight the time of flight is within about 1e-16 of the minimum, so
  rounding decides whether a solution exists at all. g-lam solves the problem exactly as given; that does not make such inputs trustworthy.
- **Other solvers with tables** (ivLam1, ivLam2) report an error at the ends of their tables, by design. Izzo's returns NaN on some very long flights.
- EXCALI's errors on ultrafast: [results_v2_1.md](results_v2_1.md) §2.

These sets found two defects in g-lam before 1.0. They are described in [failure_analysis.md](failure_analysis.md) §3.

## 4. What the tables are worth out here

[ablation.md](ablation.md) §3: without the guess table, or without the solution tables, there is still no failure on any set.

## 5. At the edges: just inside, just outside, further out

The sets above lie far from the edges. Here every problem is placed **on** one: the generator (`validation/v21/edge_cases.cpp`) looks at the tables themselves, finds an edge, and takes the last flight time or
angle that the tables answer ("inside"), the next representable one that they do not ("outside"), and one further away. "Seam" means the two sides of a border between two neighbouring cells.
The references have 50 digits (`validation/table_edges.py`). 17,992 problems; 18 of them have no solution, and g-lam says so.

### Accuracy

Relative velocity error, median / largest; then the largest ratio to the conditioning floor κ, and to `error_estimate` (above 1 it would have failed):

| edge | inside | just outside | further out | largest, of κ | largest, of the estimate |
|---|---|---|---|---|---|
| no edge near, M = 0 | 2.8e-16 / 1.9e-15 | | | 3.8 | 0.23 |
| no edge near, M ≥ 1 | 3.2e-16 / 4.2e-15 | | | 3.8 | 0.24 |
| seam between cells, M = 0 | 2.8e-16 / 5.0e-15 | 2.8e-16 / 5.0e-15 (other side) | | 4.7 | 0.21 |
| seam between cells, M ≥ 1 | 3.2e-16 / 1.2e-13 | 3.3e-16 / 4.8e-14 (other side) | | 4.8 | 0.23 |
| longest flights, M = 0 | 2.5e-16 / 8.8e-16 | 2.0e-16 / 5.5e-16 | 2.1e-16 / 7.0e-16 | 4.0 | 0.27 |
| longest flights, M ≥ 1 | 3.0e-16 / 6.8e-16 | 2.6e-16 / 7.7e-16 | 2.9e-16 / 6.9e-16 | 3.5 | 0.29 |
| shortest flights, M = 0 | 2.8e-16 / 1.1e-15 | 2.9e-16 / 1.1e-15 | 2.7e-16 / 1.1e-15 | 4.6 | 0.26 |
| angle near 0° or 360°, M ≥ 1 | 4.1e-16 / 2.3e-13 | 3.4e-16 / 2.9e-13 | 3.3e-16 / 7.7e-14 | 4.0 | 0.29 |
| minimum time, M ≥ 1 | 4.1e-14 / 1.5e-12 | 7.2e-14 / 1.7e-12 | 9.1e-14 / 4.9e-12 | 6.7 | 0.43 |

Nothing happens to the accuracy at any edge. The larger errors at the minimum time belong to the problem: the two solutions merge there, and rounding of the inputs alone moves the answer as much (κ).
The batch functions return the same bits as single calls on all of them.

### Time

Outside, the solver first finds out that the tables do not apply and then does the work of 2.0. Nanoseconds per solve, one solution per call, up to 1,000 different problems per row in random order
(`src/bench/table_cost.cpp`, one Apple M2 core):

| edge | tables: inside | just outside | further out | C++ headers, no tables (same three) | EXCALI (same three) |
|---|---|---|---|---|---|
| no edge near, M = 0 | 57 | | | 88 | 109 |
| no edge near, M ≥ 1 | 103 | | | 171 | 150 |
| seam between cells, M = 0 / M ≥ 1 | 57 / 102 | | | 89 / 170 | 116 / 155 |
| longest flights, M = 0 | 49 | 103 | 104 | 77 / 77 / 77 | 110 / 110 / 110 |
| longest flights, M ≥ 1 | 94 | 366 | 760 | 330 / 332 / 736 | 149 / 149 / 149 |
| shortest flights, M = 0 | 49 | 160 | 159 | 131 / 131 / 132 | 113 / 114 / 131 |
| angle near 0° or 360°, M ≥ 1 | 93 | 222 | 293 | 182 / 184 / 254 | 159 / 160 / 1,204 |
| minimum time, M ≥ 1 | 97 | 204 | 469 | 165 / 165 / 430 | 425 / 425 / 427 |
| any edge, inside and outside mixed at random, M = 0 | 107 | | | 109 | 122 |
| any edge, inside and outside mixed at random, M ≥ 1 | 183 | | | 198 | 285 |

- **Outside costs 25–40 ns more than having no tables at all,** the price of asking. So a solve outside takes two to four times as long as one inside, and up to eight times for multi-revolution flights beyond
  about 10¹⁹ times the parabolic scale.
- **EXCALI is faster outside** in several of these rows: on the longest multi-revolution flights by up to five times, on the shortest flights, and just outside the angle limit.
- **The mixed rows** answer the question about the branch predictor: whether a problem is inside cannot be guessed there, and no problem is close to the last one.
- **How often is one outside?** 0.13% of typical problems without revolutions, 0.5% of an Earth–Mars porkchop, 1.4–3.5% with revolutions ([table_memory.md](table_memory.md) §2).

In CI: `ctest -R table_edges` checks 252 of these problems, each kind of edge and side, against stored 50-digit references on every push. Raw output:
[`results/v21/table_edges.txt`](../results/v21/table_edges.txt), [`results/v21/table_cost.txt`](../results/v21/table_cost.txt).

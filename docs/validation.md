# Validation

> **Measured with g-lam 1.0.** Version 2.0 changed the solver core; the same
> tables for 2.0, next to 1.0 and every other solver, are in [results_v2.md](results_v2.md).

**Question a reviewer will ask:** "How do you know the answers are right, everywhere?"

**Answer:** three independent lines of evidence, at three scales.

| evidence | scale | reference | document |
|---|---|---|---|
| Problems **constructed from known orbits** | 2.6 million problems (3.7 million solutions) | 50 digits, universal variables, plus a per-problem conditioning floor | this page |
| Classic benchmark sets (random, near-singular, out-of-domain) | 85,000 problems | two independent formulations (60 and 80 digits) that agree bit for bit | `docs/reference_independence.md`, `docs/generalisation.md` |
| Mission scenarios built from real orbits | 13 families, 39,000 sampled problems | 50 or 60 digits | `docs/scenarios.md` |

## 1. Problems constructed from known orbits

`python/geelam/validate.py`; large-scale driver `validation/construct_sets.py`. The same code is
shipped as `python -m geelam.validate`, so anyone can rerun it.

1. **Draw an orbit:**
   - eccentricity e and periapsis distance;
   - orientation (i, Ω, ω uniform on the sphere);
   - a true anomaly ν1 and a transfer angle Δν.
2. **Compute r1, r2 and the time of flight in closed form** at 50 digits: positions from the
   conic equation, time from Kepler's equation in the forward direction (anomaly → time),
   plus M full periods. No root finding is involved, so the orbit, and therefore the
   solution, is known exactly.
3. **Round** r1, r2 and tof to double precision. This is the problem g-lam receives.
4. **Re-solve the rounded problem exactly**, at 50 digits:
   - formulation: universal variables (z = χ²/a, Stumpff functions C and S, Lagrange f and g);
   - root finder: bracketed Illinois, started at the constructed root;
   - for M ≥ 1: golden-section search for the minimum of t(z) on the revolution interval, then
     the second root bracketed on the other side, so both branches get an exact reference
     with no input from g-lam;
   - branches labelled by semi-major axis.
5. **Conditioning floor κ** of every problem: the largest relative change of the exact
   solution when any one of the 7 input doubles moves by one ulp.
   - Computed with the same 50-digit machinery.
   - Cross-checked against an independent 60-digit Lancaster-variable computation
     (`validation/condition.py`): ratio 1.0000 on every sampled case.
6. **Grade** the relative velocity error max(|Δv1|/|v1|, |Δv2|/|v2|). A *failure* is:
   - no solution reported, although one exists by construction; or
   - an error above 1e-8; or
   - (the conditioning-aware count) an error above max(1e-8, 10κ).

**What this rules out:**
- a formulation error shared by the solver and its reference;
- wrong existence decisions (a solution exists for every constructed problem);
- wrong branch assignment (each branch's reference is computed separately and labelled by its
  semi-major axis).

**Families** (seeds and sizes in `validation/run_construct.sh`):

| family | n | what it covers |
|---|---|---|
| zero | 1,000,000 | 70% elliptic (e < 0.98), 20% hyperbolic (e − 1 = 1e-3…10), 10% near-parabolic (\|e − 1\| = 1e-9…1e-3); every transfer angle; periapsis 0.1–10 |
| mrev | 1,000,000 problems, 2,000,000 solutions | e < 0.95; M: 50% 1–10, 30% 10–1000, 20% 1000–1e6 |
| near_singular | 200,000 | transfer angle within 1e-12…1e-3 rad of 0, π or 2π (zero- and multi-rev, elliptic and hyperbolic); near-parabolic \|e − 1\| = 1e-14…1e-6 |
| hyperbolic | 200,000 | e = 1.1…1e6, anomalies up to 99.9% of the asymptote |
| tof | 200,000 | near-parabolic ellipses through apoapsis (T/T_parabolic up to ~1e15) and M = 1e5…1e8 |

A small number of draws are skipped and replaced; their count is in each family's log. A draw
is skipped when rounding r1 and r2 to double moves the transfer angle across π (only possible
for angles within about 1e-16 of π), or when the reference cannot bracket a near-double root.

## 2. Results

`results/accuracy_all_m2.csv`, rendered by `tools/report_tables.py accuracy results/accuracy_all_m2.csv data/val/`.
Each cell gives the max relative velocity error, then (failures > 1e-8 or unsolved / failures
beyond max(1e-8, 10κ)). A cell without a number means some problems were unsolved (maximum
infinite). n counts problems; for multi-revolution sets each problem has two solutions, and
its error is the worse of the two.

| set | n | g-lam | Izzo | Gooding | ivLam2 | ivLam1 | McElreath | Arora (toolkit) | Avanzini | Vallado | Battin | Gauss |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hyperbolic | 200000 | 3.0e-14 (0 / 0) | 1.0e-12 (0 / 0) | 1.5e-13 (0 / 0) | (7419 / 7419) | (548 / 548) | (2929 / 2929) | 9.5e+01 (8258 / 8258) | 2.5e-12 (0 / 0) | (167572 / 167572) | 2.0e+00 (37217 / 37217) | (200000 / 200000) |
| mrev | 1000000 | 7.8e-11 (0 / 0) | 5.4e-10 (0 / 0) | (341722 / 341722) | (122 / 122) | — | (1472 / 1472) | — | — | — | — | — |
| near_singular_mrev | 36151 | 4.2e-05 (11888 / 0) | (14652 / 690) | 1.9e+00 (24935 / 19515) | (29984 / 25591) | — | (29654 / 26999) | — | — | — | — | — |
| near_singular_zero | 163849 | 4.8e-05 (41167 / 0) | (68266 / 25301) | 2.5e-04 (47242 / 0) | (108673 / 97529) | (118079 / 106935) | (143022 / 134933) | (118272 / 118272) | (72014 / 26863) | (129039 / 124048) | (111854 / 107327) | (149464 / 149464) |
| tof_mrev | 99574 | 5.9e-12 (0 / 0) | 8.0e-12 (0 / 0) | (99573 / 99573) | (16 / 16) | — | (15212 / 15212) | — | — | — | — | — |
| tof_zero | 100426 | 7.3e-13 (0 / 0) | (57318 / 57318) | 7.3e-13 (0 / 0) | 4.5e-11 (0 / 0) | (95686 / 95686) | (32615 / 32615) | (52757 / 52757) | (4965 / 4965) | (94668 / 94668) | (19461 / 19461) | (100426 / 100426) |
| zero | 1000000 | 5.0e-14 (0 / 0) | (19845 / 19845) | 1.9e-13 (0 / 0) | (16 / 16) | (24222 / 24222) | (89049 / 89049) | (10493 / 10493) | (10713 / 10713) | (74594 / 74594) | (17070 / 17070) | (832552 / 832552) |

**Measured before the 29 November 2026 fix** (`docs/failure_analysis.md` §4). Rerun per problem
with the fixed g-lam (`results/hunt/hunt_fix_verification_20261129.txt` §3), every g-lam cell is the
same except one. The mrev maximum is 7.3e-10 instead of 7.8e-11, on a problem with κ = 5.4e-10
(1.3 κ; the old value was a lucky rounding). Failures are 0 / 0 before and after.

Totals over the five families:
- 2,600,000 problems, all with solutions by construction; 3,735,725 solutions in all;
- g-lam: no unsolved problem and no error beyond max(1e-8, 10κ);
- 53,055 near-singular errors exceed 1e-8, every one of them on a problem whose κ explains it.

All solvers run in the same harness, build and inputs (`build/same_clang`; ivLam1 in
`build/same1_clang`). A "—" means the solver has no multi-revolution mode, or (ivLam1) none was
run on that set.

**Version 2.0 on the same sets** (`results/v2/accuracy.txt`; maximum error, errors above 1e-8):

| set | solutions | 1.0 | 2.0 |
|---|---|---|---|
| zero | 1,000,000 | 5.0e-14, 0 | 8.4e-14, 0 |
| hyperbolic | 200,000 | 3.0e-14, 0 | 1.4e-15, 0 |
| tof_zero | 100,426 | 7.3e-13, 0 | 5.6e-15, 0 |
| near_singular_zero | 163,849 | 4.8e-5, 41,167 | 1.7e-13, 0 |
| mrev | 2,000,000 | 7.3e-10, 0 | 7.3e-13, 0 |
| tof_mrev | 199,148 | 5.9e-12, 0 | 4.4e-13, 0 |
| near_singular_mrev | 72,302 | 4.2e-5, 15,560 | 1.8e-11, 0 |

(15,560 counts solutions; the 11,888 in the table above counts problems.)

## 3. Reading the results

- **"Fails > 1e-8" is not the same as "wrong".** Near-singular problems with κ > 1e-9 cannot be
  solved to 1e-8 by any double-precision solver: the inputs do not determine the answer that
  precisely. The conditioning-aware column (beyond max(1e-8, 10κ)) counts errors the inputs
  do not explain.
- **The threshold 10κ** allows for the solver's own rounding, a few ulps of each intermediate,
  on top of the one-ulp sensitivity κ. g-lam's error relative to κ, per solution
  (`validation/kappa_ratio.py`, `results/kappa_ratio.txt`):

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

  The median is 1.06 κ, so g-lam is at the floor of what the inputs determine. The largest
  ratios exceed 10: 64.5 κ in the extreme-TOF family, 31.6 κ on hyperbolic, 23.6 κ on
  zero-revolution. Outside the near-singular family no g-lam error exceeds 7.3e-10 (7.8e-11 before the fix), so these
  cases are below the 1e-8 floor of the criterion and are not failures. They do show that g-lam
  is not within 10 κ everywhere.
- **Speed is not measured here.** These sets run through the accuracy harness only. Timing is
  in `docs/benchmark_fairness.md` and `docs/scenarios.md`.

## 4. Targeted search for defects
The sets above sample the problem space; they do not aim at the solver's weak points.
`validation/hunt.py` does: both sides of every hand-picked threshold in the solver (offsets
1e-13 to 1e-1), combinations of hard features, retrograde transfers, and an adversarial search
that moves problems towards larger err/κ. Every problem is graded against a 50-digit
universal-variable reference. Run on 29 November 2026 (415,978 problems,
`results/hunt/hunt_summary_20261129.txt`), it found 8 unsolved problems, all in one corner, from
one defect. That defect is now fixed (`docs/failure_analysis.md` §4,
`results/hunt/hunt_fix_verification_20261129.txt`). Rerun on the fixed code with the same seed
(369,708 problems, `results/hunt/hunt_summary_fixed_20261129.txt`), it finds 0 failures. Its
threshold, combination and retrograde problems are the same as in the first run; the adversarial
phase is time-limited. One problem keeps an err/κ of 101 (multi-rev, σ = 0.03, error 1.6e-11),
as before (`docs/limitations.md` §3).

For 2.0 the search was extended and run again on new problems, last on the final code: 336,784 problems, 0 failures
([version_2.md](version_2.md) §8, `results/hunt/hunt_summary_v2_final_20261228.txt`).

## 5. Reproduce

```bash
pip install ".[test]"
python -m geelam.validate --n 20000                  # a quick version of all five families
PY=python zsh validation/run_construct.sh          # the full 2.6 million (~1.5-3 h on 8 cores)
zsh validation/run_accuracy_all.sh                 # every solver on every set -> results/accuracy_all_m2.csv
python validation/hunt.py --out DIR               # the targeted search (about 30 min on 8 cores)
```

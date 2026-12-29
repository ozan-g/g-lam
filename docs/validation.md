# Validation

**Question a reviewer will ask:** "How do you know the answers are right, everywhere?"

**Answer:** three independent lines of evidence, at three scales.

| evidence | scale | reference | document |
|---|---|---|---|
| Problems **constructed from known orbits** | 2.6 million problems (3.7 million solutions) | 50 digits, universal variables, plus a per-problem conditioning floor | this page |
| Classic benchmark sets (random, near-singular, out-of-domain) | 85,000 problems | two independent formulations (60 and 80 digits) that agree bit for bit | `docs/reference_independence.md`, `docs/generalisation.md` |
| Mission scenarios built from real orbits | 13 families, 21 sets | 50 or 60 digits | `docs/scenarios.md` |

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

g-lam is version 2.1 called through its C library; [results_v2_1.md](results_v2_1.md) says which versions of the others were used. Each cell gives the largest relative velocity
error, then (errors above 1e-8 or no answer / of these, beyond max(1e-8, 10κ)); no brackets means none. A cell without a number has problems without an answer. For multi-revolution
sets n counts problems, each with two solutions, and the worse of the two errors counts.

<!-- table validation -->
| set | n | g-lam 2.1 | EXCALI | ConfluentContour | Fastlambert (portable) | Izzo | ivLam2 | ivLam1 | Gooding | Arora (toolkit) | McElreath | Vallado | Battin | Avanzini | Gauss |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| zero | 1,000,000 | 1.2e-14 | 1.0e-13 | 3.6e-13 | 2.2e-14 | (19,845 / 19,845) | (16 / 16) | (24,222 / 24,222) | 1.9e-13 | (10,493 / 10,493) | (89,049 / 89,049) | (74,594 / 74,594) | (17,070 / 17,070) | (10,713 / 10,713) | (832,552 / 832,552) |
| hyperbolic | 200,000 | 1.2e-15 | 7.9e-14 | 2.6e-11 | 2.0e-14 | 1.0e-12 | (7,419 / 7,419) | (548 / 548) | 1.5e-13 | 9.5e+01 (8,258 / 8,258) | (2,929 / 2,929) | (167,572 / 167,572) | 2.0e+00 (37,217 / 37,217) | 2.5e-12 | (200,000 / 200,000) |
| tof_zero | 100,426 | 8.6e-15 | 1.6e-12 | 1.7e-12 | 1.0e-14 | (57,318 / 57,318) | 4.5e-11 | (95,686 / 95,686) | 7.3e-13 | (52,757 / 52,757) | (32,615 / 32,615) | (94,668 / 94,668) | (19,461 / 19,461) | (4,965 / 4,965) | (100,426 / 100,426) |
| near_singular_zero | 163,849 | 1.7e-13 | 1.7e-04 (47,623 / 0) | (49,254 / 518) | 1.8e-05 (1,538 / 0) | (68,266 / 25,301) | (108,673 / 97,529) | (118,079 / 106,935) | 2.5e-04 (47,242 / 0) | (118,272 / 118,272) | (143,022 / 134,933) | (129,039 / 124,048) | (111,854 / 107,327) | (72,014 / 26,863) | (149,464 / 149,464) |
| mrev | 1,000,000 | 7.3e-13 | 1.8e-09 | 1.6e-09 | — | 5.4e-10 | (122 / 122) | — | (341,722 / 341,722) | — | (1,472 / 1,472) | — | — | — | — |
| tof_mrev | 99,574 | 4.4e-13 | 2.5e-11 | 1.2e-07 (2,829 / 2,829) | — | 8.0e-12 | (16 / 16) | — | (99,573 / 99,573) | — | (15,212 / 15,212) | — | — | — | — |
| near_singular_mrev | 36,151 | 1.8e-11 | 1.2e-04 (13,583 / 0) | (15,466 / 6,282) | — | (14,652 / 690) | (29,984 / 25,591) | — | 1.9e+00 (24,935 / 19,515) | — | (29,654 / 26,999) | — | — | — | — |
<!-- end -->

"—": the solver has no multi-revolution mode, or (ivLam1) none was run.

Over all families, 2,600,000 problems with 3,735,725 solutions: g-lam answered every one, and **no error exceeds 1e-8**, also where the inputs would excuse it. Its largest is 1.8e-11.
Raw data: `results/v21/compare_accuracy.csv` (g-lam, EXCALI), `results/v2/` (the others), `results/v21/accuracy.txt` (g-lam in more detail).

**Earlier versions on the same problems:** 1.0 had 56,727 errors above 1e-8 on the near-singular families, all within 10κ, and a largest error of 4.8e-5.
2.0 had none, and the same largest error as 2.1 ([version_2.md](version_2.md) §1).

## 3. Reading the results

- **"Above 1e-8" is not the same as "wrong".** On a near-singular problem with κ > 1e-9 the rounded inputs do not determine the answer to 1e-8. The second count leaves such errors out.
- **Why 10κ and not κ:** it allows for the solver's own rounding, a few units in the last place of each intermediate result.
- **g-lam's error relative to κ**, per solution (`validation/kappa_ratio.py`, `results/v21/kappa_ratio.txt`):

<!-- table kappa -->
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
<!-- end -->

  The median is 1.00 κ: the typical error is what one rounding of one input causes. Some ratios exceed 10, up to 69 at extreme flight times; every error above 10κ is below 1.1e-15,
  so these are tiny errors on problems with a tiny κ.
- **Speed is not measured here:** [results_v2_1.md](results_v2_1.md) and [scenarios.md](scenarios.md).

## 4. Targeted search for defects

The sets above sample the problem space; they do not aim at the solver's weak points. `validation/hunt.py` does: both sides of every hand-picked threshold in the solver, combinations of
hard features, retrograde transfers, and an adversarial search that moves problems towards larger errors. Suspects are graded again with 150 digits or more.

| version | problems | result |
|---|---|---|
| before 1.0 | 415,978 | one defect, 8 unsolved problems; fixed |
| 2.0, during development | several hundred thousand | seven defects, one of them a wrong answer reported as solved; all fixed before release |
| 2.0, final | 336,784 | no failure |
| 2.1 | 11,087 | no failure; the short version of the search |

For 2.1 there is a wider net: 55 million random problems, ordinary and extreme, solved by 2.1 and 2.0. They agree to rounding (`validation/v21/against_v2.py`). What was found, and how it was
fixed: [failure_analysis.md](failure_analysis.md) §3.

## 5. Reproduce

```bash
pip install ".[test]"
python -m geelam.validate --n 20000                  # a quick version of all five families
PY=python zsh validation/run_construct.sh          # the full 2.6 million (~1.5-3 h on 8 cores)
zsh validation/v21/compare.sh acc                  # g-lam 2.1 and EXCALI on every set; the other solvers: validation/v2/campaign_accuracy.sh
python tools/doc_tables.py                         # the tables of this page
python validation/hunt.py --out DIR               # the targeted search (about 30 min on 8 cores)
```

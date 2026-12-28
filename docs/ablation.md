# Ablation: which component buys what

> **Measured with g-lam before 1.0.** Version 2.0 changed the solver core; the same
> tables for 2.0, next to 1.0 and every other solver, are in [results_v2.md](results_v2.md).

**Question a reviewer will ask:** "Why is it faster and more robust? Which of your changes is
responsible for which part of the gain?"

**Method.**
- Each g-lam component can be replaced by the conventional alternative with a compile-time
  switch (`GLAM_ABL_*` in `include/glam/glam.hpp`).
- All variants are linked into **one** binary (`build_abl.sh`, `src/bench/bench_abl.cpp`).
- They run on the same cases, interleaved in a freshly shuffled order in every repetition.
- Accuracy is measured against the 60-digit references; timing is the minimum over 9
  repetitions.

**Status:** [M]. Apple M2, one core, clang -O3 -mcpu=native, load average ≤ 4 during timing.
Raw data: `results/ablation_m2.csv`. Reproduce:

```
./build_abl.sh && zsh validation/run_ablation.sh
```

**Code version.** Measured on 26 November 2026 and not rerun since. Three later changes reach
the solve:
- the two accuracy fixes of the 1.0 campaign (velocity reconstruction at extreme radius ratios, a
  Newton correction near the parabola);
- the solver changes of the 1.0 API work (residual stop near the multi-rev minimum, scaling of
  extreme magnitudes, early exit for T ≤ Mπ);
- the near-parabolic derivative fix of 29 November (`docs/failure_analysis.md` §4).

They apply to every variant alike, and they are why the g-lam column here differs from
`docs/benchmark_fairness.md` §7 by a few ns. The conclusions below still hold, for these reasons:
- **Speed.** Measured old against new on the same sets:
  - the two 1.0 fixes cost 2–3 ns per solve, 6 ns near the parabola (`results/fix_cost_ab.txt`);
  - the 29 November fix changes g-lam's time by −6% to +2% under clang, at most +2.2% under GCC
    (`results/hunt/hunt_fix_verification_20261129.txt` §5).

  The components the conclusions rest on change the time by far more: S2 adds 15–528 ns, S1
  adds 32 ns on nearpara and 634 ns on nearsame, and R3 and R4 change it by 3.5× and up to 122×.
- **Accuracy.** Compare the full g-lam column of §2 with the current code on the same sets
  (verification file §3):
  - 8 of its 10 cells agree to the two digits printed;
  - near360 is now 3.4e-13 (3.6e-13 here) and mrev_nearsame1 1.2e-9 (9.4e-10 here);
  - there are 0 failures on every set, then and now.

  The 1.0 accuracy fixes act on extreme radius ratios and the 1 M constructed problems, which
  are not in this table.
- **What could move.** The differences of a few ns could shift by a similar amount in a rerun:
  S3 (−3 to −12 ns), S4 (+1 to +6 ns), and S1 on typical sets (−1 to −6 ns). So "S4 gives about
  5%" is the least certain statement here.
- **In 2.0** the switches still exist, but they act on the safeguarded solver only, which takes few problems there, and its
  stopping test has changed ([solver_design.md](solver_design.md) §4). A rerun on 2.0 would not reproduce these numbers.
- **Not re-measured.** The variants themselves. The −S1 variant (Izzo's T) also uses the
  rewritten derivative term.

## Components

| id | component of g-lam | replaced by (ablation) |
|---|---|---|
| **S1** | time of flight from T = ηK + G (closed-form K, series P(u)) | Izzo's T(x): Lancaster/Lagrange/Battin switching (kep3) |
| **S2** | starting guesses from the lookup tables (zero-rev x; multi-rev x_M and both branches) | Izzo's analytic starters; x_M by Halley from x = 0 |
| **S3** | cancellation-free geometry and velocities (λ from R1R2 + r1·r2, σ² = c/s, T1, ρ, sqrt(1 − ρ²), λy ∓ x, y + λx) | textbook λ = sqrt(1 − c/s), σ² = 1 − λ², plain velocity formulas |
| **S4** | single-step fast path (accept the first quartic step without loop bookkeeping) | general safeguarded loop for every solve |
| **R1** | bracket safeguard on 1 + x (steps leaving the bracket become bisections) | plain Householder steps |
| **R2** | stopping test scaled by the distance to the branch ends, with a tight tolerance in edge zones | absolute \|Δx\| < 1e-4 everywhere |
| **R3** | compact table coordinates covering the whole domain (c = (T1/T)^(1/3) → 0 as T → ∞, with the correct asymptote) | table with a hard edge at T = 100·T1, clamped beyond |
| **R4** | T_min(M) > Mπ in `solve_all` (cap M ≤ floor(T/π), stop at the first infeasible M; `docs/tmin_bound.md`) | try every M up to Mmax |

## 1. Speed
Values are ns per solve; Δ is the change when the component is removed (+ means g-lam is
faster with it).

| set | g-lam | −S1 | −S2 | −S3 | −S4 | −S1…S4 (all off) |
|---|---|---|---|---|---|---|
| main | 108.3 | 103.9 (−4.4) | 180.7 (**+72.4**) | 101.0 (−7.3) | 114.6 (+6.3) | 160.3 |
| hyperbolic | 94.8 | 93.5 (−1.3) | 132.7 (**+37.9**) | 90.9 (−3.9) | 99.7 (+4.9) | 112.5 |
| nearpara | 100.1 | 131.9 (**+31.8**) | 119.7 (+19.6) | 95.8 (−4.3) | 105.8 (+5.7) | 155.0 |
| longtof | 92.8 | 94.8 (+2.0) | 330.9 (**+238**) | 89.1 (−3.7) | 96.7 (+3.9) | 333.1 |
| near180 | 108.6 | 103.1 (−5.5) | 176.9 (**+68.3**) | 102.4 (−6.2) | 114.4 (+5.8) | 154.0 |
| near0 | 106.3 | 104.0 (−2.3) | 178.0 (**+71.7**) | 102.2 (−4.1) | 112.3 (+6.0) | 160.4 |
| near360 | 97.8 | 98.8 (+1.0) | 168.6 (**+70.8**) | 95.1 (−2.7) | 102.1 (+4.3) | 153.9 |
| nearsame | 163.0 | 796.5 (**+634**) | 178.4 (+15.4) | 163.5 (+0.5) | 165.6 (+2.6) | 818.4 |
| M = 1 (both solutions) | 270.4 | 285.3 (+14.9) | 798.4 (**+528**) | 258.6 (−11.8) | 262.5 (−7.9) | 822.4 |
| M = 5 | 238.6 | 245.0 (+6.4) | 739.1 (**+501**) | 226.6 (−12.0) | 240.2 (+1.6) | 791.7 |
| M = 100 | 238.4 | 244.2 (+5.8) | 741.6 (**+503**) | 226.8 (−11.6) | 239.6 (+1.2) | 852.0 |
| M = 100000 | 238.2 | 244.1 (+5.9) | 440.1 (**+202**) | 226.1 (−12.1) | 239.0 (+0.8) | 419.3 |

Iterations per solve (main set): g-lam 1.001; without S2, 2.17. Without S2 on longtof: 4.9
(max 9). Without S2 on M = 1: 13.4 (sum over x_M and both branches; g-lam needs 3.3).

**What the speed comes from:**
1. **S2, the lookup-table guesses, is the dominant speed component.** It removes 40% of the
   time per solve on typical cases, 72% on long times of flight and 66% on multi-revolution
   problems. It is the reason one iteration suffices.
2. **S1, the T = ηK + G formula, is not a speed gain on typical cases.** Izzo's T is 4 ns
   faster there. It gains speed near the parabola (−24%) and on multi-revolution (−5%). Its
   main value is accuracy and robustness (§2).
3. **S3, the cancellation-free geometry, costs speed** (about 3–12 ns) and is paid for by
   accuracy (§2).
4. **S4, the fast path**, gives about 5% on zero-revolution problems.

**Sanity check:** with S1–S4 all off, g-lam runs at 160 ns on the main set, close to our Izzo
port's 151 ns in the same harness (`results/baselines_m2.md`). Izzo's looser stopping tolerance of
1e-5 accounts for the difference. So the four components account for the whole gap to Izzo.

## 2. Accuracy and failures
Values are max relative velocity error, with failures (> 1e-8 or no solution) in brackets.
Only the components that change anything are shown; **R1, R3 and R4 changed no accuracy figure
on any set.**

| set | g-lam | −S1 | −S3 | −R2 |
|---|---|---|---|---|
| main | 1.1e-14 | 4.9e-13 | 3.6e-13 | 1.1e-14 |
| hyperbolic | 2.9e-15 | 1.1e-13 | 4.2e-13 | 2.9e-15 |
| nearpara | 1.7e-14 | 8.7e-13 | 3.6e-13 | 1.7e-14 |
| near180 | 1.2e-12 | 1.2e-12 | **1.3e-10** | 1.2e-12 |
| near0 | 4.0e-13 | 3.4e-12 | **4.1e-10** | 4.0e-13 |
| near360 | 3.6e-13 | 6.2e-13 | **5.9e-11** | 3.6e-13 |
| nearsame | 1.6e-9 (0) | **6.4e-2 (365 failures)** | 1.9e-8 (**19**) | 1.6e-9 (0) |
| M = 1 | 6.0e-14 | 6.0e-14 | 3.4e-12 | 6.0e-14 |
| M = 1, x near ±1 (mrev_far1) | 5.3e-15 | 5.3e-15 | 4.4e-14 | **5.0e-12** |
| M = 1, nearly coincident endpoints | 9.4e-10 (0) | 6.6e-9 (0) | 1.7e-8 (**9**) | 9.4e-10 (0) |

- **S1** gives 20–40× accuracy on typical sets. It is also what makes nearly coincident
  endpoints solvable at all: 365 of 5,000 fail without it, and those take 12 iterations
  instead of 2.
- **S3** gives 100–1000× accuracy near 0°, 180° and 360°, and removes the remaining
  nearly-coincident failures.
- **R2** gives 1000× accuracy on multi-rev solutions close to x = ±1. It also has a cost,
  shown in the next table.

## 3. Robustness components

| component | effect when removed |
|---|---|
| **R3** compact domain | longtof: 92.8 → **321 ns** (3.5×), iterations 1.0 → 4.2 (max 6). No failures: the safeguarded iteration still converges, just slowly. A table with a hard domain edge behaves like this ablation; ivLam1, whose zero-rev table ends at a finite T, instead *fails* on 65% of the long-TOF set. |
| **R4** T_min > Mπ in `solve_all` | Identical solutions (25,036 / 29,706 / 29,706). Time per call (Mmax = 10 / 100 / 1000): 587 → 1,228 ns (2.1×); 694 → 8,712 ns (12.6×); 693 → **84,364 ns (122×)**. The cost of `solve_all` becomes independent of Mmax. |
| **R2** stop scaling and edge tolerance | Gains (above): 1000× accuracy near x = ±1. Costs: on M = 1 the edge-zone tightening costs 26 ns (270 → 244 ns without it) with no accuracy change on that set; on nearsame it costs 23 ns. On hyperbolic, removing it *slows* g-lam (95 → 125 ns), because the relative scale max(1, x) is what lets large-x cases stop after one step. **[O]** A narrower edge-zone trigger could recover the multi-rev cost. |
| **R1** bracket | **No measurable effect on any test set** in accuracy, failures or speed (within 1 ns). On nearsame the iteration maximum rises from 6 to 13 without it, so the safeguard does act there, but the plain steps still converged. R1 is insurance. It costs nothing measurable. In the out-of-domain study it contained two since-fixed g-lam defects: without it, 16 → 72 and 0 → 1072 failures. After the fixes it is not needed on any measured set (`docs/generalisation.md` §5). |

## 4. Summary for a reviewer
| claim | evidence |
|---|---|
| The speed comes from the guess tables (S2), plus about 5% from the fast path (S4) | §1: −S2 costs +38 to +528 ns on every set; −S4 costs +1 to +6 ns |
| The new TOF formula (S1) buys accuracy and robustness, and speed only near the parabola and in multi-rev | §1–2 |
| The cancellation-free geometry (S3) trades 3–12 ns for 100–1000× accuracy at 0°, 180°, 360° | §1–2 |
| Long-TOF robustness comes from the compact table coordinates (R3) | §3 |
| `solve_all` cost independent of Mmax comes from the T_min > Mπ bound (R4) | §3; the bound is classical, `docs/tmin_bound.md` |
| The bracket (R1) is not needed on any measured set | §3; it is insurance |

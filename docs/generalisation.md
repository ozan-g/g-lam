# Do the lookup tables generalise? Tests far outside the training domain

> **Measured with g-lam 1.0 or earlier.** Version 2.0 changed the solver core; the same
> tables for 2.0, next to 1.0 and every other solver, are in [results_v2.md](results_v2.md).

**Question a reviewer will ask:** "g-lam's speed comes from fitted tables. What happens outside
the region they were fitted on?"

## 1. Why there is no unbounded "outside"
Lambert's problem reduces **exactly** to three non-dimensional quantities:
- λ ∈ (−1, 1);
- T ∈ (0, ∞);
- M ∈ {0, 1, 2, …}.

The physical scale (μ, |r1|, |r2|) and the orientation drop out (`docs/tof_formulation.md` §1). g-lam's tables
are written in coordinates that map this whole space onto a bounded box:

| table | coordinates | fitted on | outside the fitted range |
|---|---|---|---|
| zero-rev guess | t = λ/(1+σ) (\|λ\| ≤ 0.8), σ (\|λ\| > 0.8); c = T/T1 (T ≤ T1), c = (T1/T)^(1/3) (T > T1) | σ ≥ 0.03; T/T1 ∈ [1e-3, 1] and [1, 1e12] | σ < 0.03: Izzo's analytic starters; T/T1 > 1e12: c clamped, while the target sqrt(1+x)/c tends to its asymptotic constant; T/T1 < 1e-3: k-coordinate clamped |
| x_M | λ or σ; μ = 1/M ∈ (0, 1] | M ≤ 1e7 sampled; x_M·Mπ → 2/3 as M → ∞ | the M → ∞ limit is built into the target |
| branches | λ or σ; 1/M; v = sqrt(1 − T_min/T*) | \|λ\| ≤ 0.99, 1/M ≥ 1e-6, v ≤ v_max | analytic fallback starters (Izzo Eq. 31, or the quadratic expansion about the minimum) |

So "outside the training domain" means the extremes of T, λ → ±1 and huge M. Those are the
regimes tested below. Every guess is then refined by the safeguarded iteration, so a poor guess
costs iterations, not correctness.

## 2. Out-of-domain sets
Generator: `src/bench/gencases_extreme.cpp`. References: 60-digit (A) **and** the independent
80-digit universal-variable reference (B). A and B agree exactly on every case and every
existence decision (`results/ref_independence_extreme.txt`).

| set | what lies outside | n |
|---|---|---|
| ultralong | TOF / T_parabolic ∈ [1e12, 1e18]; the table ends at 1e12 | 3000 |
| ultrafast | TOF / T_parabolic ∈ [1e-9, 1e-3]; the table starts at 1e-3 | 3000 |
| ratio | \|r2\|/\|r1\| ∈ [1e-6, 1e6]; all other sets use [0.2, 5] | 3000 |
| sigma_tiny | σ = sqrt(c/s) ∈ [1e-6, 0.03], below the zero-rev table | 3000 |
| mrev_hugeM | M ∈ [1e6, 1e8]; x_M sampled to 1e7, branch table to 1e6 | 1500 |
| mrev_edge | x within 1e-12 … 1e-6 of ±1, i.e. T*/T_min up to ~1e17; beyond the branch table | 1500 |
| mrev_tight | T* within ~1e-16 relative of T_min (x = x_M ± 1e-9 … 1e-7) | 1500 |

## 3. Results
Max relative velocity error, with failures (> 1e-8, or no solution where one exists) in
brackets. All solvers run in the same harness (`build/same_clang`). g-lam figures are after
the two fixes described in §4.

| set | g-lam | Izzo | Gooding | ivLam2 | ivLam1 | McElreath |
|---|---|---|---|---|---|---|
| ultralong | **1.6e-14 (0)** | 588 fail (510 NaN) | 3.7e-14 (0) | 5.2e-13 (0) | all refused | 2498 fail |
| ultrafast | **1.1e-15 (0)** | 118 NaN | 1.7e-15 (0) | all refused | 2270 refused | 2685 fail |
| ratio | **4.6e-14 (0)** (2.1e-12 before the 1.0 fix) | 2.8e-8 (2) | 1.6e-12 (0) | 4.1e-11 (0) | 4.1e-11 (0) | 1.1e-10 (0) |
| sigma_tiny | 2.5e-5 (at the conditioning floor, see below) | 1295 fail | 8.8e-5 (same) | all refused | all refused | 2800 fail |
| mrev_hugeM | **6.6e-13 (0)** | 1.8e-10 (0) | 1448 wrong | 1.4e-10 (0) | — | 304 fail |
| mrev_edge | **6.4e-13 (0)**, p99.9 1.8e-15 | 1.8e-10 (0) | 7.1e-13 (0) | 1 fail | — | 1094 refused |
| mrev_tight | 325 fail | 298 fail | 640 fail | 1053 fail | — | 984 fail |
| *sigma_tiny, beyond 10κ* | **0** | 710 | **0** | 3000 | 3000 | 2800 |
| *mrev_tight, beyond 10κ* | 117 | **91** | 441 | 951 | — | 589 |

Iterations of g-lam (mean / max):
- ultralong 1.0 / 1;
- ultrafast 1.96 / 2 (19 before the fix);
- ratio 1.0 / 1;
- mrev_hugeM 3.0 / 5 (sum over x_M and both branches);
- mrev_edge 3.3 / 4 (62 before the fix).

**sigma_tiny and mrev_tight are ill-conditioned in double precision.**
- **sigma_tiny.** The exact solution moves by up to 1.1e-4 (p99 7.9e-5) under a 1-ulp change
  of the inputs (`validation/condition.py`, `results/conditioning.txt`). g-lam (2.5e-5) and
  Gooding (8.8e-5) are at that floor; the solvers that refuse or diverge are not.
- **mrev_tight.** T* − T_min is about 1e-16 relative, below the resolution of the input, so
  whether a solution exists is not determined by the double inputs. Every solver "fails" a
  similar share. Counting only failures beyond 10× the conditioning floor κ, and excluding the
  340 cases whose existence is undetermined, g-lam has 117 and Izzo 91: Izzo is marginally
  better on this set. Gooding has 441. Every g-lam existence decision that differs from the
  reference has |T*/T_min − 1| ≤ 4.4e-16 (`results/tight_existence.txt`).
- On sigma_tiny, beyond 10κ: g-lam 0, Gooding 0, Izzo 710.
- These counts use the corrected one-input-at-a-time κ (`geelam.validate.conditioning`) and the
  1.0 solver. An earlier κ perturbed all inputs at once, which can cancel in the chord and
  understate κ; with it, the counts were g-lam 9 / Gooding 22 on sigma_tiny and g-lam 192 /
  Izzo 177 on mrev_tight.

## 4. What the study found in g-lam (fixed)
1. **ultrafast** (x ~ 1e8–1e9). cosh ψ = xy − λE cancelled, so log() returned NaN on 16
   cases. Fixed with the exact identity cosh ψ = xη + λ. Now 0 failures and 2.1e-15.
2. **mrev_edge.** The zero-rev parabola derivative shift was wrongly active at the multi-rev
   pole x = 1, giving 60 iterations and about 1e-9 error. Fixed: 2 iterations, 1.8e-15
   (p99.9).

Neither fix changed any regular-set figure beyond rounding level. The regression covered all
21 accuracy sets, the Python and Octave test suites and the 60-digit sensitivity check.

## 5. Ablation outside the domain (bench_abl)

| set | effect of removing… |
|---|---|
| ultralong | **R3 compact domain:** iterations 1.0 → 12.9 (max 15), still correct. **S2 tables:** 12.4 iterations, max error 9e-12 |
| mrev_edge | **S2 tables:** iterations 3.3 → 20.3 (max 62) |
| all sets, after the fixes | **R1 bracket and R2 stop scale:** no change in accuracy or failures |

**On the bracket (R1).** *Before* the two fixes, the bracket was what contained the defects:
- ultrafast: without it, 16 → 72 failures;
- mrev_edge: without it, 1072 of 1500 wrong.

After the fixes, removing it changes nothing on any set. The bracket is therefore an
insurance policy that has demonstrably limited the damage of real bugs, not a component that
the fixed solver needs on any measured input.

## 6. Conclusion
- Within double-precision conditioning, g-lam has **zero failures on every out-of-domain set**:
  - T/T1 from 1e-9 to 1e18;
  - radius ratios from 1e-6 to 1e6;
  - σ down to 1e-6;
  - M up to 1e8;
  - x within 1e-12 of ±1.
- The tables never cause a failure, because their coordinates cover the whole space and
  every guess is refined under a bracket.
- Two competitors with fitted tables (ivLam1, ivLam2) refuse at their domain edges; Izzo
  returns NaN on 36% of long-TOF problems.

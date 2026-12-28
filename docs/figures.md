# Figures

All figures show g-lam 2.0 (December 2026). Four also show g-lam 1.0, in pale blue. Its marks come from the 1.0 campaign
(`results/timing_same_m2.csv`, `results/accuracy_all_m2.csv`): the same machine, problem sets and test programs, but an earlier
session, not side by side with 2.0. The numbers behind them, next to 1.0: [results_v2.md](results_v2.md).

Every figure is drawn from the raw result files by `tools/make_figures.py`, so any reader can
regenerate them (`python tools/make_figures.py`, needs matplotlib). The timing figures are from
one Apple M2 performance core, clang 21 `-O3`; the GCC timings are in
[results_v2.md](results_v2.md) §1. Each figure is also available as SVG.

![g-lam 2.0 at a glance](figures/at_a_glance.png)

## Robustness

![Failures on 2.6 million constructed problems](figures/robustness.png)

A failure is an error beyond max(1e-8, 10 κ), where κ is the error a 1-ulp change of one input
causes, or no answer. Solvers without a multi-revolution mode were given only the 1.46 M
zero-revolution problems. Source: `results/v2/accuracy_all_m2.csv`. EXCALI (orange, Abdelkhalik lab 2026),
ConfluentContour (same lab) and Fastlambert (Lundeen Cahilly, 2026) come from the survey harness, run on the same problems
(`results/v2/survey_acc.csv`).

## g-lam and EXCALI

![g-lam and EXCALI on the constructed problems](figures/vs_excali.png)

The two solvers with no failure on all 2.6 M constructed problems, head to head. (Fastlambert has none either, on the 1.46 M
zero-revolution problems it can solve.) On the stress sets EXCALI fails some problems in 2 of 29
([results_v2.md](results_v2.md) §4). Left: time per call on every timing set
(EXCALI's time divided by g-lam's). Right: the 99.9th percentile and worst velocity error on each
constructed family. Sources: `results/v2/timing_same_m2.csv` (g-lam),
`results/v2/survey_time.csv` (EXCALI; same flags and machine), `results/v2/survey_acc.csv`.

![Speed against robustness](figures/speed_vs_failures.png)

The x-axis is the time per solve on the typical zero-revolution set; the y-axis is the failure
share from the robustness figure. Pale blue: g-lam 1.0, also without failures.

## Speed

![Speed by problem set](figures/speed_by_set.png)

On each set, g-lam 2.0 (blue dot; pale blue bar: 1.0) is compared with the fastest other solver that has no failure on
that set's accuracy sample (grey, or orange where that is EXCALI). A hollow circle marks a faster solver that only gets there by
failing or declining problems (ivLam1 declines 65–69% of the long-TOF and r2 ≈ r1 problems).
g-lam is the fastest such solver on all 14 sets. Sources: `results/v2/timing_same_m2.csv`,
`results/v2/survey_time.csv` and the accuracy files above.

![Multi-revolution scaling](figures/multirev.png)

## Accuracy: 1.0 and 2.0

![Largest error of g-lam 1.0 and 2.0 on each constructed family](figures/accuracy_v1_v2.png)

The largest velocity error on each family of constructed problems. It fell on six of the seven; on ordinary zero-revolution
problems it rose from 5.0e-14 to 8.4e-14. The errors of 1.0 above 1e-8 were all within 10 κ, so they were not counted as failures.
Sources: `results/accuracy_all_m2.csv` (1.0), `results/v2/accuracy_all_m2.csv` (2.0). One value of 1.0 is not from that file: the
last fix before the 1.0 release changed the multi-revolution maximum from 7.8e-11 to 7.3e-10, and the released value is drawn
(`results/hunt/hunt_fix_verification_20261129.txt`).

## Accuracy against the conditioning floor

![Error divided by the conditioning floor](figures/error_vs_floor.png)

Source: `results/v2/kappa_ratio.txt`. The worst case, 69 κ, is an extreme time of flight where
the error is still below 1e-14.

## Derivatives

![Derivatives: time and failures](figures/derivatives.png)

Sources: `results/v2/timing_extra_m2.txt`, `results/v2/sensitivities.txt`; details in
[sensitivities.md](sensitivities.md).

# Figures

Every figure is drawn from the raw result files by `tools/make_figures.py`, so any reader can
regenerate them (`python tools/make_figures.py`, needs matplotlib). The timing figures are from
one Apple M2 performance core, clang 21 `-O3`; the GCC timings are in
[benchmark_fairness.md](benchmark_fairness.md) §7. Each figure is also available as SVG.

![g-lam 1.0 at a glance](figures/at_a_glance.png)

## Robustness

![Failures on 2.6 million constructed problems](figures/robustness.png)

A failure is an error beyond max(1e-8, 10 κ), where κ is the error a 1-ulp change of one input
causes, or no answer. Solvers without a multi-revolution mode were given only the 1.46 M
zero-revolution problems. Source: `results/accuracy_all_m2.csv`; details in
[validation.md](validation.md) §2. EXCALI (orange, Abdelkhalik lab 2026) was added from the solver
survey, run on the same 2.6 M problems with the same harness (`results/survey/acc_val.csv`,
[solver_survey.md](solver_survey.md) §3.2).

## g-lam and EXCALI

![g-lam and EXCALI, the two solvers with no failures](figures/vs_excali.png)

The two solvers with no failures, head to head. Left: time per call on every timing set
(EXCALI's time divided by g-lam's). Right: the 99.9th percentile and worst velocity error on each
constructed family. Sources: `results/timing_same_m2.csv` (g-lam), `results/survey/time.csv`
(EXCALI; same harness, flags and machine, the solvers common to both timing runs agree within
2.6%), `results/survey/acc_val.csv`.

![Speed against robustness](figures/speed_vs_failures.png)

The x-axis is the time per solve on the typical zero-revolution set; the y-axis is the failure
share from the previous figure.

## Speed

![Speed by problem set](figures/speed_by_set.png)

On each set, g-lam (blue) is compared with the fastest other solver that has no failure on
that set's accuracy sample (grey, or orange where that is EXCALI). A hollow circle marks a faster solver that only gets there by
failing or declining problems (ivLam1 declines 65–69% of the long-TOF and r2 ≈ r1 problems).
Under clang, ivLam1 is 2–10% faster on three zero-revolution sets; under GCC, g-lam is the
fastest such solver on all 14 sets. Sources: `results/timing_same_m2.csv`,
`results/accuracy_all_m2.csv`.

![Multi-revolution scaling](figures/multirev.png)

## Accuracy against the conditioning floor

![Error divided by the conditioning floor](figures/error_vs_floor.png)

Source: `results/kappa_ratio.txt`. The worst case, 64.5 κ, is an extreme time of flight where
the absolute error is still 7.3e-13.

## Derivatives

![Derivatives: time and failures](figures/derivatives.png)

Sources: `results/timing_extra_m2.txt`, `results/sensitivities_validation.txt`; details in
[sensitivities.md](sensitivities.md).

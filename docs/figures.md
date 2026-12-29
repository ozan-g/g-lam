# Figures

All figures show g-lam 2.1 (December 2026) called through its C library, labelled g-lam2. The numbers behind them, the versions of the other solvers
and what was not tested: [results_v2_1.md](results_v2_1.md). The C++ headers and MATLAB still have the speed of 2.0, a separate column there.

Every figure is drawn from the raw result files by `tools/make_figures.py`, so any reader can
regenerate them (`python tools/make_figures.py`, needs matplotlib). The timing figures are from
one Apple M2 performance core, every solver in the same run (`validation/v21/compare.sh`), each with its best median of up to three program layouts. Each figure is also available as SVG.

![g-lam 2.1 at a glance](figures/at_a_glance.png)

## Robustness

![Failures on 2.6 million constructed problems](figures/robustness.png)

A failure is an error beyond max(1e-8, 10 κ), where κ is the error a 1-ulp change of one input
causes, or no answer. Solvers without a multi-revolution mode were given only the 1.46 M
zero-revolution problems. Source: `results/v2/accuracy_all_m2.csv`. ConfluentContour and Fastlambert (Lundeen Cahilly, 2026): `results/v2/survey_acc.csv`; g-lam 2.1 and
EXCALI (orange, Abdelkhalik lab, version of 22 December 2026): `results/v21/compare_accuracy.csv`. Where the label says port, the program tested is a translation, not the
authors' own ([benchmark_fairness.md](benchmark_fairness.md)); why each solver fails: [failure_analysis.md](failure_analysis.md).

## g-lam and EXCALI

![g-lam and EXCALI on the constructed problems](figures/vs_excali.png)

The two solvers with no failure on all 2.6 M constructed problems, head to head. (Fastlambert has none either, on the 1.46 M
zero-revolution problems it can solve.) On the stress sets EXCALI fails some problems in 3 of 29
([results_v2_1.md](results_v2_1.md) §2). Left: time on every timing set
(EXCALI's time divided by g-lam's). For multiple revolutions EXCALI needs one call per solution; the first ratio is against g-lam called the same way (hollow), the
one in brackets against its single call for both. Right: the 99.9th percentile and worst velocity error on each
constructed family. Sources: `results/v21/compare_time_*.csv`, `results/v21/compare_accuracy.csv`.

![Speed against robustness](figures/speed_vs_failures.png)

The x-axis is the time per solve on the typical zero-revolution set; the y-axis is the failure
share from the robustness figure. Fastlambert is shown by its portable version: the AVX-512 batch version its author recommends cannot run on this machine.

## Speed

![Speed by problem set](figures/speed_by_set.png)

On each set, g-lam (blue) is compared with the fastest other solver that has no failure on
that set's accuracy sample (grey, or orange where that is EXCALI). A hollow circle marks the fastest other solver outright where it
fails or declines problems (ivLam1 declines 65–69% of the long-TOF and r2 ≈ r1 problems).
g-lam is the fastest such solver on all 14 sets. Sources: `results/v21/compare_time_*.csv` and the accuracy files above.

![Multi-revolution scaling](figures/multirev.png)

## Accuracy against the conditioning floor

![Error divided by the conditioning floor](figures/error_vs_floor.png)

Source: `results/v21/kappa_ratio.txt`. The worst case, 69 κ, is an extreme time of flight where
the error is still about 1e-15.

## Derivatives

![Derivatives: time and failures](figures/derivatives.png)

The derivative code is that of 2.0. ivLam2 declines very short chords by design, which is most of its near-singular count, and was built with
gfortran instead of its author's Intel compiler. Sources: `results/v2/timing_extra_m2.txt`, `results/v2/sensitivities.txt`; details in
[sensitivities.md](sensitivities.md).

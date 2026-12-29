# Why the other solvers fail: root causes

**Question a reviewer will ask:** "You report failures for the other solvers. Are they real,
or artefacts of your harness?"

For most failure counts in our tables we identified the mechanism. Current totals: [results_v2_1.md](results_v2_1.md) §2.
- **Categories** come from `bench_same why` and `mwhy` (`results/failure_categories_m2.txt`):
  - **refused**: the solver returned an error status;
  - **nonfinite**: it returned NaN or Inf without signalling an error;
  - **wrong**: it returned a finite answer more than 1e-8 from the 60-digit reference.
- **Mechanisms** were traced with `src/bench/diag_fail.cpp` and single-case traces.
- **Status:** [M] for counts. Mechanisms are [M] where traced and [A] where inferred from the
  solver's own documented limits.

## 1. Summary by solver

| solver | where it fails (zero-rev, of 5000 or 3000) | category | mechanism |
|---|---|---|---|
| **Izzo 2015** (kep3/pykep) | longtof 1789 (36%), ultralong 510 + 78 | **nonfinite** (silent NaN) | **[M] traced.** Starting guess x₀ = −(T−T00)/(T−T00+4) gives 1+x ∝ 1/T, but the true asymptote is 1+x ∝ T^(−2/3). The unsafeguarded Householder step from this poor guess jumps past x = −1. In x2tof the Lancaster branch then takes acos or log of an argument outside its domain (traced: g = x·z − λE = −1.0000009 at iteration 1). All 1789 NaN cases follow this path. |
| | nearsame 393 wrong, 58 at the 15-iteration cap; sigma_tiny 1244 | wrong | **[M]** The Lancaster/Lagrange TOF expressions cancel catastrophically as λ → ±1. Izzo's T(x) has a relative error of up to 1.7e8 there (`docs/tof_formulation.md`), so the iteration converges to a wrong root or stalls. |
| | ultrafast 118 | nonfinite | **[A]** Same overshoot mechanism at the hyperbolic extreme (x ~ 1e8–1e9). |
| **ivLam2** (Russell 2022) | nearsame 3457 (69%), sigma_tiny 3000, ultrafast 3000 | **refused** | **[M] by its own codes.** info = −1 means "tau out of bounds, r1 ≈ r2 singularity" (nearsame, sigma_tiny). info = −2 means "TOF too small on the zero rev, i.e. too hyperbolic, violates the interpolation domain" (ultrafast: TOF below 1e-3 of the parabolic time). These are designed refusals at the edges of its fitted domain, and are reported honestly by the code. |
| | multi-rev near the minimum time: 951 / 930 of 1500 | refused (existence) | **[A]** It reports info = 5, "TOF too low or extremely close to the bottom of the curve", for cases that do have solutions. The double-root region near T_min is treated as "no solution". |
| **ivLam1** (Russell 2019, hi-res) | longtof 3250 (65%), ultralong 3000 | refused | **[A]** Its zero-rev interpolation domain ends at a finite TOF; beyond it the solver returns an error instead of extrapolating. The same holds at the hyperbolic end (ultrafast 2270). |
| | nearsame 3457 | refused | **[A]** Same singular-geometry guard as ivLam2. |
| **Gooding 1990** | multi-rev M ≥ 100: 1715 / 883 / 952 / 959 wrong; hugeM 1445 | **wrong** | **[M] by experiment.** The iteration count is fixed at 3 Halley steps, which is too few from this starting guess at large M: with 12 steps and nothing else changed, M = 100 and 1000 have no failures. At M ≥ 10,000 the 2π-per-revolution loop that recovers M from the total angle also loses digits: 12 steps still leave 221 and 959 failures, and passing M directly as well leaves none at any M up to 100,000. The counts here are for the original algorithm. Zero-rev Gooding is robust everywhere: one wrong case on nearsame, and the only failures on sigma_tiny are within that set's conditioning floor (§2). |
| **McElreath 2025** | hyperbolic 1115, nearpara 1127, nearsame 2525, ultralong 2498, ultrafast 2450; multi-rev near minimum 866 | mostly **refused** (non-convergence within 35 iterations) | **[A]** The complex-variable formulation puts hyperbolic transfers on the imaginary axis. Near the parabola (x = 0, where the real and imaginary axes meet) and at the extremes, the cubic Householder update with its three nested fallbacks does not settle within the iteration cap. This is lamberthub's version of the method, ported to C++; the authors' own code was not run. The fidelity check (docs/benchmark_fairness.md §3) shows lamberthub's Python behaves much the same, except on nearly coincident endpoints, where the port fails more often. |
| **Vallado (lambertuniv)** | hyperbolic 3557, longtof 2217, ultralong/ultrafast all, near0 856 | **refused** | **[A]** The bisection bounds are fixed at psi ∈ [−16π², 4π²]. Strongly hyperbolic solutions lie below −16π², and very long TOFs need psi within a hair of 4π². The Earth-tuned starting value is also far off outside LEO-like TOFs. Within its intended range (the main set in LEO units), 8% failures. |
| **Battin (Vallado's lambertbattin)** | near0 599, near360 394, near180 401, hyperbolic 1398 | **wrong** | **[A]** Velocities come from `lambhodograph`, which picks the sign of the radial component by a test that degenerates when sin(Δν) → 0 (0°, 180°, 360°), and the hyperbolic continued fraction converges slowly. Successive substitution also stops at a fixed 1e-10 on x, which explains the 1e-12–1e-9 errors on typical cases. |
| **Avanzini 2008** | near0/near360 ~700, nearsame 2318 | refused or wrong | **[A]** The transverse-eccentricity parameterisation degenerates when the chord direction aligns with r1 (near 0° and 360°), and the secant method on log(TOF) then stalls. |
| **Gauss 1809** | nearly everything except short arcs | refused | **[P]** Gauss's method is valid only for small transfer angles (the series X(x) diverges). It succeeds on the GEO short-arc scenario, as expected. |
| **Arora–Russell 2013** (toolkit port) | ultralong 3000 refused; ultrafast 2414 wrong; near180 30 wrong | refused or wrong | **[A]** The toolkit port's solver bounds and tolerances; it is not the authors' own code. Errors of 1e-11 to 1e-6 on near-180° cases come from the cosine-transformation variable's conditioning there. |
| **EXCALI** (5eea3af, 22 December 2026) | ultrafast 697; multi-rev within ~1e-16 of the minimum time 586; hunt_nearpar 46 | wrong or refused | **[O]** Not traced. The last two sets are ill-posed or were collected by searching for weak points of g-lam. On ultrafast its version of 27 November had none. |
| **ConfluentContour** | ultrafast 1287, sigma_tiny 326, nearly coincident multi-rev 89 / 138, multi-rev within ~1e-16 of the minimum 462, hugeM 34 | wrong or refused | **[O]** Not traced. |
| **Fastlambert** (portable mode) | hunt_nearpar 46, sigma_tiny 6, nearsame 3 | wrong or refused | **[O]** Not traced. All three have nearly coincident endpoints. |

Counts are per set, beyond the conditioning floor for the last three rows (§2).

## 2. Failures that are not failures: the conditioning floor
Some sets are close to *ill-posed in double precision*: the exact answer itself moves by more
than 1e-8 when the inputs change by one rounding.
- `validation/condition.py` measures, per case, κ: the largest relative change of the exact
  (60-digit) solution under three random relative input perturbations of ±1.1e-16.
- No double-precision solver can be held to an accuracy better than κ.

| set | median κ | p99 κ | max κ | consequence |
|---|---|---|---|---|
| nearsame | 1.5e-13 | 2.2e-9 | 6.9e-9 | errors of a few 1e-9 (EXCALI, ConfluentContour) are at the floor |
| near180 | 7.3e-15 | 3.0e-13 | 6.3e-12 | Gooding (1.2e-12), EXCALI and ConfluentContour (4.7e-12) are at the floor |
| x_sigma_tiny (chord 1e-12 … 1e-3 of the radius) | 1.8e-10 | **7.9e-5** | 1.1e-4 | the 930 errors of Gooding and the 612 of EXCALI above 1e-8 are at or below 10κ |
| mrev_nearmin1 / 10 | 5.4e-12 / 4.0e-12 | 1.1e-9 / 2.5e-9 | 2.7e-9 / 3.0e-8 | errors of 1e-9 to 1e-7 near the minimum time are within a few κ |
| mrev_nearsame1 | 2.3e-13 | 1.5e-9 | 5.2e-9 | as nearsame |

An error at the floor says the inputs are not good enough, not that the solver is bad. A solver can still be better than the floor, because the floor is about inputs that
might have been rounded while the solver is asked about the inputs as they are. Since 2.0 g-lam is: its largest error on these sets is 6.8e-12
([ablation.md](ablation.md) §3 shows which parts do it).

The harness reports a second failure count, err > max(1e-8, 10κ) ("fails>10k"), whenever a
conditioning file is given (`bench_same acc <cases> <ref> <cond>`).

## 3. g-lam's own defects

All were found by our own checks, all are fixed, and each has a unit test or a regression set. "Released" says whether a published version has the defect.

| id | found in | where | what went wrong | cause and fix | released |
|---|---|---|---|---|---|
| **A1** | the sets of [generalisation.md](generalisation.md) | flights shorter than 1e-8 of the parabolic time | 16 of 3,000 unsolved or wrong | xy − λE cancelled; replaced by the identical xη + λ | no |
| **A2** | the same | M ≥ 1, flights 1e9 or more times longer than the minimum | 60 iterations, errors near 1e-9 | a guard for the parabola was applied where M ≥ 1 has a pole; now M = 0 only | no |
| **B** | `validation/hunt.py` | M = 0, nearly coincident endpoints, near-parabolic time | `not_converged` for up to 12% of the problems in that corner; never a wrong answer | Izzo's T′ forms 2 − 2λ³x/y ≈ 3σ² by cancellation; now from y − λ³x = η + σ²λx | no |
| **C1** | `hunt.py`, 2.0 | M ≥ 1, within 1e-6 of the minimum time, nearly coincident endpoints | **a wrong answer reported as solved** (velocity error 56% in the example) | the double-double root finder stopped at a step that looked too large; now each root is kept in a bracket | no |
| **C2** | the same | M = 0, times below about 1e-50 | relative errors up to 9e-5 | products of derivatives underflow; the kernel is now limited to 2^−100 < T < 2^100 | **1.0**, below about 1e-60 |
| **C3** | a second search, 2.0 | derivatives within 3° of 0° or 180° with radii of very different size | **wrong derivatives with status ok**: median error of the worst block 1e-10 at a ratio of 1e4, meaningless from 1e12 | radial terms cancelled; now the form `solve` uses | **1.0** |
| **C4** | the same | safeguarded solver, nearly coincident endpoints | errors up to 1.7e-9, 40 times the error estimate | it stopped too early; now the kernel's stopping test, and ψ − sin ψ without cancellation | **1.0** has the rule |
| **C5** | the same | Python, M above 2^31 | another problem was solved: ctypes keeps 32 bits of an integer | now `InvalidInputError` | **1.0** |
| **C6** | the same | M = 2147483647 | signed overflow; no wrong answer seen | rewritten | **1.0** |
| **C7** | the same | C++ `solve_all`, radius ratios above 1e15 and extreme units | last digits differed from `solve` | the same choice of solver in both | no |
| **D1** | the large constructed sets, 2.1 | within about 1e-7 rad of 180° | **a wrong orbit with status ok**, 1,287 of 163,849 near-singular problems | λ² computed as 1 − σ² can round below 0 and select the wrong cell of the table; now λ·λ | no |
| **D2** | the same | M ≥ 3, \|λ\| above 0.985 | solutions declared missing | the generator of the table of minimum times had not checked its series in 1/M; it now compares every entry with the exact value | no |

What they have in common:
- **B, C1 and C3 need two extremes at once**, such as nearly coincident endpoints *and* a special time of flight. Sets that vary one thing at a time do not show them. That is why
  `hunt.py` combines hard features, and searches on both sides of every threshold.
- **C3 hid behind its metric.** The largest entry error over the largest entry says nothing about small blocks of a Jacobian. Derivatives are now also graded block by block.
- **D1 passed every small set.** Only the 164,000-problem one showed it.

More on each: [version_2.md](version_2.md) §5 (C), [version_2_1.md](version_2_1.md) §3 (D), `results/hunt/hunt_fix_verification_20261129.txt` (B),
[`sens_extreme.txt`](../results/v2/sens_extreme.txt) (C3), [`backup_solver.txt`](../results/v2/backup_solver.txt) (C4).

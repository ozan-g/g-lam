# Comparison with published Lambert solvers

This page sets g-lam against the published work it is closest to. For each source it gives
what the authors claim, what could be measured independently of those claims, and where g-lam
stands. §1–4 cover the papers that the project was benchmarked against from the start. §5
covers a wider survey of open solvers (full tables in [solver_survey.md](solver_survey.md)).
The summary table at the end reflects all of it.

Timings are median ns per solve on one Apple M2 core, for g-lam 2.1 through its C library, with the rules of [benchmark_fairness.md](benchmark_fairness.md). All current tables:
[results_v2_1.md](results_v2_1.md).

## 1. Russell 2019, "On the Solution to Every Lambert Problem", CMDA 131:50 (ivLam v1)

Source: the author's post-peer-review preprint (utexas.box.com/v/ivLamPreprint).

- **Method.** A vercosine formulation. For each revolution count, the 2-D solution surface is
  interpolated with biquintic splines. Then 0 or 1 fixed third-order correction is applied,
  with no safeguards. The domain is restricted:
  - τ is kept 1e-7 away from the r1 = r2 singularity;
  - T is capped;
  - interpolation covers N up to 100.
- **Claims.**
  - 2–5× faster than Gooding (Intel Fortran, Xeon E5-2680v3).
  - The high-fidelity set (ID#7, 1 iteration) gives about 8e-15 rms error at 2.6× Gooding.
  - Memory: 68 MB for N = 0 alone; 920 MB for N = 0–10; 7.5 GB for N = 0–100.
- **Measured here.** v1.06, hi-res ID#7 set, default 1 fixed iteration, compiled with
  gfortran -O3. Fastest per set in bold:

| set | g-lam 2.1 | ivLam1 | Izzo | Gooding |
|---|---|---|---|---|
| main | **59** | 115 | 146 | 292 |
| hyperbolic | **59** | 126 | 99 | 247 |
| nearpara | **52** | 96 | 153 | 326 |
| near180 | **53** | 109 | 137 | 267 |
| near0 | **54** | 106 | 147 | 285 |
| near360 | **58** | 104 | 148 | 283 |
| longtof | **54** | fails on 65% | fails on 36% | 280 |
| nearsame | **59** | fails on 69% | fails on 8% | 254 |

  Accuracy where ivLam1 returns a solution: max 4e-13 on main, against g-lam's 7e-15.

- **Result.**
  - ivLam1 is the next fastest solver on most regular sets. It shares g-lam 2.1's main idea, reading the solution from a table, and had it first.
  - g-lam 2.1 takes about half its time, covers the whole domain, and needs 8.8 MB of tables for every M against 68 MB for M = 0 alone.

## 2. Russell 2022, "Complete Lambert Solver Including Second-Order Sensitivities", JGCD 45(2) (ivLam2)

- **Sources.** The full text is behind the publisher's paywall (AIAA) and was not read. The
  comparison is based on:
  - the abstract;
  - the header documentation in the code (v2.41 and v2.50);
  - the Zenodo record.
- **Claims** (abstract and code header):
  - 1.7–2.5× faster than Gooding;
  - a single 1 MB coefficient file (oct-tree / quad-tree);
  - essentially no limits on TOF or N (tested to N = 10⁶);
  - exact first- and second-order sensitivities, 6–17× faster than finite differences.
- **Version 2.50** (Zenodo, 2025-12-30). It changes the stopping condition of the root solve
  for gfortran compatibility, and lowers the maximum number of iterations from 50 to 25. It was
  benchmarked as well:
  - its accuracy is identical to v2.41;
  - its speed is the same or slightly slower (172–207 ns, against 164–193 ns for v2.41).
- **Measured here.**
  - **Zero revolutions:** g-lam takes a third of its time (2.9–3.5 times faster on 7 of 8 sets). On nearsame ivLam2 declines 69% of the problems.
  - **Multiple revolutions,** both solutions: 380–407 ns in one call, against g-lam's 186–188 in two calls or 85–86 in one.
  - **Accuracy:** on main, g-lam's worst error is 7.0e-15 and ivLam2's 2.8e-13.
- **Sensitivities.** g-lam also returns exact first and second derivatives. It computes them
  faster than ivLam2 (263 against 288 ns, 862 against 1,339 with second order), and they match 60-digit references
  ([sensitivities.md](sensitivities.md)).
- **Compiler caveat.** ivLam is developed with Intel Fortran, and every ivLam figure here uses
  gfortran. Results with Intel's compiler may differ.

## 3. McElreath, Down & Majji 2025, "A universal approach for solving the multi-revolution Lambert's problem", CMDA 137:22

Source: the Research Square preprint (CC-BY 4.0, rs-6279141/v1).

- **Method.**
  - The universal variable is x = ΔE (or jΔH).
  - The universal functions are evaluated through matrix exponentials (a Sundman transform), so
    the iteration needs no inverse trigonometric functions.
  - There is no explicit multi-revolution term. The revolution count enters through the bounds
    on x and the sign of m.
  - The initial guesses are analytic curve fits, anchored on the transfer angle.
  - x_M is found with Halley's method, and the roots with a third-order Householder step.
- **Claims** (MATLAB, Intel i7-14700F, against a MATLAB port of Gooding):
  - 1.27–1.49× faster than Gooding for elliptic cases;
  - 0.57× Gooding's speed (that is, slower) for hyperbolic cases;
  - 10-digit accuracy in at most 2 iterations for most geometries, and in 1 iteration for
    near-circular orbits;
  - robust up to N = 100,000 revolutions, whereas Gooding converges to wrong solutions for
    N ≥ 10⁴.
- **Measured here.** What was run is a C++ port of [lamberthub](https://github.com/jorgepiloto/lamberthub)'s Python
  version of the method (`mcelreath2025`, commit 5010709), in the same harness. The authors' own MATLAB code
  (File Exchange #181322) was **not** run, so these numbers may not represent it. Changes and checks of the port:
  [benchmark_fairness.md](benchmark_fairness.md) §2–3.
  - **Typical zero-revolution solve:** 814 ns per solve, against g-lam's 59 ns.
  - **Multi-revolution call:** about 2,050–2,090 ns at every M from 1 to 100,000, against
    g-lam's 85–86 ns for the same two solutions. The cost is indeed flat in M, as the paper says.
  - **Failures:** 303,209 of the 2.6 M constructed problems (11.7%):
    - 161,932 in the near-singular families;
    - 89,049 among the 1 M typical zero-revolution problems;
    - 47,827 at extreme flight times.
  - **Very high revolution counts.** This is the paper's main strength, so g-lam was tested
    there directly:
    - g-lam had zero failures at M = 1,000, 10,000 and 100,000, with worst errors of 4e-14
      or better;
    - its time does not depend on M;
    - the Gooding port used here fails on essentially every case at these M, which agrees
      with the paper's observation.

## 4. Izzo 2026, "pykep: A research toolbox for space flight mechanics and interplanetary trajectory design"

Checked on 2026-11-26. Sources: the paper's source files (`paper/paper.md` and `paper.bib` in
the esa/pykep repository, dated 23 May 2026) and the library code.

- **What the paper is.** A software paper describing pykep 3 as a whole. It covers
  propagation, element conversions, Lambert arcs, flybys, low-thrust transcriptions and the
  `gym` benchmark suite.
- **Its Lambert solver.**
  - The paper cites Izzo (2015), "Revisiting Lambert's problem," for its multi-revolution
    solver. It introduces no new Lambert algorithm and reports no Lambert benchmarks.
  - In the code, `src/lambert_problem.cpp` on pykep master (last changed 2026-03-26, released
    in v3.0.0 and v3.1.0) is identical to the kep3 code that this project's `izzo_lean`
    baseline was ported from. Only the comment header and licence notice differ.
- **Measured here.**
  - The released pykep 3.1.0 Python package returns NaN on 36% of the long-flight-time set.
  - The timing baseline is a line-by-line port without the xtensor and std::vector overhead.
    It is therefore *faster* than the library as shipped, so every g-lam versus Izzo speed
    ratio here is conservative.
- **Result.** The solver in the 2026 pykep paper is the Izzo 2015 algorithm, which is already
  the baseline throughout this repository.

## 5. Wider survey of open solvers (2026-11-27)

The survey searched:
- publications from 2024–2026;
- the 2021 review by de la Torre Sangrà & Fantino;
- the papers cited by Ekelund & Markidis 2026;
- lamberthub, Lambert.jl, Orekit, Basilisk, nyx-space and Tudat;
- the Rust and Julia package registries.

Everything worth testing was run in the same harness on the stress sets and on the 2.6 million constructed problems. All
numbers are in [solver_survey.md](solver_survey.md).

| source | what it is | where it lands |
|---|---|---|
| **EXCALI**, Abdelkhalik lab (Iowa State), 2026, Fortran, no licence yet | Zero-height rectangular contour quadrature on the Negrete–Abdelkhalik formulation; compiled-in starter tables, one quadrature step, no iteration | No failure on the 2.6 M constructed problems, 1,329 on three of the 29 stress sets. Takes 2.0–2.5× g-lam's time without revolutions and 1.7× with them. No derivatives. The closest to g-lam in robustness. |
| ConfluentContour, same lab, 2026 | Confluent (zero-radius) contour step, 66 KB tables | 2,382 stress-set failures; 9,629 of 2.6 M. 2.8–8× g-lam's time |
| Negrete & Abdelkhalik, JGCD 48(4), 2025 (paper code, "Exact v2.2") | Ratio of two complex contour integrals | Elliptic zero-rev only by design: 720,083 of the 1.46 M zero-rev problems unsolved or wrong |
| Oldenhuis, FEX-Lambert (MATLAB File Exchange #26348) | Izzo 2006 secant + Lancaster–Blanchard–Gooding fallback; the most used MATLAB solver | 18,369 stress-set failures; 249,029 of 2.6 M. 12–21× g-lam's time |
| Thorne 2004 (lamberthub's version) | Brent's method on a in Lagrange's equation (the paper's series not used) | 1,565 stress-set failures, nearly all on extremely fast arcs; 7,644 of 1.46 M. 14–28× g-lam's time |
| Der 2011 (lamberthub's version) | Laguerre on Sun's equation with Brent fallbacks | 7,974 stress-set failures; 224,705 of 2.6 M. 18–220× g-lam's time |
| de la Torre et al. 2018, Negrete 2024, Jiang 2016, Pan 2016 (lamberthub's versions) | Various | Python triage only: each fails more than 350 of 4,000 zero-rev problems; Jiang hangs on one, Pan takes ~17 ms per solve. Not ported |
| Ekelund & Markidis 2026, Front. Space Technol. 7:1772629 | Neural-network surrogates for elliptic transfers | Approximate by design (up to about 1 km/s error) at about 1.15× ivLam2's speed; a different problem from exact solution, not a competitor on accuracy |
| Orekit, Basilisk, nyx-space, Tudat, poliastro/hapsira, pykep, Rust and Julia packages, lambert-bate, Russell's vercosine in Lambert.jl | Ports of Izzo, Gooding, Vallado/Bate or ivLam's formulation | Covered by the solvers already benchmarked; not run separately |
| "Effective multi-revolution Lambert solver based on elementary calculus", Dynamics 6(1):3, 2026 | Multi-rev method | No public code found; not tested |

lamberthub's versions can differ from the published methods (for example, its Thorne omits the
paper's series), so those rows measure lamberthub's code, not the papers.

## 6. Added for 2.0 (December 2026)

- **Fastlambert** (Lundeen Cahilly, MIT licence, github.com/lundeen06/fastlambert), a C++ solver with an
  AVX-512 batch mode. The idea of an exact r1 × r2 by Kahan's method came from it. Its scalar solver was
  run in our harness; its batch mode was not (it needs AVX-512 on Linux).
- **Tabulated starting guesses:** Russell (2019, 2022) and EXCALI. Nothing was found on indexing such a
  table by the exponent bits of the time of flight in a Lambert solver. The search was short and
  web-only, so g-lam does not claim it as new.
- **Error estimate per solution:** no Lambert solver offering one was found in the same short search. The
  method, condition number times rounding unit, is textbook.

## Summary (g-lam 2.1, December 2026, one Apple M2)

| claim | status |
|---|---|
| Fastest, one problem per call, no revolutions | **Supported.** On all eight timing sets g-lam is faster than every solver that solves the set: by 1.7–2.5× against the next one (ivLam1, Izzo or EXCALI). Only ivLam1 on nearsame is faster, leaving 69% of it unsolved. |
| Fastest with several revolutions | **Supported** at every M tested, 1 to 100,000: 186–188 ns for both solutions, called once per solution. The next, called the same way, is EXCALI with 313–319 ns. (One call of g-lam for both: 85–86 ns.) ivLam1's multi-revolution tables (930 MB) were not tested. |
| Fastest in batches | **Not claimed.** Batch functions of the other solvers were not compared. |
| Most accurate | **Not on every set.** g-lam has the smallest largest error on 46 of 57 sets and the smallest median on 42. The others, all at rounding level: [results_v2_1.md](results_v2_1.md) §3. |
| Most robust | **Supported on these sets:** no failure on 2.6 million constructed problems, 29 stress sets and 21 mission sets. EXCALI shares this on the constructed and the mission sets. Some of the stress sets were made while testing g-lam, which favours it. |
| Sensitivities | **Supported.** Exact first and second derivatives, faster than ivLam2's. No other surveyed solver provides them. |

All of these results come from this project's own harness. None has been reproduced
independently yet (see [limitations.md](limitations.md)).

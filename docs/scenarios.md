# Realistic mission scenarios

> **Measured with g-lam 1.0 or earlier.** Version 2.0 changed the solver core; the same
> tables for 2.0, next to 1.0 and every other solver, are in [results_v2.md](results_v2.md).

**Question a reviewer will ask:** "Do the results hold on realistic mission-design workloads,
not just random test sets?"

Generator: `src/bench/gencases_scenarios.cpp`.
- Canonical units: μ = 1 and a per-scenario distance unit.
- Accuracy: a random sample of 3000 per scenario (and per multi-rev set) against the 60-digit
  reference; worst verification residual 1.8e-53 (`results/scenario_refs.txt`).
- Timing: the full sets, both in their natural order (a porkchop grid, sequential as in real
  use) and shuffled.

| scenario | source of the geometry | problems | regime exercised |
|---|---|---|---|
| **earth_mars** | porkchop: 1000 departures (2026-01-01 … 2034-01-01) × 500 TOFs (60–600 d); planets from JPL "Approximate Positions of the Planets", Table 1 | 500,000 | interplanetary zero-rev, near-180° transfers |
| **earth_venus** | same, TOF 40–400 d | 500,000 | inner-planet transfers |
| **earth_jupiter** | same, TOF 300–2500 d | 500,000 | long TOF, large radius ratio |
| **jupiter_moons** | Galilean moons on circular orbits at their mean distances and inclinations, random phases; TOF 0.1–10 d; all M up to floor(T/π) | 20,000 zero-rev + 5,105 (problem, M) | moon tours, multi-rev |
| **leo_debris** (synthetic) | breakup cloud modelled on Iridium 33 (h = 777 km), 1000 fragments with isotropic Δv (median 50 m/s); transfers between fragments, TOF 10 min – 24 h | 20,000 + 74,158 (problem, M) | debris-removal sequencing: near-coplanar, similar radii, up to ~14 revolutions |
| **geo_iod** (synthetic) | one GEO satellite observed twice, Δt 1 min – 3 h | 20,000 | short-arc initial orbit determination (transfer angle 0.25°–45°) |
| **geo_reloc** (synthetic) | GEO slot relocation by 0.1°–10° over 0.5–5 days | 20,000 + 46,327 (problem, M) | near-0°/360° geometry with multi-rev |

**Real-body scenarios** (`validation/gen_scenarios_real.py`; 100,000 problems each for timing, 3,000 zero-rev and
3,000 multi-rev samples with 50-digit references, every M up to the bound floor(T/π)):

| scenario | geometry | regime exercised |
|---|---|---|
| **earth_neo** | Earth (JPL Table 1) → Bennu, Apophis, Didymos, Ryugu, Eros (approximate published elements, random phase), departures 2028–2035, TOF 60–900 d | NEA rendezvous; low-energy multi-rev |
| **earth_comet** | Earth → 67P/Churyumov–Gerasimenko (e = 0.64), TOF 200–3000 d | high-eccentricity target, long TOF, up to 14 revolutions |
| **oumuamua** | Earth → 1I/ʻOumuamua (hyperbolic, e = 1.20, inclination 123°, the real perihelion epoch), departures 2014–2017, TOF 30–1200 d | intercept of a hyperbolic, retrograde target |
| **saturn_moons** | legs between Enceladus, Tethys, Dione, Rhea and Titan (μ Saturn), TOF 0.3–16 d | moon tour, up to 18 revolutions |
| **cislunar** | LEO (300 km, 28.5°) ↔ lunar distance (Moon's elements), TOF 1–12 d | Earth–Moon transfers, large radius ratio. Its multi-revolution sample (596 legs, M = 1) has **no** solutions: a transfer orbit that reaches the Moon has a period near 10 days, and the minimum 1-revolution time exceeds 12 days. That sample therefore tests only the existence decision (every solver must report no solution), and its conditioning floor is 0 by definition. |
| **gto_geo** | GTO (200 × 35,786 km, 27°) → GEO slots, TOF 2–30 h | orbit raising, plane change, multi-rev |

The LEO and GEO populations are synthetic: the public catalogue service (CelesTrak) was
unavailable when the sets were generated. They are built from physical parameters (breakup Δv
statistics; GEO a, e, i ranges) and two-body motion. Precise orbits are not needed: a Lambert
benchmark only needs representative geometry. **[O]** Rerun with real catalogue elements.

## 1. Accuracy
All scenarios, graded in the same harness against 50-digit references with per-problem
conditioning floors (`results/accuracy_all_m2.csv`, from `validation/run_accuracy_all.sh`).

3,000 zero-revolution legs per scenario, and every multi-revolution leg of a 3,000-leg sample
for which a solution exists (n). Each cell gives the max relative velocity error, then (failures
> 1e-8 or unsolved / failures beyond max(1e-8, 10κ)).

| set | n | g-lam | Izzo | Gooding | ivLam2 | ivLam1 | McElreath | Arora (toolkit) | Avanzini | Vallado | Battin | Gauss |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cislunar_zero | 3000 | 7.4e-15 (0 / 0) | 2.6e-13 (0 / 0) | 7.3e-15 (0 / 0) | 7.7e-14 (0 / 0) | 7.7e-14 (0 / 0) | (3 / 3) | 3.0e-13 (0 / 0) | (6 / 6) | 3.7e-12 (0 / 0) | 4.3e-08 (3 / 3) | (3000 / 3000) |
| earth_comet_zero | 3000 | 2.5e-14 (0 / 0) | 4.8e-13 (0 / 0) | 1.3e-14 (0 / 0) | 3.0e-14 (0 / 0) | 3.0e-14 (0 / 0) | (3 / 3) | 8.3e-13 (0 / 0) | (2 / 2) | (2 / 2) | 4.7e-09 (0 / 0) | (2984 / 2984) |
| earth_jupiter_zero | 3000 | 4.8e-15 (0 / 0) | 2.1e-13 (0 / 0) | 6.9e-15 (0 / 0) | 9.4e-14 (0 / 0) | 9.4e-14 (0 / 0) | (4 / 4) | 3.0e-12 (0 / 0) | (7 / 7) | (1 / 1) | 3.5e-08 (3 / 3) | (2978 / 2978) |
| earth_mars_zero | 3000 | 7.6e-15 (0 / 0) | 1.6e-13 (0 / 0) | 6.7e-15 (0 / 0) | 1.2e-13 (0 / 0) | 1.2e-13 (0 / 0) | (1 / 1) | 3.5e-12 (0 / 0) | (3 / 3) | (2 / 2) | 2.3e-09 (0 / 0) | (2883 / 2883) |
| earth_neo_zero | 3000 | 2.7e-15 (0 / 0) | 2.2e-14 (0 / 0) | 7.9e-15 (0 / 0) | 4.8e-13 (0 / 0) | 4.0e-13 (0 / 0) | (1 / 1) | 3.6e-12 (0 / 0) | 1.3e-10 (0 / 0) | (9 / 9) | 1.1e-08 (2 / 2) | (2948 / 2948) |
| earth_venus_zero | 3000 | 5.3e-15 (0 / 0) | 2.9e-14 (0 / 0) | 7.4e-15 (0 / 0) | 3.4e-14 (0 / 0) | 3.4e-14 (0 / 0) | 2.2e-13 (0 / 0) | 7.9e-13 (0 / 0) | 1.0e-11 (0 / 0) | (56 / 56) | 2.2e-09 (0 / 0) | (2916 / 2916) |
| geo_iod_zero | 3000 | 1.0e-14 (0 / 0) | 2.4e-11 (0 / 0) | 5.1e-14 (0 / 0) | 1.2e-14 (0 / 0) | 1.2e-14 (0 / 0) | (21 / 21) | 6.7e-12 (0 / 0) | 1.2e-13 (0 / 0) | (163 / 163) | 2.1e-06 (34 / 34) | 1.2e-11 (0 / 0) |
| geo_reloc_zero | 3000 | 9.3e-15 (0 / 0) | 5.7e-13 (0 / 0) | 5.4e-14 (0 / 0) | (2 / 2) | (2 / 2) | 4.1e-09 (0 / 0) | 8.4e-09 (0 / 0) | 3.9e-04 (2 / 2) | (33 / 33) | (6 / 6) | (3000 / 3000) |
| gto_geo_zero | 3000 | 5.1e-15 (0 / 0) | 1.5e-14 (0 / 0) | 3.4e-15 (0 / 0) | 3.6e-13 (0 / 0) | 2.4e-13 (0 / 0) | (4 / 4) | 4.1e-13 (0 / 0) | 8.2e-12 (0 / 0) | (99 / 99) | 9.5e-09 (0 / 0) | (2899 / 2899) |
| jupiter_moons_zero | 3000 | 1.3e-14 (0 / 0) | 1.9e-13 (0 / 0) | 2.2e-14 (0 / 0) | 4.4e-13 (0 / 0) | 1.5e-13 (0 / 0) | (7 / 7) | 5.1e-11 (0 / 0) | (4 / 4) | (344 / 344) | 9.2e-07 (34 / 34) | (2847 / 2847) |
| leo_debris_zero | 3000 | 5.8e-15 (0 / 0) | 1.8e-13 (0 / 0) | 2.7e-14 (0 / 0) | 3.9e-12 (0 / 0) | 3.1e-12 (0 / 0) | (1 / 1) | 1.1e-11 (0 / 0) | (1 / 1) | (16 / 16) | 9.5e-09 (0 / 0) | (2847 / 2847) |
| oumuamua_zero | 3000 | 4.5e-15 (0 / 0) | 1.1e-13 (0 / 0) | 4.1e-15 (0 / 0) | 6.0e-14 (0 / 0) | 3.8e-14 (0 / 0) | (11 / 11) | 2.3e-13 (0 / 0) | 6.4e-11 (0 / 0) | (208 / 208) | 6.5e-07 (19 / 19) | (2980 / 2980) |
| saturn_moons_zero | 3000 | 3.9e-15 (0 / 0) | 1.9e-13 (0 / 0) | 2.8e-15 (0 / 0) | 8.5e-14 (0 / 0) | 8.5e-14 (0 / 0) | (2 / 2) | 4.1e-12 (0 / 0) | (1 / 1) | (391 / 391) | 2.0e+00 (2 / 2) | (2976 / 2976) |
| earth_comet_mrev | 2083 | 3.7e-14 (0 / 0) | 1.1e-13 (0 / 0) | 6.2e-14 (0 / 0) | 1.6e-13 (0 / 0) | — | 1.5e-13 (0 / 0) | — | — | — | — | — |
| earth_neo_mrev | 1993 | 1.3e-14 (0 / 0) | 2.3e-14 (0 / 0) | 3.7e-14 (0 / 0) | 1.9e-12 (0 / 0) | — | 1.3e-12 (0 / 0) | — | — | — | — | — |
| geo_reloc_mrev | 2598 | 1.6e-13 (0 / 0) | 1.7e-12 (0 / 0) | 2.2e-12 (0 / 0) | (1 / 1) | — | (6 / 6) | — | — | — | — | — |
| gto_geo_mrev | 1071 | 1.8e-14 (0 / 0) | 2.2e-14 (0 / 0) | 3.1e-14 (0 / 0) | 3.6e-13 (0 / 0) | — | 4.5e-13 (0 / 0) | — | — | — | — | — |
| jupiter_moons_mrev | 1841 | 1.6e-13 (0 / 0) | 1.8e-12 (0 / 0) | 4.1e-13 (0 / 0) | 2.4e-13 (0 / 0) | — | 9.0e-13 (0 / 0) | — | — | — | — | — |
| leo_debris_mrev | 2727 | 2.6e-14 (0 / 0) | 1.3e-13 (0 / 0) | 5.2e-12 (0 / 0) | 1.6e-11 (0 / 0) | — | 2.7e-11 (0 / 0) | — | — | — | — | — |
| oumuamua_mrev | 475 | 7.2e-14 (0 / 0) | 5.9e-14 (0 / 0) | 1.2e-13 (0 / 0) | 2.1e-13 (0 / 0) | — | 3.4e-13 (0 / 0) | — | — | — | — | — |
| saturn_moons_mrev | 2603 | 4.0e-14 (0 / 0) | 4.1e-14 (0 / 0) | 5.3e-13 (0 / 0) | 1.2e-13 (0 / 0) | — | 6.2e-13 (0 / 0) | — | — | — | — | — |

What the table shows:
- g-lam has no failures on any of the 22 sets, and no existence-decision mismatch. Gauss's
  method fails all but the short-arc GEO IOD case, the case it was designed for.
- Its maximum error is the lowest, or within rounding level of the lowest, on every set.
  Gooding's maximum is slightly lower on six zero-revolution sets: cislunar, Earth–comet,
  Earth–Mars, ʻOumuamua, Saturn moons and GTO–GEO (all ≤ 2.5e-14). Izzo's is lower on the
  ʻOumuamua multi-revolution set (5.9e-14 against 7.2e-14).
- The cislunar multi-revolution sample (596 legs) has no solutions (see the scenario table
  above). All five multi-revolution solvers correctly report none, so it is omitted.

## 2. Speed
Median ns per call, clang 21, one M2 performance core (`results/timing_same_m2.csv`; GCC
rows are in the same file). Each scenario is timed on a contiguous slice in natural grid order
(`_zero`, `_mrev`) and on a shuffled copy (`_shuf`); the shuffled order defeats branch
prediction and cache effects from neighbouring problems. The fastest solver per row is in bold.
Slices have 100,000 problems, or the whole set where smaller (geo_iod, geo_reloc, jupiter_moons,
leo_debris zero-revolution: 20,000; multi-revolution sets: 5,105–100,000).

| set | g-lam | Izzo | Gooding | ivLam2 | ivLam1 | Arora (toolkit) | McElreath |
|---|---|---|---|---|---|---|---|
| earth_mars_zero | **92** | 135 | 263 | 158 | 92 | 173 | 690 |
| earth_mars_zero_shuf | **106** | 156 | 290 | 182 | 119 | 193 | 711 |
| earth_venus_zero | **92** | 143 | 262 | 151 | 93 | 171 | 685 |
| earth_venus_zero_shuf | **104** | 164 | 289 | 174 | 124 | 186 | 703 |
| earth_jupiter_zero | 91 | 134 | 261 | 147 | **91** | 179 | 674 |
| earth_jupiter_zero_shuf | **103** | 156 | 292 | 169 | 117 | 195 | 697 |
| jupiter_moons_zero | **104** | 131 | 277 | 174 | 167 | 199 | 855 |
| jupiter_moons_zero_shuf | **105** | 132 | 276 | 175 | 178 | 197 | 866 |
| leo_debris_zero | **111** | 158 | 291 | 174 | 170 | 219 | 737 |
| leo_debris_zero_shuf | **111** | 159 | 295 | 174 | 156 | 220 | 737 |
| geo_iod_zero | 90 | 157 | 264 | 169 | **86** | 177 | 504 |
| geo_iod_zero_shuf | 90 | 157 | 257 | 169 | **86** | 177 | 504 |
| geo_reloc_zero | **107** | 160 | 276 | 164 | 113 | 203 | 654 |
| geo_reloc_zero_shuf | **108** | 161 | 282 | 165 | 117 | 205 | 654 |
| earth_neo_zero | **105** | 162 | 285 | 166 | 126 | 198 | 703 |
| earth_neo_zero_shuf | **106** | 162 | 291 | 166 | 121 | 199 | 703 |
| earth_comet_zero | **109** | 160 | 292 | 163 | 124 | 208 | 700 |
| earth_comet_zero_shuf | **109** | 160 | 292 | 163 | 126 | 208 | 702 |
| oumuamua_zero | **103** | 124 | 280 | 175 | 131 | 231 | 899 |
| oumuamua_zero_shuf | **103** | 124 | 278 | 175 | 128 | 231 | 898 |
| saturn_moons_zero | **110** | 165 | 292 | 162 | 127 | 200 | 708 |
| saturn_moons_zero_shuf | **110** | 162 | 295 | 161 | 130 | 197 | 708 |
| cislunar_zero | **104** | 149 | 287 | 173 | 107 | 222 | 710 |
| cislunar_zero_shuf | **104** | 146 | 285 | 173 | 105 | 220 | 710 |
| gto_geo_zero | **106** | 161 | 290 | 170 | 124 | 186 | 706 |
| gto_geo_zero_shuf | **106** | 162 | 292 | 170 | 126 | 188 | 706 |
| jupiter_moons_mrev | **224** | 307 | 528 | 277 | — | — | 1578 |
| jupiter_moons_mrev_shuf | **236** | 316 | 541 | 287 | — | — | 1613 |
| leo_debris_mrev | **250** | 357 | 654 | 369 | — | — | 2027 |
| leo_debris_mrev_shuf | **264** | 368 | 662 | 373 | — | — | 2052 |
| geo_reloc_mrev | **256** | 362 | 618 | 357 | — | — | 1917 |
| geo_reloc_mrev_shuf | **268** | 369 | 627 | 361 | — | — | 1929 |
| earth_neo_mrev | **236** | 318 | 545 | 298 | — | — | 1633 |
| earth_neo_mrev_shuf | **244** | 323 | 551 | 302 | — | — | 1638 |
| earth_comet_mrev | **229** | 321 | 566 | 305 | — | — | 1741 |
| earth_comet_mrev_shuf | **239** | 328 | 571 | 309 | — | — | 1753 |
| saturn_moons_mrev | **247** | 347 | 631 | 356 | — | — | 1885 |
| saturn_moons_mrev_shuf | **259** | 356 | 636 | 356 | — | — | 1902 |
| gto_geo_mrev | **215** | 297 | 489 | 257 | — | — | 1489 |
| gto_geo_mrev_shuf | **219** | 301 | 492 | 257 | — | — | 1492 |

g-lam is the fastest on 37 of the 40 slices. ivLam1, which solves every problem in these
scenarios, is faster on three:
- both GEO IOD slices, 86 vs 90 ns;
- Earth–Jupiter in natural order, 90.6 vs 91.2 ns (0.7%, within run-to-run noise).

Under GCC, g-lam is 1–12% faster again (same file).

# Realistic mission scenarios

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

g-lam is version 2.1 through its C library. 3,000 zero-revolution legs per scenario, and every multi-revolution leg of a 3,000-leg sample for which a solution exists (n), against 50-digit references. Each
cell: largest relative velocity error, then (errors above 1e-8 or no answer / of these, not explained by rounding of the inputs).

<!-- table scenarios-accuracy -->
| set | n | g-lam 2.1 | EXCALI | ConfluentContour | Fastlambert (portable) | Izzo | ivLam2 | ivLam1 | Gooding | Arora (toolkit) | McElreath | Vallado | Battin | Avanzini | Gauss |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cislunar_zero | 3,000 | 5.6e-15 | 1.6e-14 | 3.7e-14 | 6.8e-15 | 2.6e-13 | 7.7e-14 | 7.7e-14 | 7.3e-15 | 3.0e-13 | (3 / 3) | 3.7e-12 | 4.3e-08 (3 / 3) | (6 / 6) | (3,000 / 3,000) |
| earth_comet_zero | 3,000 | 1.5e-14 | 1.2e-14 | 9.6e-15 | 6.3e-15 | 4.8e-13 | 3.0e-14 | 3.0e-14 | 1.3e-14 | 8.3e-13 | (3 / 3) | (2 / 2) | 4.7e-09 | (2 / 2) | (2,984 / 2,984) |
| earth_jupiter_zero | 3,000 | 1.5e-14 | 2.9e-14 | 2.3e-14 | 1.4e-14 | 2.1e-13 | 9.4e-14 | 9.4e-14 | 6.9e-15 | 3.0e-12 | (4 / 4) | (1 / 1) | 3.5e-08 (3 / 3) | (7 / 7) | (2,978 / 2,978) |
| earth_mars_zero | 3,000 | 9.8e-15 | 6.6e-15 | 5.6e-15 | 6.3e-15 | 1.6e-13 | 1.2e-13 | 1.2e-13 | 6.7e-15 | 3.5e-12 | (1 / 1) | (2 / 2) | 2.3e-09 | (3 / 3) | (2,883 / 2,883) |
| earth_neo_zero | 3,000 | 2.3e-15 | 7.1e-15 | 7.2e-15 | 3.1e-15 | 2.2e-14 | 4.8e-13 | 4.0e-13 | 7.9e-15 | 3.6e-12 | (1 / 1) | (9 / 9) | 1.1e-08 (2 / 2) | 1.3e-10 | (2,948 / 2,948) |
| earth_venus_zero | 3,000 | 4.2e-15 | 1.8e-14 | 2.1e-14 | 8.7e-15 | 2.9e-14 | 3.4e-14 | 3.4e-14 | 7.4e-15 | 7.9e-13 | 2.2e-13 | (56 / 56) | 2.2e-09 | 1.0e-11 | (2,916 / 2,916) |
| geo_iod_zero | 3,000 | 1.1e-15 | 2.3e-14 | 6.0e-14 | 2.3e-15 | 2.4e-11 | 1.2e-14 | 1.2e-14 | 5.1e-14 | 6.7e-12 | (21 / 21) | (163 / 163) | 2.1e-06 (34 / 34) | 1.2e-13 | 1.2e-11 |
| geo_reloc_zero | 3,000 | 9.1e-16 | 1.8e-14 | 2.6e-14 | 1.1e-15 | 5.7e-13 | (2 / 2) | (2 / 2) | 5.4e-14 | 8.4e-09 | 4.1e-09 | (33 / 33) | (6 / 6) | 3.9e-04 (2 / 2) | (3,000 / 3,000) |
| gto_geo_zero | 3,000 | 2.4e-15 | 3.5e-15 | 9.0e-15 | 2.5e-15 | 1.5e-14 | 3.6e-13 | 2.4e-13 | 3.4e-15 | 4.1e-13 | (4 / 4) | (99 / 99) | 9.5e-09 | 8.2e-12 | (2,899 / 2,899) |
| jupiter_moons_zero | 3,000 | 2.9e-15 | 2.2e-14 | 3.5e-13 | 1.4e-14 | 1.9e-13 | 4.4e-13 | 1.5e-13 | 2.2e-14 | 5.1e-11 | (7 / 7) | (344 / 344) | 9.2e-07 (34 / 34) | (4 / 4) | (2,847 / 2,847) |
| leo_debris_zero | 3,000 | 2.0e-15 | 7.4e-15 | 1.0e-14 | 2.5e-15 | 1.8e-13 | 3.9e-12 | 3.1e-12 | 2.7e-14 | 1.1e-11 | (1 / 1) | (16 / 16) | 9.5e-09 | (1 / 1) | (2,847 / 2,847) |
| oumuamua_zero | 3,000 | 2.4e-15 | 5.0e-15 | 8.0e-13 | 6.1e-15 | 1.1e-13 | 6.0e-14 | 3.8e-14 | 4.1e-15 | 2.3e-13 | (11 / 11) | (208 / 208) | 6.5e-07 (19 / 19) | 6.4e-11 | (2,980 / 2,980) |
| saturn_moons_zero | 3,000 | 3.0e-15 | 8.5e-15 | 7.9e-15 | 2.9e-15 | 1.9e-13 | 8.5e-14 | 8.5e-14 | 2.8e-15 | 4.1e-12 | (2 / 2) | (391 / 391) | 2.0e+00 (2 / 2) | (1 / 1) | (2,976 / 2,976) |
| earth_comet_mrev | 2,083 | 2.1e-14 | 1.1e-13 | 6.6e-14 | — | 1.1e-13 | 1.6e-13 | — | 6.2e-14 | — | 1.5e-13 | — | — | — | — |
| earth_neo_mrev | 1,993 | 1.4e-14 | 5.5e-14 | 2.7e-14 | — | 2.3e-14 | 1.9e-12 | — | 3.7e-14 | — | 1.3e-12 | — | — | — | — |
| geo_reloc_mrev | 2,598 | 1.5e-14 | 8.2e-13 | 1.5e-13 | — | 1.7e-12 | (1 / 1) | — | 2.2e-12 | — | (6 / 6) | — | — | — | — |
| gto_geo_mrev | 1,071 | 1.2e-14 | 6.5e-14 | 2.7e-14 | — | 2.2e-14 | 3.6e-13 | — | 3.1e-14 | — | 4.5e-13 | — | — | — | — |
| jupiter_moons_mrev | 1,841 | 7.8e-14 | 1.6e-13 | 2.7e-13 | — | 1.8e-12 | 2.4e-13 | — | 4.1e-13 | — | 9.0e-13 | — | — | — | — |
| leo_debris_mrev | 2,727 | 4.1e-14 | 6.4e-14 | 3.6e-14 | — | 1.3e-13 | 1.6e-11 | — | 5.2e-12 | — | 2.7e-11 | — | — | — | — |
| oumuamua_mrev | 475 | 6.0e-14 | 9.2e-14 | 2.3e-13 | — | 5.9e-14 | 2.1e-13 | — | 1.2e-13 | — | 3.4e-13 | — | — | — | — |
| saturn_moons_mrev | 2,603 | 1.4e-14 | 6.5e-14 | 7.3e-14 | — | 4.1e-14 | 1.2e-13 | — | 5.3e-13 | — | 6.2e-13 | — | — | — | — |
<!-- end -->

- **g-lam has no error above 1e-8 on any of the 21 sets**, and every existence decision is right.
- **On ordinary mission geometry most solvers are accurate.** The best ones differ only at rounding level; where another solver has a smaller largest error is listed in
  [results_v2_1.md](results_v2_1.md) §3. Gauss's method was made for short arcs, and GEO IOD, the short-arc case, is where it works.
- The cislunar multi-revolution sample (596 legs) has no solutions and is left out. g-lam, EXCALI, Izzo, Gooding, ivLam2 and McElreath all report none.

## 2. Speed

Median ns per problem, one Apple M2 core; both solutions for `_mrev`. All in one run on 29 December 2026, with the rules of [results_v2_1.md](results_v2_1.md): every solver gets the best of its
program layouts. Problems in natural order (a porkchop grid is swept date by date), and shuffled (`_shuf`), which defeats branch prediction. 100,000 problems, or the whole set where smaller.

<!-- table scenarios-speed -->
| set | g-lam 2.1 | g-lam 2.1, two calls | g-lam C++ headers | EXCALI | ConfluentContour | Fastlambert (portable) | Izzo | ivLam2 | ivLam1 | Gooding | Arora (toolkit) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| cislunar_zero | 53 | — | 86 | 131 | 200 | 198 | 154 | 177 | 105 | 294 | 225 |
| cislunar_zero_shuf | 54 | — | 87 | 133 | 200 | 197 | 153 | 175 | 103 | 295 | 226 |
| earth_comet_zero | 57 | — | 82 | 125 | 191 | 191 | 166 | 165 | 114 | 300 | 213 |
| earth_comet_zero_shuf | 57 | — | 82 | 125 | 191 | 191 | 165 | 165 | 119 | 299 | 212 |
| earth_jupiter_zero | 53 | — | 78 | 112 | 172 | 177 | 138 | 148 | 90 | 268 | 182 |
| earth_jupiter_zero_shuf | 54 | — | 85 | 122 | 197 | 189 | 161 | 170 | 109 | 295 | 198 |
| earth_mars_zero | 53 | — | 78 | 112 | 172 | 177 | 140 | 160 | 91 | 269 | 176 |
| earth_mars_zero_shuf | 56 | — | 86 | 127 | 188 | 190 | 160 | 184 | 119 | 295 | 195 |
| earth_neo_zero | 58 | — | 82 | 123 | 190 | 189 | 168 | 168 | 113 | 295 | 202 |
| earth_neo_zero_shuf | 58 | — | 82 | 123 | 191 | 189 | 168 | 168 | 115 | 294 | 202 |
| earth_venus_zero | 54 | — | 78 | 110 | 171 | 178 | 144 | 152 | 93 | 269 | 173 |
| earth_venus_zero_shuf | 57 | — | 84 | 119 | 192 | 190 | 166 | 175 | 111 | 293 | 188 |
| geo_iod_zero | 52 | — | 77 | 95 | 218 | 100 | 162 | 169 | 88 | 265 | 182 |
| geo_iod_zero_shuf | 53 | — | 78 | 94 | 220 | 100 | 163 | 170 | 88 | 267 | 183 |
| geo_reloc_zero | 53 | — | 78 | 114 | 187 | 188 | 166 | 166 | 106 | 285 | 206 |
| geo_reloc_zero_shuf | 56 | — | 79 | 115 | 190 | 188 | 167 | 168 | 106 | 286 | 207 |
| gto_geo_zero | 61 | — | 87 | 123 | 204 | 197 | 174 | 180 | 114 | 313 | 197 |
| gto_geo_zero_shuf | 61 | — | 86 | 122 | 203 | 197 | 173 | 178 | 116 | 309 | 197 |
| jupiter_moons_zero | 69 | — | 97 | 141 | 221 | 205 | 147 | 190 | 113 | 308 | 219 |
| jupiter_moons_zero_shuf | 60 | — | 92 | 132 | 206 | 191 | 137 | 179 | 113 | 287 | 205 |
| leo_debris_zero | 61 | — | 84 | 120 | 190 | 191 | 163 | 175 | 112 | 299 | 224 |
| leo_debris_zero_shuf | 62 | — | 85 | 119 | 190 | 191 | 165 | 176 | 112 | 300 | 224 |
| oumuamua_zero | 58 | — | 91 | 127 | 214 | 192 | 128 | 178 | 116 | 286 | 235 |
| oumuamua_zero_shuf | 58 | — | 90 | 127 | 213 | 191 | 128 | 176 | 115 | 285 | 233 |
| saturn_moons_zero | 58 | — | 81 | 118 | 186 | 189 | 167 | 164 | 135 | 298 | 204 |
| saturn_moons_zero_shuf | 58 | — | 81 | 119 | 189 | 189 | 167 | 163 | 121 | 300 | 204 |
| earth_comet_mrev | 94 | 192 | 176 | 309 | 322 | — | 330 | 312 | — | 583 | — |
| earth_comet_mrev_shuf | 92 | 191 | 172 | 311 | 321 | — | 333 | 312 | — | 581 | — |
| earth_neo_mrev | 86 | 183 | 182 | 299 | 306 | — | 322 | 301 | — | 556 | — |
| earth_neo_mrev_shuf | 87 | 184 | 185 | 304 | 306 | — | 328 | 305 | — | 560 | — |
| geo_reloc_mrev | 112 | 209 | 189 | 319 | 373 | — | 367 | 362 | — | 624 | — |
| geo_reloc_mrev_shuf | 115 | 212 | 189 | 322 | 374 | — | 374 | 366 | — | 636 | — |
| gto_geo_mrev | 76 | 165 | 165 | 286 | 270 | — | 304 | 261 | — | 509 | — |
| gto_geo_mrev_shuf | 80 | 173 | 173 | 300 | 280 | — | 317 | 271 | — | 520 | — |
| jupiter_moons_mrev | 102 | 203 | 172 | 307 | 295 | — | 326 | 295 | — | 560 | — |
| jupiter_moons_mrev_shuf | 102 | 215 | 181 | 305 | 301 | — | 330 | 293 | — | 577 | — |
| leo_debris_mrev | 135 | 229 | 180 | 313 | 423 | — | 362 | 373 | — | 667 | — |
| leo_debris_mrev_shuf | 141 | 232 | 180 | 320 | 424 | — | 374 | 379 | — | 677 | — |
| saturn_moons_mrev | 105 | 210 | 179 | 308 | 377 | — | 356 | 361 | — | 644 | — |
| saturn_moons_mrev_shuf | 107 | 209 | 182 | 321 | 380 | — | 364 | 367 | — | 654 | — |
<!-- end -->

- **g-lam is the fastest on all 40 slices.** Without revolutions it is 1.6–2.1 times faster than the next solver: ivLam1 on 24 of 26, EXCALI on the other two.
- **With revolutions,** both solutions: 1.4–1.7 times faster than the next solver when g-lam is called once per solution, as EXCALI and ConfluentContour have to be. With one call for both, 2.3–3.5 times.
- **LEO debris and GEO relocation are g-lam's slowest rows.** About 2% of those problems have nearly coincident endpoints and go to the 2.0 solver, and the revolution counts
  are the most mixed (up to 39 different ones), each with its own table.
- **On porkchop grids in natural order** the other solvers gain 7–25%, because neighbouring problems take the same path through the code. g-lam gains at most 6%: its path hardly depends on the problem.
- A solver can look fast by declining problems. ivLam2 and ivLam1 have failures on one or two mission sets ([results_v2_1.md](results_v2_1.md) §2).

Reproduce: `zsh validation/v21/compare.sh scenarios` and `scenarios_ivlam1` (a few minutes each, after the builds of [reproducing.md](reproducing.md)), then `python tools/doc_tables.py`.

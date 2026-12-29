# Third-party code and notices

**Licence texts.** g-lam itself: `LICENSE` (Apache-2.0). Third-party code in this repository keeps
its original licence; the full texts, copied from the original repositories, are in `LICENSES/`:
MPL-2.0 (kep3), BSD-3-Clause (Fortran Astrodynamics Toolkit; SciPy), BSD-2-Clause (FEX-Lambert),
GPL-3.0 (lamberthub), AGPL-3.0 (Vallado's software). Every such file has an SPDX
`License-Identifier` line at its top. The benchmark harness binaries, which combine these files,
are not distributed; anyone who distributes them must follow the strongest licence involved
(AGPL-3.0).

g-lam's own code is in `include/glam/`, `src/glam_c.cpp`, `src/glam_isa.*`, `python/`, `matlab/`, `examples/`,
`tests/`, `tools/` and `validation/`. **The library (`include/glam/`, `src/glam_c.cpp`, `src/glam_isa.*`) and its
Python and MATLAB interfaces contain no third-party code.** The benchmark harness
(`src/bench/`, `src/baselines/`) compares g-lam against other solvers:

| file | origin | licence |
|---|---|---|
| `src/baselines/izzo_lean.hpp` | allocation-free port of Izzo's Lambert solver from ESA kep3 (Izzo & Biscani) | MPL-2.0 (the original's licence) |
| `src/baselines/gooding_full.hpp` | line-by-line port of Gooding's VLAMB/XLAMB/TLAMB as transcribed in the Fortran Astrodynamics Toolkit (Jacob Williams) | BSD-3-Clause (the toolkit's licence; notice below) |
| `tools/tablegen/verify/gooding_tlamb.hpp` | port of Gooding's TLAMB, same source | BSD-3-Clause |
| ivLam / ivLam2 (Russell) | **not included**; `validation/fetch_baselines.sh` downloads them from Zenodo (checksums pinned) | GPL-3.0 |
| Fastlambert 0.2.0 (Lundeen Cahilly) | **not included**; fetched at a pinned commit. g-lam's exact r1 × r2 follows an idea from it; the code is g-lam's own (`docs/version_2.md` §7) | MIT |
| Fortran Astrodynamics Toolkit, kep3, lamberthub, Vallado's software | **not included**; fetched at pinned commits by `validation/fetch_baselines.sh` | BSD-3-Clause, MPL-2.0, GPL-3.0, AGPL-3.0 |

Fortran Astrodynamics Toolkit notice: Copyright (c) 2014-2025, Jacob Williams. All rights
reserved. Redistribution and use in source and binary forms, with or without modification,
are permitted provided that the conditions of the BSD-3-Clause licence are met.

## Benchmark-only ports added 2026-11-26 (`src/baselines/classic.hpp`)
These ports are used only by the benchmark harness and are never linked into the g-lam library.
They are derived works of copyleft code and are distributed under the original licences
(GPL-3.0 and AGPL-3.0, texts in `LICENSES/`), not under g-lam's Apache-2.0. Each file states its
licence in an SPDX header.

- **lamberthub** (J. Martinez Garrido et al.), GPL-3.0, https://github.com/jorgepiloto/lamberthub,
  commit 5010709. Ported: `mcelreath2025`, `avanzini2008`, `gauss1809`. lamberthub's
  `vallado2013` derives from poliastro (MIT); it was not used.
- **Fundamentals of Astrodynamics and Applications software** (D. Vallado; CelesTrak),
  AGPL-3.0, https://github.com/CelesTrak/fundamentals-of-astrodynamics, commit 8605af6.
  Ported: `lambertuniv`, `lambertbattin`, `lambhodograph`, `findc2c3`, `kbattin`, `seebattin`.
- **JPL "Approximate Positions of the Planets"** (E. M. Standish), Table 1 element values, used
  as input data for the porkchop scenarios (`data/scenarios/src/jpl_approx_pos_table1.txt`),
  from https://ssd.jpl.nasa.gov/planets/approx_pos.html.

## Data
- **Orbital elements of real bodies** (`validation/gen_scenarios_real.py`): approximate published
  values, rounded, for Bennu, Apophis, Didymos, Ryugu, Eros, 67P/Churyumov–Gerasimenko,
  1I/'Oumuamua and the Saturnian moons; physical constants (GM of the Sun, Earth, Saturn) are
  the usual published values. They define representative geometry only.
- **Textbook test cases** (`tests/`): Curtis, *Orbital Mechanics for Engineering Students*,
  Example 5.2; Vallado, *Fundamentals of Astrodynamics and Applications* (4th ed.), Example 7-5.
  Only the published input and output numbers are used.

## Solver survey, added 2026-11-27 (`src/survey/`, `build_survey.sh`, `docs/solver_survey.md`)
Benchmark only; never linked into the g-lam library. Third-party sources are fetched by
`validation/fetch_baselines.sh` and are not redistributed.

- **EXCALI, ConfluentContour, Exact-Solution-Comparison** (Ossama Abdelkhalik's lab, Iowa State
  University; github.com/Ossama-Abdelkhalik-Lab), commits 6e51944 and 5eea3af (EXCALI, with g-lam 2.0 and 2.1), 8b0194a, 1827e07. The
  repositories carry **no licence file**, so all rights are reserved by their authors. They are
  compiled and run locally for benchmarking only. `src/survey/fwrap_survey.f90` is our own C shim.
- **FEX-Lambert** (Rody Oldenhuis), BSD-2-Clause, github.com/rodyo/FEX-Lambert, commit f220826.
  `src/survey/fex_lambert.hpp` is a C++ port. Notice: Copyright (c) 2018, Rody Oldenhuis. All
  rights reserved. Redistribution and use in source and binary forms, with or without
  modification, are permitted provided that the conditions of the BSD-2-Clause licence are met.
- **lamberthub**, GPL-3.0, commit 5010709: `src/survey/lh_ports.hpp` ports `thorne2004` and
  `der2011` and is a GPL derivative, distributed under GPL-3.0. Its `brentq` is a transcription of
  SciPy's `brentq.c` (Copyright (c) 2001-2002 Enthought, Inc. 2003, SciPy Developers;
  BSD-3-Clause, `LICENSES/BSD-3-Clause_SciPy.txt`). `tools/survey_lamberthub.py` imports lamberthub unchanged; numba is replaced
  by a pass-through stub (`tools/survey_stub/`).

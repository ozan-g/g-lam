# What the tables cost: size, memory, cache

g-lam 2.1 is fast because it reads the solution from tables. This page says how large they are, how much of them a program touches, and what is left of the speed when the
processor's cache is busy with other data.

**In short:** 8 MB in the library file, nothing computed at start-up, one look-up per solve. A million typical problems touch 0.9 MB, and 90% of them 0.45 MB. With other data
competing for the cache a solve gets slower by up to a factor of two, and stays ahead of EXCALI's. A single solve when nothing at all is in the cache is slower *with* the tables than without.

Everything here was measured on **one Apple M2** performance core (128 KB L1 data cache, 16 MB L2 shared by four cores; it has no L3 of its own). Other processors have smaller L2 caches:
`src/bench/table_cost.cpp` measures the same on yours, and the kits for Windows and Linux run it ([windows/README.md](../windows/README.md)).

## 1. Size

| | g-lam 2.1 | ivLam1 (zero revolutions, hi-res) | ivLam2 | EXCALI |
|---|---|---|---|---|
| tables | **8.1 MB**, every M | 68 MB, M = 0 only (930 MB with M = 1 to 10) | 1.0 MB | none |
| where | in the library file | read from a file at start | read from a file at start | |
| made | in advance, by the programs in `tools/tablegen/direct/`; the results are in `src/direct/` | in advance | in advance | |

g-lam's 8.1 MB: 1.56 MB for M = 0, 0.77 MB each for M = 1 and M = 2, 4.92 MB for all M ≥ 3, 0.08 MB of indices.

- **Building the library** takes about a minute, the tables included; a user of the Python wheel or of a built library does not see it.
- **At start-up** nothing is computed or copied. The operating system reads the pages of the file that are used, when they are used. The first solve of a process took 24–40 ms from a slow external
  hard disk, where that reading is all of it.
- **Memory in use** (resident) grows by 0.1 MB at the first solve and by 8 MB once 400,000 random problems of every kind have visited all of the tables.
- **One exception:** after 2,500 problems at the same M ≥ 3, a table for that M is made and kept (0.7 MB each, at most 32 of them).

## 2. How much is touched

One solve reads one cell of 832 bytes (13 cache lines of 64 bytes) and one entry of an index; for M ≥ 1 also 176 bytes for the minimum time. Which cells depends on the problems (`validation/v21/edge_cases.cpp`, mode `cells`):

| problems | all cells touched | 90% of the solves use | answered by the tables |
|---|---|---|---|
| typical, M = 0 (1,000,000) | 864 kB | 443 kB | 99.87% |
| very long flights, M = 0 | 74 kB | | |
| angles near 0°, M = 0 | 119 kB | | |
| Earth–Mars porkchop | 267 kB | | 99.54% |
| M = 1 | 445 kB | 98 kB | 98.58% |
| M = 5 / 20 / 1000 | 408 / 411 / 388 kB | | 96.6 / 96.5 / 96.5% |

So the working set is larger than L1 on any processor, and fits in an L2 cache of 1 MB; with 512 KB (AMD Zen 3, for example) most solves would find their cell there and the rest in L3. The part about 512 KB is arithmetic, not a measurement; on such a processor (Ryzen 5 5500) the time per solve at M = 0 rose from 70 ns with 64 different problems to 76 with 200,000, and without tables from 116 to 125 (`results/ryzen5500/table_cost_gcc.txt`).

## 3. Repeated and new problems

A benchmark that repeats a few problems flatters any solver: the branch predictor learns them and their cells stay in L1. Nanoseconds per solve, one solution per call, problems in a fixed random order:

| | different problems | g-lam with tables | C++ headers, no tables | EXCALI |
|---|---|---|---|---|
| M = 0 | 64 | 49 | 79 | 107 |
| | 4,096 | 58 | 89 | 121 |
| | 200,000 | **57** | 90 | 128 |
| M = 1 to 3 | 64 | 86 | 174 | 148 |
| | 4,096 | 93 | 174 | 156 |
| | 200,000 | **93** | 175 | 159 |

The published times use 100,000 to 1,000,000 different problems, so they are the bottom rows.

## 4. With other data in the cache

In a trajectory program the solver shares the cache. Here 32 random lines of a block of other data are read between any two solves; the time of that reading alone is subtracted.
Two runs of the program, where they differ:

| other data | M = 0: tables | headers | EXCALI | M = 1 to 3: tables | headers | EXCALI |
|---|---|---|---|---|---|---|
| up to 1 MB | **56–59** | 89–93 | 135–138 | **83–88** | 163–166 | 160–164 |
| 4 MB | **63** | 92 | 137 | **89–90** | 165–166 | 163–164 |
| 16 MB (all of L2) | **81–87** | 99–110 | 138–149 | **107–108** | 180–184 | 171–173 |
| 64 MB (main memory) | 96–112 | **90–102** | 130–141 | **114–138** | 177–196 | 166–181 |

The advantage over the same solver without tables shrinks as the cache fills, and for M = 0 it is gone when nearly every read goes to main memory.

**One solve with nothing in the cache** (96 MB of other data read before it; median of 200, two runs), nanoseconds:

| | tables | headers | EXCALI |
|---|---|---|---|
| M = 0 | 2,000–2,292 | **1,375–1,625** | 1,542–1,833 |
| M = 1 to 3 | 1,959–2,500 | 1,583–1,875 | **1,417–1,708** |

Here the tables cost about 0.4–0.7 µs. A program that solves one problem now and then, between large amounts of other work, gains nothing from them; it does not lose much either. The next solves are fast again.

What happens to the time at the edges of the tables: [generalisation.md](generalisation.md) §5.

## 5. Are they in use?

| | |
|---|---|
| Python | `python -c "import geelam; print(geelam.uses_tables())"` |
| C++ | `glam::uses_tables()` |
| C | `glam_uses_tables()` |
| MATLAB, Octave | `glam_mex('tables')` |

They are not in use in C++ that links `glam::glam` instead of `glam::tables`, in a library built with `GLAM_DIRECT=OFF`, and on x86-64 processors without AVX2 and FMA. The answers are as accurate; the speed is that of 2.0.

Raw output: [`results/v21/table_cost.txt`](../results/v21/table_cost.txt).

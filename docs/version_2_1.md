# What is new in g-lam 2.1

Version 2.1 adds a second solver. It reads the answer from a table to full accuracy, where 2.0 reads a guess and then iterates.
Nothing was removed and no interface changed. Version 2.1.0 had it in the C library and the Python package, on Linux and macOS.
Since 2.1.1 it is also in Windows builds with any compiler, in C++ (link `glam::tables`; [install.md](install.md)) and in the MATLAB/Octave interface.

| | 2.0 | 2.1 |
|---|---|---|
| zero revolutions, typical problems, ns per call | 91 | **60** |
| zero revolutions, 8 timing sets, CPU cycles per call | 265–367 | **176–203** (30–46% fewer) |
| one multi-revolution solution, M = 1 to 100,000 | 563–609 | **305–307** (45–50% fewer) |
| batch, one thread, zero revolutions, cycles per problem | 118–204 | **64–87** (1.5–2.4× the throughput) |
| batch, one thread, one multi-revolution branch | 223–234 | **85–86** (2.6–2.7×) |
| the same, a batch that returns both branches, per solution | – | **68–69** |
| batch, typical zero-revolution problems, 1 / 4 / 8 threads, million per second | 27 / 98 / 118 | **39 / 142 / 164** |
| batch, M = 1, one branch, 1 / 4 / 8 threads, million per second | 15 / 54 / 64 | **39 / 144 / 157** |
| library file, Apple Silicon | 0.4 MB | 8.8 MB |

100 cycles take about 29 ns. One Apple M2 core, Clang, through the public C functions, called the same way for both versions: `validation/v21/timing.cpp`, all sets in
[`results/v21/timing_m2.txt`](../results/v21/timing_m2.txt).

**C++ and MATLAB** gain as much. Nanoseconds per problem, same computer, one thread ([`results/v21/interfaces_m2.txt`](../results/v21/interfaces_m2.txt)):

| | without the tables | with them |
|---|---|---|
| `glam::solve`, zero revolutions / M = 1 | 88 / 175 | **58 / 73** |
| `glam::solve_batch`, zero revolutions / M = 1 | 36 / 68 | **25 / 25** |
| `glam_solve` in Octave, 200,000 problems in one call, zero revolutions / M = 1 | 120 / 285 | **32 / 35** |

The Octave row compares with 2.1.0, which also solved the problems of a call one by one; they now go through the batch solver.

New calls:
- **One batch, different settings per problem.** `glam_solve_rows`; in Python `mu`, `M`, `branch` and `retrograde` of `geelam.solve` may be arrays.
- **Both multi-revolution solutions at once.** `glam_solve_both`, `glam_solve_both_batch`, `geelam.solve_both`.

## 1. How it works

Lambert's problem comes down to one unknown, x, that depends on two numbers: λ (the geometry) and T (the time of flight). 2.0 guesses x from a
table and corrects the guess twice with the time equation. The direct solver never evaluates the time equation.

- **Zero revolutions.** T·x, less σ² for λ > 0, is smooth down to T = 0. On each of 1,693 cells it is a polynomial in λ and T with 96
  coefficients. Cells are found from the exponent bits of T and of σ²/λ², without a logarithm or a division.
- **M ≥ 1.** x is a polynomial in λ and h = tan(φ/2), where cos φ = (T_min/T)^(1/3). In that coordinate the two branches join smoothly
  at the minimum time, and very long flights are not special. T_min(λ) comes from a table of its own.
- **Any M.** M = 1 and 2 have their own tables. One more table covers every M ≥ 3 as a series in 1/M. After 2,500 problems at the same M it is
  reduced to a table for that M, kept in memory (0.7 MB each, at most 32). Until then only the cells needed are reduced, with the same
  operations, so an answer does not depend on what was solved before.
- **Velocities** are linear in x and y = √(σ² + λ²x²), so their coefficients are prepared while x is being looked up.

**Where the tables stop**, the 2.0 solver takes over: |λ| above about 0.985 with M ≥ 1 (endpoints close together), within a relative 1e-5 of the
minimum time, and extreme flight times. Also for `plane_normal`, for the derivatives, and on x86-64 processors without AVX2 and FMA. The answers are as good there; only the speed is that of 2.0.

A problem gives the same bits alone, in any batch, with any number of threads, and through any of the calls, in C and in C++.

## 2. Accuracy

[`results/v21/accuracy.txt`](../results/v21/accuracy.txt), made by `validation/v21/accuracy.cpp`: 58 sets, 3.9 million solutions, checked against high-precision references.
- No error above 1e-8. The largest is 1.8e-11, on the near-singular multi-revolution set, as in 2.0.
- The typical (median) error is 2–4e-16. On the constructed multi-revolution set it is 3.0e-16, against 2.8e-16 in 2.0.
- Whether a solution exists is decided as by the reference on every problem.
- The error estimate is above the true error for every solution; the largest ratio is 0.42.
- All five ways of asking (single, batch, per-row, both, both in a batch) give the same bits.

Further checks:
- 55 million random problems, ordinary and extreme, against 2.0: no difference beyond rounding (`validation/v21/against_v2.py`).
- The targeted search for defects (`validation/hunt.py`), short version, 11,087 problems: no failure.
- The tables against 80-bit arithmetic at 0.78 million random points: x within 7.2e-16, T_min within 4.5e-16 relative
  ([`results/v21/tables.txt`](../results/v21/tables.txt), `validation/v21/tables.cpp`).
- Address, undefined-behaviour and thread sanitizers.
- C++ with the tables against the C library on all 58 sets: the same bits (`validation/v21/headers.cpp`).
- Windows, with Microsoft's compiler, Clang and GCC: the same 58 sets, no failure ([`results/windows_github/`](../results/windows_github/README.md)).

**Next to other solvers:** [results_v2_1.md](results_v2_1.md).

## 3. What the checks found before release

- **Wrong answers near 180°.** The cell was selected with λ² computed as 1 − σ², which rounding can make negative when the endpoints are almost
  opposite. 1,287 of the 163,849 near-singular problems got a wrong orbit with status `ok`. λ² is now λ·λ. The smaller test sets had
  all passed; only the large one showed it. A test now covers this geometry.
- **Solutions declared missing.** For M ≥ 3 and |λ| above 0.985 the table of minimum times was off by up to 8e-10, because the generator had checked the
  series in λ but not the one in 1/M. The generator now compares every entry and every cell with the exact value and leaves out those that miss.

## 4. Whose ideas

Reading the solution of Lambert's problem from a table by interpolation is R. P. Russell's idea (ivLam, 2019 and 2022). The coordinates, the tables, the
programs that make them (`tools/tablegen/direct/`) and the code are g-lam's own. The formulation and the exact cross product
are credited in [version_2.md](version_2.md) §7.

## 5. Making the tables

The files in `src/direct/` are embedded in the library when it is compiled. To make them again, on a computer with 80-bit `long double` (x86-64, or
Apple Silicon with `-arch x86_64`), build the programs in `tools/tablegen/direct/` with `-O3 -std=c++17 -pthread` and run:

```bash
gen_zero zero.bin 2e-16 12,8,4 -16 21 -14 18
LMAX=0.985 gen_multi m1.bin 2e-16 12,8,4 1 -8 64 32
LMAX=0.985 gen_multi m2.bin 2e-16 12,8,4 2 -8 64 32
LMAX=0.985 gen_shared m3up.bin 1.7e-16 12,8,4 3 14 32 3e-17
gen_half half.bin
```

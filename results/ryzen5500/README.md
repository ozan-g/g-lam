# The benchmark kit on an AMD Ryzen 5 5500, 31 December 2026

One run of `windows/RUN_ME.bat` of g-lam 2.2.0 on a PC with Windows 10 (`sysinfo.txt`), GCC 16.2.0 and Clang 23.1.5. Summary: [docs/results_ryzen.md](../../docs/results_ryzen.md).

- **Files** are those of the results zip, with Unix line endings. The console and build logs are left out because they name the computer and its user.
- **Not run:** the 2.6 million constructed problems and the derivative references, which the downloaded repository does not contain, and the timing of the mission scenarios.
- **Another program** was busy on another processor until 02:07, that is, in the first half hour of `timing_gcc.csv`. The table steps were repeated afterwards (`events.log`).
- **`table_cost_clang.txt` is not used.** It agrees with the GCC file almost to the nanosecond, although the two builds differ by about 10% in `timing_*.csv`. The cause is not known.
  The program now prints the compiler that built it.
- **Never read as wins:** `exact_v22` on `hyperbolic` (24 ns, and 5,000 of 5,000 problems failed) and `ivlam1_hires` on `nearsame` (75 ns, 3,457 of 5,000 failed).
- **Unit tests, Clang:** `batch` failed with and without the tables, in 2.2.0; fixed in 2.2.1. See "Threads in one Clang kit for Windows" in [docs/limitations.md](../../docs/limitations.md) §3.

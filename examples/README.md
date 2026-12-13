# Examples

Python (run from this folder after `pip install .` at the repository root):

| script | what it shows |
|---|---|
| `python/01_first_transfer.py` | one Lambert problem in km/s (Curtis Example 5.2); the orbit you found; retrograde; errors |
| `python/02_porkchop.py` | an Earth–Mars porkchop plot: 70,000 problems in one batch call (saves `porkchop.png`) |
| `python/03_multirev.py` | multi-revolution transfers: `max_revolutions`, `minimum_tof`, every solution with `solve_all` |
| `python/04_sensitivities.py` | exact derivatives: the gradient of launch energy with respect to dates, and a Newton optimisation of the transfer |
| `python/05_batch_speed.py` | throughput from Python on one and on all cores |
| `python/planets.py` | small helper: JPL approximate planetary positions (used by 02 and 04) |

Each script checks its own result and exits with an error if something is wrong; CI runs them
all. `--quick` runs a smaller grid.

C++ and C (built by CMake as `example_cpp`, `example_porkchop`, `example_c`):

| file | what it shows |
|---|---|
| `cpp/basic.cpp` | the C++ API: `solve`, `solve_all`, `max_revolutions`, `sensitivities` |
| `cpp/porkchop.cpp` | a porkchop grid in C++ |
| `c/basic.c` | the C API |

MATLAB / Octave: see `matlab/glam_test.m` and the help text of `glam_solve`
(`help glam_solve`).

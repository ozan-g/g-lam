# Installing g-lam

g-lam is a C++17 header-only library with a C shared library and Python and MATLAB/Octave
interfaces on top. It has no dependencies beyond a C++17 compiler (and NumPy for Python).

| you want | do this |
|---|---|
| Python | `pip install .` in the source tree (compiles the library, about 10 s) |
| C++ in a CMake project | `find_package(glam)` after `cmake --install`, or `add_subdirectory`, or `FetchContent` |
| C++ without CMake | add `include/` to the include path; `#include <glam/lambert.hpp>` |
| C or another language with a C FFI | build `libglam` with CMake; header `include/glam/glam_c.h` |
| MATLAB or GNU Octave | `cd matlab; glam_build` |

Tested in continuous integration on Linux (GCC and Clang), macOS (Apple Clang) and Windows
(MSVC), with Python 3.9 to 3.13 and GNU Octave (`.github/workflows/ci.yml`).

## Python

Requirements: Python ≥ 3.9 and a C++17 compiler (Linux: `g++`; macOS: Xcode command-line tools,
`xcode-select --install`; Windows: Visual Studio Build Tools with "Desktop development with C++").
pip fetches CMake and the build backend automatically.

```bash
git clone https://github.com/ozan-g/g-lam.git
cd g-lam
python -m pip install .
```

To also run the tests and the independent validation:

```bash
python -m pip install ".[test]"
python -m pytest tests/python
python -m geelam.validate --n 2000
```

Check the installation:

```python
>>> import geelam
>>> geelam.solve([1, 0, 0], [0, 1, 0], tof=1.0)
(array([-0.50977686,  1.28686135,  0.        ]), array([-1.28686135,  0.50977686,  0.        ]))
```

Prebuilt wheels (no compiler needed) are attached to each
[GitHub release](https://github.com/ozan-g/g-lam/releases); install one with `pip install g_lam-<version>-<platform>.whl`. The
package is not on PyPI yet (see `docs/releasing.md`).

**Distribution name and import name.** The package installs as `g-lam` and is imported as
`geelam`. (The name `glam` is taken on PyPI by an unrelated package.)

## C++ with CMake

**Installed package:**

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build          # unit tests, examples
cmake --install build --prefix /your/prefix
```

```cmake
find_package(glam 2.2.1 CONFIG REQUIRED)
target_link_libraries(your_target PRIVATE glam::tables)   # C++ API with the solution tables (fastest; adds 8 MB)
target_link_libraries(your_target PRIVATE glam::glam)     # or: C++ API, headers only
target_link_libraries(your_c_target PRIVATE glam::glam_c) # C shared library
```

**Vendored or fetched:**

```cmake
include(FetchContent)
FetchContent_Declare(glam GIT_REPOSITORY https://github.com/ozan-g/g-lam.git GIT_TAG v2.2.1)
FetchContent_MakeAvailable(glam)
target_link_libraries(your_target PRIVATE glam::tables)
```

`glam::tables` is a static library with the definition `GLAM_USE_TABLES`. The code you write is the same; `glam::uses_tables()` tells whether
the tables are in use. Link it to every part of a program that includes the headers, or to none: all files must agree on `GLAM_USE_TABLES`.

When g-lam is a subproject, its tests and examples are not built.

**CMake options:**

| option | default | meaning |
|---|---|---|
| `GLAM_BUILD_C_LIBRARY` | ON | build `libglam` (C API) |
| `GLAM_DIRECT` | ON | build the tables of 2.1 into `libglam` and `glam::tables` ([version_2_1.md](version_2_1.md)); adds about 8 MB |
| `GLAM_BUILD_TESTS` | ON at top level | unit tests (`ctest`) |
| `GLAM_BUILD_EXAMPLES` | ON at top level | C and C++ examples |
| `GLAM_INSTALL` | ON at top level | install rules, `glamConfig.cmake`, `glam.pc` |
| `GLAM_NATIVE` | OFF | `-march=native`/`-mcpu=native` for the targets built here (not for redistributable binaries) |

A `glam.pc` file is installed for pkg-config users.

## C++ without CMake

Headers only:

```bash
c++ -std=c++17 -O2 -Ipath/to/g-lam/include your_code.cpp -pthread
```

`-pthread` is only needed if you use `glam::solve_batch`.

With the tables, compile three more files once and define `GLAM_USE_TABLES` for your own (GCC or Clang; on ARM leave out `-mavx2 -mfma`;
with Microsoft's compiler use CMake):

```bash
G=path/to/g-lam
c++ -std=c++17 -O2 -ffp-contract=off -mavx2 -mfma -DGLAM_TABLE_DIR="\"$G/src/direct\"" -c $G/src/glam_direct.cpp $G/src/glam_isa.cpp
c++ -std=c++17 -O2 -DGLAM_USE_TABLES -I$G/include your_code.cpp $G/src/glam_tables.cpp glam_direct.o glam_isa.o -pthread
```

`-mavx2 -mfma` is for those two files only: they run after a check of the processor, so the program still works on older ones.

**Compiler flags:**
- **Do not use `-ffast-math` or `-Ofast`.** g-lam's cancellation-free formulas need IEEE
  arithmetic, and those flags allow the compiler to undo them. The headers stop the build with
  an `#error` if `__FAST_MATH__` is defined. You can override this with `GLAM_ALLOW_FAST_MATH`,
  but nothing is validated under that override.
- `-O2` or `-O3` are both fine.
- **On x86-64, headers only: use `-march=native` or `-mavx2 -mfma`.** The fast kernel needs AVX2 and FMA; without them
  C++ code uses the slower scalar solver. With the tables, and in the C library, Python and MATLAB, the choice is made at run time. ARM
  needs no flag.
- **GCC: add `-ffp-contract=off`** if batch and single results must agree to the last bit. The C library
  is built with it. Accuracy is the same either way.

## MATLAB and GNU Octave

```matlab
>> cd g-lam/matlab
>> glam_build      % compiles glam_mex (needs a C++17 compiler configured for mex / mkoctfile)
>> glam_test       % runs the interface tests, including 3,248 high-precision reference cases
>> [v1, v2] = glam_solve([5000; 10000; 2100], [-14600; 2500; 7000], 3600, 398600)
```

`glam_build` includes the tables; `glam_mex('tables')` returns true when they are in use. `glam_build('notables')` leaves them out.

For MATLAB, set up a supported compiler first with `mex -setup C++`. Add the `matlab` folder to
your path with `addpath` to use g-lam from anywhere.

## Troubleshooting

| symptom | cause and fix |
|---|---|
| `ImportError: g-lam: the compiled library was not found` | You are importing the source folder `python/geelam` instead of the installed package. Run `pip install .` and import from outside the source tree, or set `GLAM_LIBRARY` to the built `libglam`. |
| `#error "g-lam must not be compiled with -ffast-math"` | Remove `-ffast-math` / `-Ofast` for the files that include g-lam. |
| pip build fails with "no C++ compiler" | Install a compiler (see the requirements above). |
| Windows: `glam.dll` not found by your C program | Put `glam.dll` next to your executable, or on `PATH`. |
| `ModuleNotFoundError: mpmath` with `python -m geelam.validate` | `pip install mpmath` (the validator needs it; the solver does not). |

# Contributing

Bug reports, independent checks and fixes are welcome.

## Reporting a bug

Open an issue with:
- the inputs (r1, r2, tof, mu, and any options such as revolutions, branch, direction or plane
  normal), each printed with 17 significant digits so the problem can be reproduced exactly;
- what g-lam returned (status and values) and what you expected;
- the g-lam version, the interface used (C++, C, Python or MATLAB), compiler and platform.

[docs/independent_validation.md](docs/independent_validation.md) ("What would falsify these
claims") lists the results that count as bugs. For accuracy reports, please include the
conditioning κ from `geelam.validate.conditioning`, so that a solver error can be told apart from
an ill-conditioned problem.

## Running the tests

```bash
cmake -S . -B build && cmake --build build && ctest --test-dir build
python -m pip install ".[test]" && python -m pytest tests/python
python -m geelam.validate --n 2000
```

[docs/install.md](docs/install.md) covers compilers and options;
[docs/reproducing.md](docs/reproducing.md) covers the full benchmark.

## Changing the code

- Keep the public interfaces stable (`include/glam/lambert.hpp`, `include/glam/glam_c.h`, the
  `geelam` package, the `glam_*` MATLAB functions); see [CHANGELOG.md](CHANGELOG.md) for the
  versioning rule.
- Add a test for every fixed bug, with the failing inputs.
- A change that affects accuracy or speed should say how it was measured.
- Do not build with `-ffast-math`; the library rejects it at compile time.

## Licence of contributions

g-lam is licensed under the [Apache License 2.0](LICENSE). Unless you state otherwise, any
contribution you submit is licensed under the same terms (section 5 of the licence).

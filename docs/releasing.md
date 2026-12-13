# Releasing

1. Update `include/glam/version.hpp`. It is the only place the version is set; CMake, the
   Python package and the C library read it from there.
2. Update `CHANGELOG.md` and `CITATION.cff`.
3. Run the full local checks:
   ```bash
   cmake -S . -B build && cmake --build build && ctest --test-dir build
   pip install ".[test]" && pytest tests/python && python -m geelam.validate --n 5000
   ```
4. Tag and push: `git tag v1.0.0 && git push origin v1.0.0`. The `Release` workflow:
   - builds wheels for Linux x86-64, macOS x86-64 and arm64, and Windows x86-64, plus the sdist;
   - tests every wheel;
   - attaches them to a GitHub release.
5. **PyPI (not automatic).** Publishing is public and irreversible, because a version number
   can never be reused. When the maintainer decides to publish:
   ```bash
   pip install twine && twine upload dist/*
   ```
   Alternatively, add a trusted-publishing job to `release.yml`.
6. Optional: archive the release on Zenodo to get a DOI, and add the DOI to `CITATION.cff`.

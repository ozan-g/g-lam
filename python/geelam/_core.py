# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
"""ctypes binding to the g-lam C library (libglam). Users import from :mod:`geelam`."""
from __future__ import annotations

import ctypes
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_NAMES = {"darwin": ["libglam.dylib", "libglam.1.dylib"], "win32": ["glam.dll", "libglam.dll"]}.get(
    sys.platform, ["libglam.so", "libglam.so.1"])


def _load() -> ctypes.CDLL:
    """Load the shared library: next to this file (installed package), or from $GLAM_LIBRARY."""
    env = os.environ.get("GLAM_LIBRARY")
    candidates = ([env] if env else []) + [os.path.join(_HERE, n) for n in _NAMES]
    for p in candidates:
        if p and os.path.exists(p):
            return ctypes.CDLL(p)
    raise ImportError(
        "g-lam: the compiled library was not found next to the Python package. Install the package with "
        "`pip install .` from the source tree (this compiles it), or set GLAM_LIBRARY to the path of "
        f"{_NAMES[0]}. Looked in: {candidates}")


lib = _load()
D = ctypes.POINTER(ctypes.c_double)
I = ctypes.POINTER(ctypes.c_int)
c_int, c_double = ctypes.c_int, ctypes.c_double

lib.glam_version.restype = ctypes.c_char_p
lib.glam_version.argtypes = []
lib.glam_uses_tables.restype = c_int
lib.glam_uses_tables.argtypes = []
lib.glam_status_string.restype = ctypes.c_char_p
lib.glam_status_string.argtypes = [c_int]
lib.glam_solve.restype = c_int
lib.glam_solve.argtypes = [D, D, c_double, c_double, c_int, c_int, c_int, D, D]
lib.glam_solve_plane.restype = c_int
lib.glam_solve_plane.argtypes = [D, D, c_double, c_double, D, c_int, c_int, c_int, D, D]
lib.glam_solve_all.restype = c_int
lib.glam_solve_all.argtypes = [D, D, c_double, c_double, c_int, c_int, c_int, D, D, I, I]
lib.glam_max_revolutions.restype = c_int
lib.glam_max_revolutions.argtypes = [D, D, c_double, c_double, c_int]
lib.glam_minimum_tof.restype = c_double
lib.glam_minimum_tof.argtypes = [D, D, c_double, c_int, c_int]
lib.glam_solve_sens.restype = c_int
lib.glam_solve_sens.argtypes = [D, D, c_double, c_double, c_int, c_int, c_int, c_int, D, D, D, D]
lib.glam_error_estimate.restype = c_double
lib.glam_error_estimate.argtypes = [D, D, c_double, D, D, D]
lib.glam_solve_batch.restype = c_int
lib.glam_solve_batch.argtypes = [c_int, D, D, D, c_double, c_int, c_int, c_int, D, D, I, c_int]
lib.glam_solve_both.restype = c_int
lib.glam_solve_both.argtypes = [D, D, c_double, c_double, c_int, c_int, D, D, D, D]
lib.glam_solve_rows.restype = c_int
lib.glam_solve_rows.argtypes = [c_int, D, D, D, D, I, I, I, D, D, I, c_int]
lib.glam_solve_both_batch.restype = c_int
lib.glam_solve_both_batch.argtypes = [c_int, D, D, D, c_double, c_int, c_int, D, D, D, D, I, c_int]
lib.glam_solve_sens_batch.restype = c_int
lib.glam_solve_sens_batch.argtypes = [c_int, D, D, D, c_double, c_int, c_int, c_int, c_int, D, D, D, D, I, c_int]

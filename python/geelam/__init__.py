# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
"""g-lam: a fast, robust Lambert solver with exact first- and second-order sensitivities.

Lambert's problem: given two positions ``r1``, ``r2``, a time of flight ``tof`` and the
gravitational parameter ``mu``, find the velocities ``v1`` (at r1) and ``v2`` (at r2) of the
two-body orbit that connects them. Any consistent units can be used.

Quick start::

    >>> import geelam
    >>> v1, v2 = geelam.solve([1, 0, 0], [0, 1, 0], tof=1.0)                 # canonical units, mu = 1
    >>> v1, v2 = geelam.solve(r1_km, r2_km, 3600.0, mu=398600.4418)          # km, s, km^3/s^2
    >>> v1, v2 = geelam.solve(r1, r2, tof, mu, M=2, branch="short")          # 2 complete revolutions
    >>> for s in geelam.solve_all(r1, r2, tof, mu, Mmax=10): print(s.M, s.branch, s.v1)
    >>> v1, v2, J, H = geelam.sensitivities(r1, r2, tof, mu, order=2)        # J: 6x7, H: 6x7x7

Batch form: pass ``r1``, ``r2`` of shape (n, 3) and ``tof`` of shape (n,) (or a scalar) to solve
n problems in one multi-threaded call; the result then also contains a status array. ``mu``, ``M``,
``branch`` and ``retrograde`` may then be arrays of shape (n,) too, one value per problem.

Conventions (shared with the C, C++ and MATLAB interfaces):

* ``retrograde=False``: the motion is counter-clockwise about +z (angular momentum with positive z
  component). This selects whether the transfer angle is below or above 180 degrees.
* ``M``: number of complete revolutions. For M >= 1 there are two solutions or none:
  ``branch="short"`` (short-period, smaller semi-major axis) and ``branch="long"``
  (long-period, larger semi-major axis).
* Sensitivities: z = (v1, v2), y = (r1, r2, tof); ``J[j, i] = dz_j/dy_i``,
  ``H[j, i, k] = d2z_j/dy_i dy_k``.

Errors raise subclasses of :class:`GlamError` (single problems) or are reported per problem in
the status array (batches): ``OK`` (0), ``NO_SOLUTION`` (1), ``INVALID_INPUT`` (2),
``DEGENERATE_GEOMETRY`` (3), ``NOT_CONVERGED`` (4). All calls are thread-safe.
"""
from __future__ import annotations

from typing import List, NamedTuple, Union

import ctypes

import numpy as np

from . import _core

__all__ = [
    "solve", "solve_both", "solve_all", "sensitivities", "mu_sensitivities", "error_estimate", "max_revolutions", "minimum_tof", "status_string", "version", "uses_tables",
    "Solution", "GlamError", "InvalidInputError", "DegenerateGeometryError", "NoSolutionError",
    "ConvergenceError", "NoSolution", "OK", "NO_SOLUTION", "INVALID_INPUT", "DEGENERATE_GEOMETRY",
    "NOT_CONVERGED", "__version__",
]

OK, NO_SOLUTION, INVALID_INPUT, DEGENERATE_GEOMETRY, NOT_CONVERGED = 0, 1, 2, 3, 4

__version__ = _core.lib.glam_version().decode()


# ------------------------------------------------------------------------------------- errors
class GlamError(Exception):
    """Base class of every g-lam error. ``status`` holds the numeric status code."""
    status = -1


class InvalidInputError(GlamError, ValueError):
    """Non-finite value, tof <= 0, mu <= 0, M < 0, a zero position vector, or a malformed array."""
    status = INVALID_INPUT


class DegenerateGeometryError(GlamError, ValueError):
    """r1 and r2 are collinear to within rounding (transfer angle 0 or 180 degrees): the plane is undefined."""
    status = DEGENERATE_GEOMETRY


class NoSolutionError(GlamError, ValueError):
    """No solution with M revolutions: the time of flight is below the minimum (see minimum_tof)."""
    status = NO_SOLUTION


class ConvergenceError(GlamError, ArithmeticError):
    """The iteration failed. Never observed in validation; please report the inputs."""
    status = NOT_CONVERGED


NoSolution = NoSolutionError  # backwards-compatible name (g-lam 0.9)

_ERRORS = {NO_SOLUTION: NoSolutionError, INVALID_INPUT: InvalidInputError,
           DEGENERATE_GEOMETRY: DegenerateGeometryError, NOT_CONVERGED: ConvergenceError}


def status_string(status: int) -> str:
    """Human-readable description of a status code."""
    return _core.lib.glam_status_string(int(status)).decode()


def _raise(status: int) -> None:
    if status != OK:
        raise _ERRORS.get(status, GlamError)(status_string(status))


def version() -> str:
    """The library version, e.g. '2.2.0'."""
    return __version__


def uses_tables() -> bool:
    """True if solutions are read from the tables, the fast way. False on a processor without AVX2 and FMA, or if the
    library was built without tables. Answers are as accurate either way; check this before timing anything."""
    return bool(_core.lib.glam_uses_tables())


class Solution(NamedTuple):
    """One Lambert solution: M complete revolutions; branch 0 (M = 0), "short" or "long"."""
    M: int
    branch: Union[int, str]
    v1: np.ndarray
    v2: np.ndarray


# ------------------------------------------------------------------------------------- helpers
ArrayLike = Union[np.ndarray, list, tuple]


def _ptr(a):
    """Pointer to a numpy array's data (batch paths)."""
    return None if a is None else a.ctypes.data_as(_core.D)


_D3 = ctypes.c_double * 3


def _reject(a, name: str) -> None:
    """Refuse what float() would silently change: complex values lose their imaginary part, masked arrays their mask."""
    if isinstance(a, np.ndarray):
        if a.dtype.kind == "c":
            raise InvalidInputError(f"{name} must be real, got complex numbers")
        if isinstance(a, np.ma.MaskedArray) and np.ma.is_masked(a):
            raise InvalidInputError(f"{name} has masked entries; remove them, or use .filled(np.nan)")
    elif isinstance(a, (complex, np.complexfloating)):
        raise InvalidInputError(f"{name} must be real, got a complex number")


def _real(a, name: str):
    """a as a float64 array."""
    _reject(a, name)
    if isinstance(a, (list, tuple)):
        for x in a:
            _reject(x, name)
    try:
        b = np.asarray(a)
        _reject(b, name)
        return b.astype(np.float64, copy=False)
    except InvalidInputError:
        raise
    except OverflowError:
        raise InvalidInputError(f"{name} has a number too large for double precision") from None
    except (TypeError, ValueError):
        raise InvalidInputError(f"{name} must be a numeric array") from None


def _flag(v, name: str) -> int:
    """True/False (or 1/0) as an int. Anything else is refused: a string such as "no" would count as true."""
    if v is True or v is False:
        return int(v)
    if isinstance(v, (np.bool_, int, np.integer)) and v in (0, 1):
        return int(v)
    raise InvalidInputError(f"{name} must be True or False, got {v!r}")


def _vec3(a, name: str):
    """A 3-vector as a ctypes array (fast path for single problems: numpy's .ctypes costs ~8 us)."""
    try:
        x, y, z = a
        # plain floats and ordinary real arrays need no check of every value
        if not (type(x) is type(y) is type(z) is float or type(a) is np.ndarray and a.dtype.kind in "fiu"):
            _reject(a, name); _reject(x, name); _reject(y, name); _reject(z, name)
        return _D3(float(x), float(y), float(z))
    except InvalidInputError:
        raise
    except OverflowError:
        raise InvalidInputError(f"{name} has a number too large for double precision") from None
    except (TypeError, ValueError):
        shape = np.shape(a) if not isinstance(a, (str, bytes)) else "a string"
        raise InvalidInputError(f"{name} must be a sequence of 3 numbers, got shape {shape}") from None


def _arr(buf, shape=None):
    """numpy view of a ctypes output buffer (the buffer stays alive as the array's base)."""
    a = np.frombuffer(buf, dtype=np.float64)
    return a.reshape(shape) if shape else a


def _scalar(v, name: str) -> float:
    if isinstance(v, np.ndarray) and v.ndim != 0:
        raise InvalidInputError(f"{name} must be a scalar for a single problem (got shape {v.shape})")
    _reject(v, name)
    try:
        return float(v)
    except OverflowError:
        raise InvalidInputError(f"{name} is too large for double precision") from None
    except (TypeError, ValueError):
        raise InvalidInputError(f"{name} must be a number, got {type(v).__name__}") from None


def _is_batch(r1, r2) -> bool:
    """True for (n, 3) inputs; cheap for the common single-problem case (np.ndim costs ~1 us)."""
    for x in (r1, r2):
        if isinstance(x, np.ndarray):
            if x.ndim == 2:
                return True
        elif isinstance(x, (list, tuple)) and x and isinstance(x[0], (list, tuple, np.ndarray)):
            return True
    return False


def _batch(r1, r2, tof):
    a = np.ascontiguousarray(_real(r1, "r1"))
    b = np.ascontiguousarray(_real(r2, "r2"))
    if a.ndim != 2 or a.shape[1] != 3 or b.shape != a.shape:
        raise InvalidInputError(f"batch r1 and r2 must both have shape (n, 3), got {a.shape} and {b.shape}")
    n = a.shape[0]
    t = _real(tof, "tof")
    try:
        t = np.ascontiguousarray(np.broadcast_to(t, (n,)))
    except ValueError as e:
        raise InvalidInputError(f"tof must be a scalar or have shape ({n},)") from e
    if n > 2**31 - 1:
        raise InvalidInputError("batches are limited to 2**31 - 1 problems per call")
    return a, b, t, n


def _branch(b) -> int:
    if isinstance(b, str):
        try:
            return {"long": 1, "short": -1}[b.lower()]
        except KeyError:
            raise InvalidInputError(f'branch must be "long" or "short", got {b!r}') from None
    if not isinstance(b, (bool, np.bool_)) and b in (1, -1):
        return int(b)
    raise InvalidInputError(f'branch must be "long", "short", +1 or -1, got {b!r}')


def _int(v, name: str) -> int:
    _reject(v, name)
    try:
        ok = not isinstance(v, (bool, np.bool_)) and float(v).is_integer()
    except OverflowError:  # an int beyond the range of float
        ok = True
    except (TypeError, ValueError):
        ok = False
    if not ok:
        raise InvalidInputError(f"{name} must be an integer, got {v!r}")
    i = int(v)
    if not -2**31 <= i < 2**31:  # ctypes would silently keep the low 32 bits
        raise InvalidInputError(f"{name} must fit a 32-bit integer (-2**31 to 2**31 - 1)")
    return i


def _per_row(v) -> bool:
    """True for a value per problem (an array or a sequence), False for a single value."""
    return isinstance(v, (list, tuple)) or isinstance(v, np.ndarray) and v.ndim > 0


def _rows_int(v, n: int, name: str, one):
    """n C ints from one value or one per problem; one() checks and converts a single value."""
    if not _per_row(v):
        return np.full(n, one(v), dtype=np.intc)
    if len(v) != n or np.ndim(v) != 1:
        raise InvalidInputError(f"{name} must be a single value or have shape ({n},)")
    if isinstance(v, np.ndarray) and v.dtype.kind in "biu" and not isinstance(v, np.ma.MaskedArray):
        kinds, first = np.unique(v, return_index=True)  # each distinct value is checked once
        for i in first:
            one(v[i])
        return np.ascontiguousarray(v, dtype=np.intc)
    return np.fromiter((one(x) for x in v), dtype=np.intc, count=n)


def _why(a, b, tof, mu, retro) -> None:
    """Raise the error the regular solver reports for these inputs."""
    _raise(_core.lib.glam_solve(a, b, float(tof), float(mu), retro, 0, 1, _D3(), _D3()))
    raise InvalidInputError(status_string(INVALID_INPUT))


# ------------------------------------------------------------------------------------- API
def solve(r1: ArrayLike, r2: ArrayLike, tof, mu: float = 1.0, M: int = 0, branch="long",
          retrograde: bool = False, nthreads: int = 0, plane_normal: ArrayLike | None = None):
    """Solve Lambert's problem.

    Parameters
    ----------
    r1, r2 : array_like, shape (3,) or (n, 3)
        Initial and final position vectors.
    tof : float or array_like, shape (n,)
        Time of flight (> 0), in the time unit implied by ``mu``.
    mu : float
        Gravitational parameter (> 0), e.g. 398600.4418 km^3/s^2 for the Earth.
    M : int
        Number of complete revolutions.
    branch : "long" or "short"
        For M >= 1: long-period (larger semi-major axis) or short-period solution.
    retrograde : bool
        False: motion counter-clockwise about +z (or about ``plane_normal`` if given).
        Must be True or False (or 1 or 0).

        In the batch form, ``mu``, ``M``, ``branch`` and ``retrograde`` may each be an array_like of
        shape (n,) instead: one value per problem.
    nthreads : int
        Batch form only: number of threads (0: all hardware threads).
    plane_normal : array_like, shape (3,), optional
        Single problems only. Reference axis replacing +z in the definition of the direction.
        For antipodal r1, r2, where r1 x r2 does not define a plane, the transfer plane is the one
        through r1 and r2 whose normal is closest to it.

    Returns
    -------
    (v1, v2) for a single problem. For a batch: (v1, v2, status) with v1, v2 of shape (n, 3)
    (NaN where status != 0) and status of shape (n,).

    Raises
    ------
    NoSolutionError, InvalidInputError, DegenerateGeometryError, ConvergenceError
        Single problems only; batches report per-problem status instead.
    """
    if _is_batch(r1, r2) and (_per_row(mu) or _per_row(M) or _per_row(branch) or _per_row(retrograde)):
        if plane_normal is not None:
            raise InvalidInputError("plane_normal is supported for single problems only")
        a, b, t, n = _batch(r1, r2, tof)
        g = _real(mu, "mu")
        if g.ndim > 1 or g.ndim == 1 and g.shape != (n,):
            raise InvalidInputError(f"mu must be a scalar or have shape ({n},)")
        g = np.ascontiguousarray(np.broadcast_to(g, (n,)))
        rows = [_rows_int(retrograde, n, "retrograde", lambda x: _flag(x, "retrograde")),
                _rows_int(M, n, "M", lambda x: _int(x, "M")), _rows_int(branch, n, "branch", _branch)]
        v1 = np.full((n, 3), np.nan); v2 = np.full((n, 3), np.nan); st = np.empty(n, dtype=np.intc)
        _core.lib.glam_solve_rows(n, _ptr(a), _ptr(b), _ptr(t), _ptr(g), *(x.ctypes.data_as(_core.I) for x in rows),
                                  _ptr(v1), _ptr(v2), st.ctypes.data_as(_core.I), _int(nthreads, "nthreads"))
        return v1, v2, st.astype(np.int32)
    M = _int(M, "M")
    br = _branch(branch)
    mu = _scalar(mu, "mu")
    retro = _flag(retrograde, "retrograde")
    if _is_batch(r1, r2):
        if plane_normal is not None:
            raise InvalidInputError("plane_normal is supported for single problems only")
        a, b, t, n = _batch(r1, r2, tof)
        v1 = np.full((n, 3), np.nan); v2 = np.full((n, 3), np.nan); st = np.empty(n, dtype=np.intc)
        _core.lib.glam_solve_batch(n, _ptr(a), _ptr(b), _ptr(t), mu, retro, M, br,
                                   _ptr(v1), _ptr(v2), st.ctypes.data_as(_core.I), _int(nthreads, "nthreads"))
        return v1, v2, st.astype(np.int32)
    a = _vec3(r1, "r1"); b = _vec3(r2, "r2")
    tof = _scalar(tof, "tof")
    v1 = _D3(); v2 = _D3()
    if plane_normal is not None:
        nrm = _vec3(plane_normal, "plane_normal")
        _raise(_core.lib.glam_solve_plane(a, b, tof, mu, nrm, retro, M, br, v1, v2))
    else:
        _raise(_core.lib.glam_solve(a, b, tof, mu, retro, M, br, v1, v2))
    return _arr(v1), _arr(v2)


def solve_both(r1: ArrayLike, r2: ArrayLike, tof, mu: float = 1.0, M: int = 1, retrograde: bool = False, nthreads: int = 0):
    """Both solutions with M >= 1 complete revolutions, for less than the price of two calls of :func:`solve`.

    Returns ``(v1_short, v2_short, v1_long, v2_long)`` for a single problem: the short-period solution,
    then the long-period one, the same numbers as ``solve`` gives with ``branch="short"`` and ``"long"``.
    For a batch (r1, r2 of shape (n, 3)) the arrays have shape (n, 3), NaN where status != 0, and a fifth
    item, the status array of shape (n,), follows. Errors are reported as by :func:`solve`.
    """
    M = _int(M, "M")
    if M < 1:
        raise InvalidInputError("solve_both needs M >= 1; there is one solution with M = 0")
    mu = _scalar(mu, "mu")
    retro = _flag(retrograde, "retrograde")
    if _is_batch(r1, r2):
        a, b, t, n = _batch(r1, r2, tof)
        v = [np.full((n, 3), np.nan) for _ in range(4)]
        st = np.empty(n, dtype=np.intc)
        _core.lib.glam_solve_both_batch(n, _ptr(a), _ptr(b), _ptr(t), mu, retro, M, *(_ptr(x) for x in v),
                                        st.ctypes.data_as(_core.I), _int(nthreads, "nthreads"))
        return (*v, st.astype(np.int32))
    a = _vec3(r1, "r1"); b = _vec3(r2, "r2")
    tof = _scalar(tof, "tof")
    v = [_D3() for _ in range(4)]
    _raise(_core.lib.glam_solve_both(a, b, tof, mu, retro, M, *v))
    return tuple(_arr(x) for x in v)


def solve_all(r1: ArrayLike, r2: ArrayLike, tof: float, mu: float = 1.0, Mmax: int = 10,
              retrograde: bool = False) -> List[Solution]:
    """Every solution with 0..Mmax complete revolutions (fewer if tof does not allow that many),
    ordered M = 0, (1, "short"), (1, "long"), (2, "short"), ...

    Returns a list of :class:`Solution` (M, branch, v1, v2). :func:`max_revolutions` tells how
    many revolutions are possible.
    """
    a = _vec3(r1, "r1"); b = _vec3(r2, "r2")
    tof = _scalar(tof, "tof"); mu = _scalar(mu, "mu")
    retro = _flag(retrograde, "retrograde")
    Mmax = _int(Mmax, "Mmax")
    if Mmax < 0:
        raise InvalidInputError("Mmax must be >= 0")
    Mmax = min(Mmax, max_revolutions(a, b, tof, mu, retrograde), 2**30 - 1)  # 2 Mmax + 1 solutions, counted by a C int
    cap = 2 * Mmax + 1
    v1 = np.empty((cap, 3)); v2 = np.empty((cap, 3))
    Ms = np.empty(cap, dtype=np.intc); br = np.empty(cap, dtype=np.intc)
    n = _core.lib.glam_solve_all(a, b, tof, mu, retro, Mmax, cap,
                                 _ptr(v1), _ptr(v2), Ms.ctypes.data_as(_core.I), br.ctypes.data_as(_core.I))
    if n < 0:
        _raise(-n)
    names = {0: 0, -1: "short", 1: "long"}
    return [Solution(int(Ms[i]), names[int(br[i])], v1[i].copy(), v2[i].copy()) for i in range(n)]


def max_revolutions(r1: ArrayLike, r2: ArrayLike, tof: float, mu: float = 1.0, retrograde: bool = False) -> int:
    """Largest number of complete revolutions M for which a solution exists (0: only the direct
    transfer). Decided with a single existence test, using T_min(M) > M*pi."""
    a = _vec3(r1, "r1"); b = _vec3(r2, "r2")
    tof = _scalar(tof, "tof"); mu = _scalar(mu, "mu")
    retro = _flag(retrograde, "retrograde")
    m = _core.lib.glam_max_revolutions(a, b, tof, mu, retro)
    if m < 0:
        _why(a, b, tof, mu, retro)
    return int(m)


def minimum_tof(r1: ArrayLike, r2: ArrayLike, M: int, mu: float = 1.0, retrograde: bool = False) -> float:
    """Minimum time of flight for which M >= 1 complete revolutions are possible."""
    a = _vec3(r1, "r1"); b = _vec3(r2, "r2")
    M = _int(M, "M"); mu = _scalar(mu, "mu")
    retro = _flag(retrograde, "retrograde")
    if M < 1:
        raise InvalidInputError("minimum_tof needs M >= 1 (the zero-revolution problem has no minimum)")
    t = _core.lib.glam_minimum_tof(a, b, mu, retro, M)
    if not np.isfinite(t):
        _why(a, b, 1.0, mu, retro)
    return float(t)


def sensitivities(r1: ArrayLike, r2: ArrayLike, tof, mu: float = 1.0, M: int = 0, branch="long",
                  order: int = 2, retrograde: bool = False, nthreads: int = 0):
    """Solution and its exact partial derivatives with respect to (r1, r2, tof).

    Returns (v1, v2, J) for ``order=1`` or (v1, v2, J, H) for ``order=2``, where z = (v1, v2),
    y = (r1, r2, tof), ``J[j, i] = dz_j/dy_i`` (shape 6x7) and ``H[j, i, k] = d2z_j/dy_i dy_k``
    (shape 6x7x7). For derivatives with respect to mu see ``mu_sensitivities``.

    Batch form (r1, r2 of shape (n, 3)): every array gains a leading dimension n and the status
    array is appended as the last element.
    """
    order = _int(order, "order")
    if order not in (1, 2):
        raise InvalidInputError("order must be 1 or 2")
    M = _int(M, "M")
    br = _branch(branch)
    mu = _scalar(mu, "mu")
    retro = _flag(retrograde, "retrograde")
    if _is_batch(r1, r2):
        a, b, t, n = _batch(r1, r2, tof)
        v1 = np.full((n, 3), np.nan); v2 = np.full((n, 3), np.nan); J = np.full((n, 6, 7), np.nan)
        H = np.full((n, 6, 7, 7), np.nan) if order == 2 else None
        st = np.empty(n, dtype=np.intc)
        _core.lib.glam_solve_sens_batch(n, _ptr(a), _ptr(b), _ptr(t), mu, retro, M, br, order,
                                        _ptr(v1), _ptr(v2), _ptr(J), _ptr(H), st.ctypes.data_as(_core.I),
                                        _int(nthreads, "nthreads"))
        st = st.astype(np.int32)
        return (v1, v2, J, st) if order == 1 else (v1, v2, J, H, st)
    a = _vec3(r1, "r1"); b = _vec3(r2, "r2")
    tof = _scalar(tof, "tof")
    v1 = _D3(); v2 = _D3(); J = (ctypes.c_double * 42)(); H = (ctypes.c_double * 294)() if order == 2 else None
    _raise(_core.lib.glam_solve_sens(a, b, tof, mu, retro, M, br, order, v1, v2, J, H))
    if order == 1:
        return _arr(v1), _arr(v2), _arr(J, (6, 7))
    return _arr(v1), _arr(v2), _arr(J, (6, 7)), _arr(H, (6, 7, 7))


def error_estimate(r1: ArrayLike, r2: ArrayLike, tof, v1, v2, J):
    """Upper estimate of the relative error of v1 and v2, from the J of ``sensitivities`` (same problem).

    The larger of |dv1|/|v1| and |dv2|/|v2| against the exact solution for the given doubles. It is an
    estimate, not a proven bound, and typically about twenty times the actual error. It says nothing
    about errors already present in r1, r2, tof or mu. Batches give an array; NaN where v1, v2 or J is.

        >>> v1, v2, J = geelam.sensitivities(r1, r2, tof, mu, order=1)
        >>> geelam.error_estimate(r1, r2, tof, v1, v2, J)
    """
    r1, r2, v1, v2, J = (_real(a, n) for a, n in ((r1, "r1"), (r2, "r2"), (v1, "v1"), (v2, "v2"), (J, "J")))
    t = np.broadcast_to(_real(tof, "tof"), r1.shape[:-1])[..., None]
    y = np.concatenate([r1, r2, t], axis=-1)[..., None, :]
    with np.errstate(all="ignore"):
        k = [np.sqrt(np.sum((j * y / np.linalg.norm(v, axis=-1)[..., None, None]) ** 2, axis=(-2, -1)))
             for v, j in ((v1, J[..., :3, :]), (v2, J[..., 3:, :]))]
        e = 8 * np.finfo(float).eps * (1 + np.maximum(*k))
    e = np.where(np.isfinite(e), e, np.nan)
    return float(e) if e.ndim == 0 else e


def mu_sensitivities(v1, v2, J, tof, mu, H=None):
    """Derivatives with respect to the gravitational parameter, from a sensitivities() result.

    The solution scales as z(r, t; mu) = sqrt(mu) w(r, t sqrt(mu)), so the mu-derivatives follow
    exactly from the time derivatives:

        dz/dmu       = (z + t z_t) / (2 mu)
        d2z/dmu2     = (-z + t z_t + t^2 z_tt) / (4 mu^2)               (needs H)
        d2z/dy dmu   = (z_y + t z_yt) / (2 mu), plus z_t / (2 mu) for y = t   (needs H)

    Returns dz_dmu (6,) if H is None, else (dz_dmu (6,), d2z_dmu2 (6,), d2z_dy_dmu (6, 7)).

        >>> v1, v2, J, H = geelam.sensitivities(r1, r2, tof, mu, order=2)
        >>> dz_dmu, d2z_dmu2, d2z_dy_dmu = geelam.mu_sensitivities(v1, v2, J, tof, mu, H)
    """
    z = np.concatenate([_real(v1, "v1"), _real(v2, "v2")])
    J = _real(J, "J")
    zt = J[:, 6]
    dz = (z + tof * zt) / (2 * mu)
    if H is None:
        return dz
    H = _real(H, "H")
    d2 = (-z + tof * zt + tof ** 2 * H[:, 6, 6]) / (4 * mu ** 2)
    dy = (J + tof * H[:, :, 6]) / (2 * mu)
    dy[:, 6] += zt / (2 * mu)
    return dz, d2, dy

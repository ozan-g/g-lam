"""pytest suite for the g-lam Python package. Needs only the installed package and
tests/data/reference.csv (high-precision references), so it runs from a fresh clone."""
import os
import threading

import numpy as np
import pytest

import geelam

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, "..", "data", "reference.csv")


def rel(a, b):
    return np.linalg.norm(np.asarray(a) - b, axis=-1) / np.linalg.norm(b, axis=-1)


def same(a, b, ulps=8):
    """a and b agree to a few units in the last place. Different entry points (solve vs solve_all,
    order 1 vs order 2) are bit-identical with clang, but the build allows FMA contraction and a
    compiler may contract differently in different call paths (seen with GCC), so exact equality
    across entry points is not part of the contract."""
    a, b = np.asarray(a), np.asarray(b)
    return np.abs(a - b).max() <= ulps * np.finfo(float).eps * np.abs(b).max()


def sma(r, v, mu=1.0):
    return 1.0 / (2.0 / np.linalg.norm(r) - v @ v / mu)


@pytest.fixture(scope="module")
def ref():
    rows = [l.strip().split(",") for l in open(REF) if l.strip() and not l.startswith("#")][1:]
    return dict(set=np.array([r[0] for r in rows]), M=np.array([int(r[1]) for r in rows]),
                branch=np.array([int(r[2]) for r in rows]), exists=np.array([int(r[3]) for r in rows]),
                num=np.array([[float(x) for x in r[4:]] for r in rows]))


# ---------------------------------------------------------------- correctness against references
def test_reference_single(ref):
    worst = 0.0
    for i in range(len(ref["M"])):
        d = ref["num"][i]
        r1, r2, tof, v1r, v2r, tol = d[0:3], d[3:6], d[6], d[7:10], d[10:13], d[13]
        br = "short" if ref["branch"][i] < 0 else "long"
        if not ref["exists"][i]:
            with pytest.raises(geelam.NoSolutionError):
                geelam.solve(r1, r2, tof, M=ref["M"][i], branch=br)
            continue
        v1, v2 = geelam.solve(r1, r2, tof, M=ref["M"][i], branch=br)
        e = max(rel(v1, v1r), rel(v2, v2r))
        assert e <= tol, (ref["set"][i], ref["M"][i], e, tol)
        worst = max(worst, e / tol)
    print(f"worst error / tolerance {worst:.3f}")


def test_reference_batch_matches_single(ref):
    z = (ref["M"] == 0)
    d = ref["num"][z]
    v1, v2, st = geelam.solve(d[:, 0:3], d[:, 3:6], d[:, 6])
    assert (st == geelam.OK).all()
    assert (np.maximum(rel(v1, d[:, 7:10]), rel(v2, d[:, 10:13])) <= d[:, 13]).all()
    s1, s2 = geelam.solve(d[5, 0:3], d[5, 3:6], d[5, 6])
    assert np.array_equal(s1, v1[5]) and np.array_equal(s2, v2[5])


def test_textbook_curtis_5_2():
    v1, v2 = geelam.solve([5000, 10000, 2100], [-14600, 2500, 7000], 3600, mu=398600)
    assert np.allclose(v1, [-5.9925, 1.9254, 3.2456], rtol=0, atol=2e-4)
    assert np.allclose(v2, [-3.3125, -4.1966, -0.38529], rtol=0, atol=2e-4)


def test_textbook_vallado_7_5():
    v1, v2 = geelam.solve([15945.34, 0, 0], [12214.83899, 10249.46731, 0], 76 * 60, mu=398600.4418)
    assert np.allclose(v1, [2.058913, 2.915965, 0], atol=5e-6)
    assert np.allclose(v2, [-3.451565, 0.910315, 0], atol=5e-6)


# ---------------------------------------------------------------- conventions
def test_retrograde_flips_angular_momentum():
    r1, r2 = np.array([1.0, 0, 0]), np.array([0.2, 1.1, 0.05])
    a = geelam.solve(r1, r2, 2.0)[0]
    b = geelam.solve(r1, r2, 2.0, retrograde=True)[0]
    assert np.cross(r1, a)[2] > 0 and np.cross(r1, b)[2] < 0


def test_branch_names_follow_semi_major_axis():
    rng = np.random.default_rng(1)
    for _ in range(300):
        r2 = np.array([*(rng.uniform(0.3, 2) * np.array([np.cos(t := rng.uniform(0, 6)), np.sin(t)])), rng.uniform(-.2, .2)])
        tof = rng.uniform(10, 60)
        sols = geelam.solve_all([1, 0, 0], r2, tof, Mmax=5)
        for k in range(1, len(sols), 2):
            short, long_ = sols[k], sols[k + 1]
            assert short.branch == "short" and long_.branch == "long" and short.M == long_.M
            assert sma(np.array([1.0, 0, 0]), short.v1) < sma(np.array([1.0, 0, 0]), long_.v1)


def test_solve_all_matches_solve_and_max_revolutions():
    r1, r2 = np.array([1.0, 0, 0]), np.array([0.3, 1.2, 0.1])
    sols = geelam.solve_all(r1, r2, 80.0, Mmax=1000)
    assert len(sols) == 2 * geelam.max_revolutions(r1, r2, 80.0) + 1
    for s in sols:
        v1, v2 = geelam.solve(r1, r2, 80.0, M=s.M, branch=s.branch if s.M else "long")
        assert same(v1, s.v1) and same(v2, s.v2)
    m, br, a, b = sols[1]  # Solution unpacks like a tuple
    assert m == 1 and br == "short"


def test_minimum_tof_brackets_existence():
    r1, r2 = [1.0, 0, 0], [-0.3, 0.9, 0.1]
    for M in (1, 2, 7, 50):
        t = geelam.minimum_tof(r1, r2, M)
        assert M * np.pi * 0.5 < t
        geelam.solve(r1, r2, t * (1 + 1e-9), M=M)
        with pytest.raises(geelam.NoSolutionError):
            geelam.solve(r1, r2, t * (1 - 1e-9), M=M)


def test_minimum_tof_vs_independent_reference():
    mp = pytest.importorskip("mpmath")
    import geelam.validate as V
    rng = np.random.default_rng(11)
    for _ in range(12):
        r1 = np.array([1.0, 0, 0])
        ang, R = rng.uniform(0.2, 6.0), rng.uniform(0.4, 3.0)
        r2 = np.array([R * np.cos(ang), R * np.sin(ang), rng.uniform(-0.3, 0.3)])
        M = int(rng.integers(1, 30))
        t = geelam.minimum_tof(r1, r2, M)
        with mp.workdps(40):
            # minimum of the universal-variable t(z) on the M-revolution interval, by golden section
            hz = r1[0] * r2[1] - r1[1] * r2[0]
            uv = V.UV(list(r1), list(r2), 1.0, 1.0, hz < 0)
            lo, hi = (2 * mp.pi * M) ** 2, (2 * mp.pi * (M + 1)) ** 2
            zm = V._golden_min(uv.t, lo * (1 + mp.mpf(10) ** -30), hi * (1 - mp.mpf(10) ** -30), mp.mpf(10) ** -20)
            tref = float(uv.t(zm))
        assert abs(t - tref) <= 1e-13 * tref, (M, t, tref)


def test_units_and_scaling():
    AU, muS = 1.495978707e8, 1.32712440018e11
    r1, r2 = np.array([AU, 0, 0]), np.array([-1.2 * AU, 0.9 * AU, 0.05 * AU])
    km = geelam.solve(r1, r2, 250 * 86400.0, mu=muS)[0]
    m = geelam.solve(r1 * 1e3, r2 * 1e3, 250 * 86400.0, mu=muS * 1e9)[0]
    assert rel(m / 1e3, km) < 1e-14
    for k in (1e-100, 1e-30, 1e30, 1e100):  # mu = k**3 must stay finite
        v = geelam.solve(np.array([1, 0, 0]) * k, np.array([0, 1, 0]) * k, 1.0, mu=k ** 3)[0]
        assert rel(v / k, geelam.solve([1, 0, 0], [0, 1, 0], 1.0)[0]) < 1e-14


# ---------------------------------------------------------------- errors
@pytest.mark.parametrize("kwargs,exc", [
    (dict(tof=-1.0), geelam.InvalidInputError),
    (dict(tof=0.0), geelam.InvalidInputError),
    (dict(tof=float("nan")), geelam.InvalidInputError),
    (dict(mu=0.0), geelam.InvalidInputError),
    (dict(M=-1), geelam.InvalidInputError),
    (dict(M=1.5), geelam.InvalidInputError),
    (dict(branch="medium", M=1), geelam.InvalidInputError),
    (dict(M=10), geelam.NoSolutionError),
])
def test_errors(kwargs, exc):
    args = dict(r1=[1, 0, 0], r2=[0, 1, 0], tof=1.0)
    args.update(kwargs)
    with pytest.raises(exc):
        geelam.solve(**args)


def test_error_hierarchy_and_messages():
    with pytest.raises(geelam.DegenerateGeometryError) as e:
        geelam.solve([1, 0, 0], [-2, 0, 0], 1.0)
    assert isinstance(e.value, geelam.GlamError) and isinstance(e.value, ValueError)
    assert "collinear" in str(e.value)
    with pytest.raises(geelam.InvalidInputError):
        geelam.solve([1, 0], [0, 1, 0], 1.0)
    with pytest.raises(geelam.InvalidInputError):
        geelam.solve([[1, 0, 0]], [[0, 1, 0], [0, 1, 0]], 1.0)
    assert geelam.NoSolution is geelam.NoSolutionError
    assert geelam.status_string(geelam.OK) == "ok"


def test_batch_reports_status_per_problem():
    r1 = np.tile([1.0, 0, 0], (4, 1)); r2 = np.array([[0, 1, 0], [-1, 0, 0], [0, 1, 0], [0, 1, 0.0]])
    tof = np.array([1.0, 1.0, -1.0, 1.0])
    v1, v2, st = geelam.solve(r1, r2, tof)
    assert list(st) == [geelam.OK, geelam.DEGENERATE_GEOMETRY, geelam.INVALID_INPUT, geelam.OK]
    assert np.isnan(v1[1]).all() and np.isfinite(v1[3]).all()


# ---------------------------------------------------------------- sensitivities
def test_sensitivities_vs_finite_differences():
    r1, r2, t = np.array([1.0, 0.1, 0]), np.array([-0.3, 1.2, 0.2]), 3.0
    for M, br in ((0, "long"), (1, "short"), (1, "long")):
        tt = t if M == 0 else 15.0
        y0 = np.concatenate([r1, r2, [tt]])

        def z(y):
            return np.concatenate(geelam.solve(y[:3], y[3:6], y[6], M=M, branch=br))

        v1, v2, J, H = geelam.sensitivities(r1, r2, tt, M=M, branch=br, order=2)
        h = 1e-6
        Jn = np.column_stack([(z(y0 + h * e) - z(y0 - h * e)) / (2 * h) for e in np.eye(7)])
        assert np.abs(J - Jn).max() / np.abs(J).max() < 1e-7
        Jf = lambda y: geelam.sensitivities(y[:3], y[3:6], y[6], M=M, branch=br, order=1)[2]
        Hn = np.stack([(Jf(y0 + h * e) - Jf(y0 - h * e)) / (2 * h) for e in np.eye(7)], axis=2)
        assert np.abs(H - Hn).max() / np.abs(H).max() < 1e-6
        assert np.abs(H - H.transpose(0, 2, 1)).max() <= 1e-12 * np.abs(H).max()


def test_sensitivities_batch_matches_single():
    r1, r2 = np.array([1.0, 0.1, 0]), np.array([-0.3, 1.2, 0.2])
    v1, v2, J, H, st = geelam.sensitivities(np.tile(r1, (5, 1)), np.tile(r2, (5, 1)), np.linspace(1, 3, 5), order=2)
    s = geelam.sensitivities(r1, r2, 2.0, order=2)
    assert (st == 0).all() and np.array_equal(J[2], s[2]) and np.array_equal(H[2], s[3])
    v1, v2, J1, st1 = geelam.sensitivities(np.tile(r1, (5, 1)), np.tile(r2, (5, 1)), 2.0, order=1)
    assert same(J1[0], s[2])


def test_mu_sensitivities_vs_finite_differences():
    r1, r2, mu = np.array([7000., 300, -200]), np.array([-3000., 8000, 1500]), 398600.4418
    for M, br, t in ((0, "long", 5000.0), (1, "short", 20000.0), (1, "long", 20000.0)):
        v1, v2, J, H = geelam.sensitivities(r1, r2, t, mu, M=M, branch=br, order=2)
        dz, d2, dy = geelam.mu_sensitivities(v1, v2, J, t, mu, H)
        z = lambda m: np.concatenate(geelam.solve(r1, r2, t, m, M=M, branch=br))  # noqa: E731
        h = mu * 1e-6
        assert np.abs((z(mu + h) - z(mu - h)) / (2 * h) - dz).max() < 1e-8 * np.abs(dz).max()
        h = mu * 1e-4
        assert np.abs((z(mu + h) - 2 * z(mu) + z(mu - h)) / h ** 2 - d2).max() < 1e-5 * np.abs(d2).max()
        Jm = lambda m: geelam.sensitivities(r1, r2, t, m, M=M, branch=br, order=1)[2]  # noqa: E731
        h = mu * 1e-6
        assert np.abs((Jm(mu + h) - Jm(mu - h)) / (2 * h) - dy).max() < 1e-6 * np.abs(dy).max()


# ---------------------------------------------------------------- threads
def test_python_threads_agree_with_serial():
    rng = np.random.default_rng(3)
    r2 = np.column_stack([rng.uniform(-2, 2, 2000), rng.uniform(0.2, 2, 2000), rng.uniform(-.2, .2, 2000)])
    r1 = np.tile([1.0, 0, 0], (2000, 1)); tof = rng.uniform(0.5, 10, 2000)
    ref1, ref2, _ = geelam.solve(r1, r2, tof, nthreads=1)
    out = [None] * 6

    def work(k):
        out[k] = geelam.solve(r1, r2, tof, nthreads=2)[0]

    th = [threading.Thread(target=work, args=(k,)) for k in range(6)]
    [t.start() for t in th]; [t.join() for t in th]
    assert all(np.array_equal(o, ref1) for o in out)


def test_version():
    assert geelam.__version__ == geelam.version() and geelam.__version__.count(".") == 2


# ---------------------------------------------------------------- reference normal, extreme units
def test_plane_normal_antipodal():
    with pytest.raises(geelam.DegenerateGeometryError):
        geelam.solve([1, 0, 0], [-2, 0, 0], 3.0)
    v1, v2 = geelam.solve([1, 0, 0], [-2, 0, 0], 3.0, plane_normal=[0, 0, 1])
    w1, w2 = geelam.solve([1, 0, 0], [-2, 2e-9, 0], 3.0)
    assert rel(v1, w1) < 1e-8 and rel(v2, w2) < 1e-8
    u1, _ = geelam.solve([1, 0, 0], [-2, 0, 0], 3.0, plane_normal=[0, 0, -1])
    assert u1[1] == -v1[1]
    with pytest.raises(geelam.InvalidInputError):
        geelam.solve(np.ones((2, 3)), -np.ones((2, 3)), [1.0, 1.0], plane_normal=[0, 0, 1])


def test_extreme_units():
    r1, r2, tof = np.array([1.0, 0.2, -0.1]), np.array([-0.4, 1.3, 0.25]), 2.7
    v1, _ = geelam.solve(r1, r2, tof)
    for a, b in [(-600, -800), (300, 400), (0, 530), (900, 1000)]:  # mu = 2^(3a - 2b) stays representable
        s1, _ = geelam.solve(np.ldexp(r1, a), np.ldexp(r2, a), np.ldexp(tof, b), mu=np.ldexp(1.0, 3 * a - 2 * b))
        assert rel(s1, np.ldexp(v1, a - b)) < 1e-14

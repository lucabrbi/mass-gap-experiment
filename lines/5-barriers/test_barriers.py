import os, sys
import numpy as np
from math import cos, log, pi
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
import influence as I, block as B


def test_closed_form_matches_quadrature():
    for g in ("U1", "SU2"):
        for b in (0.2, 1.0, 3.0):
            assert abs(I.tv(g, b, (1, 0), (-1, 0)) - I.antipodal(g, b)) < 2e-3


def test_known_dobrushin_threshold():          # independent calibration: 18 c = 1 at 0.13103077
    assert abs(18 * I.antipodal("SU2", 0.13103077) - 1) < 1e-6


def test_influence_tends_to_one():
    v = [I.antipodal(g, b) for g in ("U1", "SU2") for b in (1, 5, 20, 80)]
    assert v[:4] == sorted(v[:4]) and v[4:] == sorted(v[4:]) and v[3] > .999 and v[7] > .999


def test_excess_constants():                   # the lower bounds used in the proof
    for M in range(4, 200, 4):
        a, b = B.excess(M)
        assert a * M * M >= B.KAPPA * B.THETA ** 2 / 32 * (1 - 1e-6)
        assert b * M * M >= B.KAPPA * B.THETA ** 2 / 24 * (1 - 1e-6)


def test_tangent_line_bound():                 # g(t) >= tangent at s0 on [0,pi], s0 <= 1/2
    t = np.linspace(0, pi, 2001)
    for s in np.linspace(0, .5, 101):
        assert (1 - np.cos(t) - (1 - cos(s)) - np.sin(s) * (t - s)).min() > -1e-12


def test_stokes_and_slice_bound_on_random_fields():
    rng = np.random.default_rng(5)
    for M in (4, 8):
        for eps in (0, .003, .03, .3, 3):
            for _ in range(40):
                t, inner, out, rho = B.slice_data(*B.random_slice(M, eps, rng), M)
                assert out <= t.sum() + 1e-6
                assert rho <= inner + 1e-6
                assert out <= rho + t.sum() - inner + 1e-6
                if rho >= B.THETA / 8:
                    assert (1 - np.cos(t)).sum() >= B.excess(M)[0] - 1e-9


def test_haar_ball():
    r = np.linspace(.01, 1, 50)
    assert ((r - np.sin(r) * np.cos(r)) / pi >= .15 * r ** 3).all()


def test_theorem_does_not_contradict_exact_2d():
    for M in (4, 8):                           # where the d=2 theorem says J>=1/2 the exact TV must agree
        b = 12 * M * M
        assert B.beta_needed(M, d=2) > b and B.tv_2d(M, b) > .5

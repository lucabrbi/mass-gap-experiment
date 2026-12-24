"""Quick checks (well under a minute):  .venv/bin/python -m pytest lines/3-finite-size-mixing"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
import numpy as np
import pytest
import common, validate, analyse
common.build()

def near(r, ref, sel="all", extra=0., n=4.5):
    x = np.array(r[sel]); x = x[:, x.mean(0) != 0].mean(1); m, e = common.err(x)
    assert abs(m - ref) < n * np.hypot(e, extra), (m, e, ref)

@pytest.mark.parametrize("u1", [False, True])
@pytest.mark.parametrize("beta,theta", [(2.3, 0.), (2.3, .35), (1.1, .5)])
def test_exact_2d_box_with_flux(u1, beta, theta):
    ex = (validate.exact2d_u1 if u1 else validate.exact2d_su2)(beta, 4, 4 * theta)
    near(common.run(N=(2, 2, 0, 0), beta=beta, bc="flux1", theta=theta, meas=200000, u1=u1, seed=1), ex)

def test_published_su2_plaquette():
    near(common.run(N=(8, 8, 8, 16), beta=2.2986, bc="periodic", meas=1000, seed=2), 1 - .6018323)

@pytest.mark.parametrize("u1", [False, True])
def test_heatbath_agrees_with_metropolis(u1):
    kw = dict(L=4, beta=1.1 if u1 else 2.3, bc="flux2", theta=.8, u1=u1)
    m, e = common.err(np.array(common.run(metro=True, meas=30000, skip=2, therm=1000, seed=3, **kw)["cube"]).mean(1))
    near(common.run(meas=30000, seed=4, **kw), m, "cube", e)

def test_link_counting():
    for L in (2, 4, 6):
        r = common.run(L=L, bc="cold", therm=1, meas=50, flip=True)
        assert r["nlive"] == analyse.Ni(L) and r["flip"]["nt"] == analyse.Nb(L)

def test_two_loop_scale():
    # d ln(a)/d beta = -3 pi^2/11 + 51/(121 beta)
    h = 1e-3; b = 20.
    assert abs(np.log(analyse.aLambda(b + h) / analyse.aLambda(b - h)) / (2 * h) + 3 * np.pi**2 / 11 - 51 / 121 / b) < 1e-6

import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'src'))
import numpy as np
import cover, geometry, main, series
from spectral import Lambda_lower


def test_geometry():
    F = geometry.solve()[0]
    D = next(S for S in geometry.solve() if not S & F)
    r = geometry.check(F, D)
    assert r['F_lines_per_site'] == [1]
    assert r['kept_links_seen_by_D'] == [(12, 12)] and r['D_links_seen_by_K'] == [(6, 6)]
    assert r['K_pairs(total,same plaquette)'] == [(66, 6)] and r['max_coordinate_displacement'] == [2.0]


def test_series_identity():
    assert series.verify()
    broken = series.closed(); broken[(1, 0, 0, 0)] *= 2
    assert broken != series.character()


def test_haar_limits():
    e = cover.evaluate([cover.I(np.zeros(1))]*3, cover.I(np.zeros(1)), (0, 0), (0, 0), cover.tails(.1))
    assert abs(e[0][0]-1/6) < 1e-9                        # Var(Re tr U d) = 1/6
    assert abs(float(Lambda_lower(0.)[0])-8/3) < 1e-12    # Casimir


def test_cover_refuses_false_claims():
    assert not cover.cover(.5956, (0, 0), (0, 0), .21, .125, -.01, .4, None, 'var', maxbox=10**6)['ok']


def test_small_beta_certificate():
    r = main.one('0.2')
    assert r['certified'] and r['alpha_upper'] < .1


def test_stored_certificate():
    r = json.load(open(os.path.join(HERE, 'results/certificate.json')))
    assert all(v['certified'] for v in r.values()) and r['0.9']['alpha_upper'] <= .9885   # the value stated in NOTES.md; the theorem needs < 1


def test_interval_series_contains_ball_arithmetic():
    """the numpy interval enclosures of the series derivatives agree with 200-bit python-flint balls"""
    from flint import arb, ctx
    from math import factorial as f
    old, ctx.prec = ctx.prec, 200
    rng = np.random.default_rng(1)
    X = np.stack([rng.uniform(0, 2.4, 20), rng.uniform(0, 2, 20), rng.uniform(0, .5, 20), rng.uniform(-1.4, 1.4, 20)])
    P = cover.F_partials(*[cover.I(x) for x in X])
    for o in cover.ORD:
        for i in range(20):
            s = arb(0)
            for m, q in series.closed().items():
                if all(a >= b for a, b in zip(m, o)):
                    c = arb(q.numerator)/q.denominator
                    for a, b, v in zip(m, o, X[:, i]): c = c*(f(a)//f(a-b))*arb(float(v))**(a-b)
                    s += c
            assert P[o].l[i] <= s and s <= P[o].h[i] and P[o].h[i]-P[o].l[i] < 1e-11
    ctx.prec = old

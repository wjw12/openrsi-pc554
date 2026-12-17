"""Evaluate the finite-x elastic bound and replay the angular checks.

All outputs are floating point. The guarantee is the inequality in finite.md.
"""
from math import ceil, exp, isfinite, log, log1p, pi, sqrt
import numpy as np
from scipy.special import digamma
from scipy.optimize import brentq
from scipy.integrate import quad
from verify import F, angular_born, log_critical


def gap_integral(x):
    # psi(1/2+y)-log(y) = y^-2/24 - 7 y^-4/960 + 31 y^-6/8064 + ...
    if x < 1e-3:
        h = (2*pi*x)**2
        return h*(1/24 + h*(-7/960 + h*31/8064))
    return log_critical(x)


def B(z):
    return (11*z*z/(24*np.sqrt(1-2*z*z))
            + sqrt(2)/4*(5/8 + 155*pi/256)*z**3/(1-2*z*z))


def floor(x):
    if not isfinite(x) or x <= 0:
        raise ValueError('x=Tc/P must be finite and positive.')
    target = min(gap_integral(x), B(1/3))
    z = brentq(lambda z: B(z)-target, 0, 1/3, xtol=1e-300)
    if abs(B(z)/target-1) > 1e-10:
        raise ArithmeticError('Inaccurate inversion')
    H = (z*(1-z))**2 * (F(.25+sqrt(2)*z)+F(2.25+sqrt(2)*z))
    K = 4/81 * (F(1+sqrt(2)/3)+F(2.25+sqrt(2)/3))
    return z, min(H,K)/(32*x*x)


def transport_floor(A0, refinement=1):
    """Conservative floor for G A0^2 with A0 = R/Tc. No value of P is used.

    Each interval uses the gap at the left and the rate at the right.
    As with floor(), this evaluates an analytic inequality in floating point.
    """
    if not isfinite(A0) or A0 <= 0 or refinement < 1:
        raise ValueError('Require finite positive R/Tc and refinement >= 1.')
    b = B(1/3)
    c = 2*pi*exp(digamma(.5)-b)
    large = 4*A0*A0/81*F(2+sqrt(2)/3+A0/c)
    xc = brentq(lambda x: gap_integral(x)-b, .001, 3)
    xmin = .25/A0
    if xmin > xc:
        return large
    n = max(1, ceil(log(xc/xmin)/log1p(min(.001, .2/sqrt(A0)))))*refinement
    grid = np.geomspace(xmin, xc, n+1)
    x, q = grid[:-1], grid[1:]
    d = np.array([gap_integral(p) for p in x])
    lo, hi = np.zeros_like(d), np.full_like(d, 1/3)
    for _ in range(58):
        z = (lo+hi)/2
        below = B(z) <= d
        lo = np.where(below, z, lo)
        hi = np.where(below, hi, z)
    if np.max(abs(B(lo)/d - 1)) > 1e-9:
        raise ArithmeticError('Inaccurate cell inversion')
    y = A0*q + sqrt(2)*lo
    cells = (A0*lo*(1-lo))**2/2 * np.array([F(t)+F(t+2) for t in y])
    return min(large, float(cells.min()))


def main():
    first = quad(lambda t: (1.5*t+2)/(1+t)**4, 0, float('inf'))[0]
    second = quad(lambda v: 2*(1.5*v*v+2)*(v+1)/(1+v*v)**5, 0, float('inf'))[0]
    assert abs(first-11/12)<1e-12 and abs(second-5/8-155*pi/256)<1e-12
    print('gap integrals', first, second)
    limit = pi*pi/88*(F(.25)+F(2.25))
    print('limit',limit)
    readings = []
    print('Tc/P   gap floor    X floor        X(kappa=0)   X(+3)         X(-3)')
    for x in (1., .3, .1, .04, .02, .01, .005, .0025, .001, .0001, .00001, .000001):
        z,b = floor(x)
        row = f'{x:6g} {z:.10f} {b:.10f}'
        assert 0 < b < limit
        if x in (.04, .02, .01, .005, .0025):
            for k in (0., 3., -3.):
                ratio, X, _, (r, _, _) = angular_born(x, k, 64)
                readings.append((x,k,r/x,X))
                assert X>=.9995*b and ratio*x/sqrt(2)>=.9995*z
                row += f' {X:13.9f}'
        print(row)
    assert abs(floor(1.e-6)[1]/limit-1) < .001

    print('Tc/P    kappa  R/Tc        X observed    transport-only floor')
    for x,k,A0,X in readings:
        q = transport_floor(A0)
        print(f'{x:6g} {k:4g} {A0:12.6g} {X:13.9f} {q:13.9f}')
        assert X >= .9995*q and q > 0
    print('R/Tc  floor        refined floor')
    for A0 in (.1, 1., 3., 10., 30., 100., 1000., 1e4, 1e5):
        q, q2 = transport_floor(A0), transport_floor(A0, 2)
        assert 0 < q <= q2+2e-13
        print(f'{A0:6g} {q:.10f} {q2:.10f}')
    assert abs(q/limit-1)<.01 and abs(q/q2-1)<.001


if __name__=='__main__':
    main()

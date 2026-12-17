"""Direct numerical checks for the PC-554 elastic edge calculation.

Units P = 1 (or Gamma_N = 1 for point scatterers), hbar = kB = 1.
Both solvers integrate the nonlinear zero-temperature equations. Neither
uses the proposed small-gap expansion to evaluate a stiffness.
"""
from math import expm1, inf, log, log1p, pi, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import digamma, roots_legendre


def F(x):
    z = x - 1
    return .5 - z/3 + z*z/4 if abs(z) < 1e-5 else (z - log1p(z)) / z**2


def coefficient(r, s, a):
    return 2*pi**2 * r**2 * (F(r) + F(s)) / (3 + 2*a)


def log_critical(tc):
    """log(Pcrit/P) by inversion of the linearized (AG) equation."""
    x = 1 / (2*pi*tc)
    return digamma(.5 + x) - log(x)


def frequencies(n):
    x, weights = roots_legendre(n)
    return (1+x)/(1-x), 2*weights/(1-x)**2


def point_impurities(tc, c, n):
    """Broun et al., PRX 15, 041005, Eqs. 18-31, integrate over w_tilde.

    c is the cotangent of the scattering phase shift. delta is the maximum
    gap. y = w_tilde runs from the zero of y-Sigma(y) to infinity.
    """
    alpha = 1 - 1/(1+c*c)
    z, weights = frequencies(n)
    f2 = np.cos(2*pi*np.arange(n)/n)**2

    def solve(delta, measure=False):
        def sigma(y):
            g = np.mean((1 + delta**2*f2/y**2)**(-.5))
            return g / (alpha + (1-alpha)*g*g)

        y0 = brentq(lambda y: y - sigma(y), .5, 2., xtol=1.e-14)
        y = (y0 + z)[:, None]
        den = np.sqrt(y*y + delta*delta*f2)
        g = np.mean(y / den, axis=1)
        dg = np.mean(delta*delta*f2 / den**3, axis=1)
        b = (1-alpha)*g*g
        jac = 1 - dg * (alpha-b) / (alpha+b)**2
        if measure:
            return weights @ (dg*jac)
        integrand = 1/y[:, 0] - 2*np.mean(f2/den, axis=1)*jac
        return log(y0) + weights @ integrand - log_critical(tc)

    delta = brentq(solve, 0, .35, xtol=1.e-13)
    return delta/tc, solve(delta, True)/tc**2


def angular_born(tc, kappa, n):
    """Discretize the Fermi circle and solve for the spectral angles u.

    W(theta) proportional to exp(kappa*cos(theta)). Use an analytic current
    derivative at zero momentum, solving the same Newton matrix in the odd
    sector. The angular and transformed frequency grids both have n nodes.
    """
    theta = 2*pi * np.arange(n)/n
    phi = np.sqrt(2) * np.cos(2*theta)
    v = np.cos(theta)
    W = np.exp(kappa*np.cos(theta[:, None]-theta[None, :]))
    W /= W[0] @ (1-np.cos(2*theta))
    r, p, s, a = [W[0] @ (1-np.cos(m*theta)) for m in range(1, 5)]
    assert abs(p-1) < 1.e-12
    omega, weights = frequencies(n)
    h = n//2
    q = n//4
    I = np.eye(n)

    def solve(gap, measure=False):
        w = omega[:, None]
        u = gap*phi/(w+1)
        for _ in range(8):
            f, g = np.sin(u), np.cos(u)
            A, B = w + g @ W.T, gap*phi + f @ W.T
            res = A*f - B*g
            J = (I*(A*g + B*f)[:, :, None]
                 - W*(g[:, :, None]*g[:, None, :] + f[:, :, None]*f[:, None, :]))
            if np.max(abs(res)) < 3.e-14:
                break
            # u(theta+pi/2) = -u(theta), removes the uniform zero mode.
            M = J[:, :q, :]
            M = M[:, :, :q] - M[:, :, q:h] + M[:, :, h:h+q] - M[:, :, h+q:]
            step = np.linalg.solve(M, res[:, :q, None])[:, :, 0]
            u -= np.hstack([step, -step, step, -step])
        else:
            raise ArithmeticError('nonlinear equation failed to converge')
        if measure:
            src = f*v
            M = J[:, :h, :h] - J[:, :h, h:]
            response = np.linalg.solve(M, src[:, :h, None])[:, :, 0]
            return weights @ np.mean(src[:, :h]*response, axis=1) / np.mean(v*v)
        return weights @ (1/(omega+1) - np.mean(phi*f, axis=1)/gap) - log_critical(tc)

    gap = brentq(solve, .01*tc, 6.*tc, xtol=1.e-13)
    return (sqrt(2)*gap/tc, solve(gap, True)*(r/tc)**2,
            coefficient(r, s, a), (r, s, a))


def main():
    """Print the controls and enforce the two numerical registrations."""
    print('point impurities: c, Tc/Gamma_N, max gap/Tc, X, X_limit, printed, relative error, refinement')
    for c in (inf, 1., 0.):
        exact = 2*pi**2/(5 + 8/(1+c*c))
        for tc in (.04, .02, .01, .005, .0025):
            _, coarse = point_impurities(tc, c, 40)
            gap, X = point_impurities(tc, c, 80)
            print(f'{c:5g} {tc:.4f} {gap:.8f} {X:.8f} {exact:.8f} {4*exact:.8f} '
                  f'{X/exact-1:+.3g} {abs(coarse/X-1):.3g}')
            if tc <= .005:
                assert abs(X/exact-1) < .005 and abs(coarse/X-1) < .0005
            if c == inf:
                born = X
    print('angular Born: kappa, Tc/P, max gap/Tc, X, X_limit, relative error, refinement')
    for kappa in (0., 3., -3.):
        for tc in (.04, .02, .01, .005, .0025):
            _, coarse, _, _ = angular_born(tc, kappa, 32)
            gap, X, exact, rates = angular_born(tc, kappa, 64)
            if tc == .04:
                print('  (R/P, C3/P, C4/P) =', tuple(round(float(v), 9) for v in rates))
            print(f'{kappa:+g} {tc:.4f} {gap:.8f} {X:.8f} {exact:.8f} '
                  f'{X/exact-1:+.3g} {abs(coarse/X-1):.3g}')
            if tc <= .01:
                assert abs(X/exact-1) < .005 and abs(coarse/X-1) < .0005
            if kappa == 0 and tc == .0025:
                print(f'  angular vs point relative error {abs(X/born-1):.3g}')
                assert abs(X/born-1) < .0005
    floor = coefficient(.25, 2.25, 4)
    print(f'sharp infimum {floor:.10f}, isotropic Born {2*pi**2/5:.10f}')
    print('wrapped Gaussian width (radians), X_limit, gap from infimum')
    for width in (1., .3, .1, .03, .01, .003, .001):
        r, _, s, a = [expm1(-.5*m*m*width**2)/expm1(-2*width**2) for m in range(1, 5)]
        C = coefficient(r, s, a)
        print(f'{width:g} {C:.10f} {C-floor:.3g}')
        assert C > floor
    print('fixed r=1: isotropic + symmetric 120-degree peaks, isotropic fraction and X_limit')
    for eps in (.1, .01, 1.e-4, 1.e-8):
        print(f'{eps:g} {coefficient(1, eps/(1.5-.5*eps), 1):.8f}')


if __name__ == '__main__':
    main()

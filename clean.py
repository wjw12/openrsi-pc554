"""Weak elastic transport bound in clean.md. All rates use half-widths."""
from math import cos, exp, hypot, pi, sin, sqrt
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import digamma, ellipkm1
from finite import B, gap_integral, transport_floor
from verify import angular_born


b = B(1/3)
c = 2*pi*exp(digamma(.5)-b)
xc = brentq(lambda x: gap_integral(x)-b, .001, 3)


def D(z):
    # Use the complementary parameter of the complete elliptic integral.
    return 2/(pi*hypot(z,sqrt(2))) * ellipkm1(z*z/(z*z+2))


def clean_floor(A0):
    """Lower bound on G. The finite trial set gives a conservative value."""
    if A0 <= 0:
        raise ValueError("Expected a positive transport half-width divided by Tc.")
    if 4*A0*xc >= 1:
        return 0.
    alpha = 3*A0/c
    best = 0.
    for i in range(-42, 43):
        z = alpha**(1/3) * 2**(i/8)
        d = D(z)
        q = z/(z+alpha) * (1-z*d-sqrt(4*alpha*d/(z*hypot(z, sqrt(2)))))
        best = max(best, q)
    return best


def stiffness_floor(A0):
    """Analytic inequalities evaluated in floating point as examples."""
    return max(clean_floor(A0), transport_floor(A0)/A0**2)


def check():
    for z in (.02, .2, 2.):
        d = 2/pi*quad(lambda t: (z*z+2*sin(t)**2)**(-.5), 0., pi/2)[0]
        grad = 2/pi*quad(lambda t: 8*z*z*cos(t)**2/(z*z+2*sin(t)**2)**2, 0., pi/2)[0]
        print('z, D(z), gradient norm squared',z,d,grad)
        assert abs(d/D(z)-1) < 1e-8 and abs(grad*z*hypot(z,sqrt(2))/4-1) < 1e-8
    print('R/Tc   weak-transport G floor   combined G floor')
    for A0 in (1e-12, 1e-9, 1e-6, 1e-4, .001, .003, .01, .03, .1, .3, 1., 3., 10., 100.):
        weak, both = clean_floor(A0), stiffness_floor(A0)
        print(f'{A0:8g}  {weak:.10f}  {both:.10f}')
        assert 0 < both <= 1 and 0 <= weak <= both
    assert clean_floor(1e-12) > .99
    readings = 0
    for x in (.04, .02, .01, .005, .0025):
        for k in (0., 3., -3.):
            _, X, _, (r, _, _) = angular_born(x,k,64)
            A0 = r/x
            assert X/A0**2 >= .9995*stiffness_floor(A0)
            readings += 1
    print('Nonlinear comparisons passed', readings)


if __name__ == '__main__':
    check()

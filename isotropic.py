"""Near-clean Born reference. Construct solutions from the lower frequency."""
from math import exp, hypot, log, pi, sqrt
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ellipe, ellipkm1
from clean import clean_floor
from verify import log_critical


def reference(log_z0, logarithmic):
    # Some z0 are too small for a naive call with z0**2.
    def d(z):
        if z < 1.e-7:
            return sqrt(2)/pi*(log(4*sqrt(2))-log(z))
        return 2/(pi*hypot(z,sqrt(2))) * ellipkm1(z*z/(z*z+2))

    def terms(z):
        den = hypot(z, sqrt(2))
        diff = d(z) - 2*ellipe(2/(2+z*z))/(pi*den)
        pair = 2*den*ellipe(2/(2+z*z))/pi - z*z*d(z)
        return diff, pair

    # For the very small z0 below, z0 and the integral on (0,z0)
    # are negligible at double precision. The leading log in D(z0)
    # is retained. Use the complete integral otherwise.
    z0 = exp(log_z0)
    rho = 1/d(z0)
    opts = dict(epsabs=2e-11,epsrel=2e-11)
    if logarithmic:
        def integrate(f):
            return quad(lambda t: exp(t)*f(exp(t)),max(-55.,log_z0),0.,**opts)[0] + \
                   quad(lambda t: f(1/t)/t**2,0.,1.,**opts)[0]
    else:
        def integrate(f):
            return quad(f,z0,1.,**opts)[0] + quad(f,1.,float('inf'),**opts)[0]
    gap_correction = integrate(lambda z: terms(z)[0]*terms(z)[1])
    loss_integral = integrate(lambda z: terms(z)[0]**2)
    low = quad(lambda z: terms(z)[1],0.,z0,**opts)[0] if z0>1e-14 else 0.
    target = -log(rho) - (1.5*log(2)-.5) + low + rho*gap_correction
    tc = brentq(lambda t: log_critical(t)-target,.001,1.e5)
    return 1/tc, 1-z0/rho-rho*loss_integral


if __name__ == '__main__':
    print('log z0    R/Tc          G             weak floor    max change')
    for a in (-2.,-10.,-50.,-150.,-300.,-600.):
        r,g = reference(a, False)
        rr,gg = reference(a, True)
        change = max(abs(r/rr-1),abs(g/gg-1))
        floor = clean_floor(r)
        print(f'{a:6g}  {r:.10f}  {g:.10f}  {floor:.10f}  {change:.3g}')
        assert change < 1e-6 and floor <= g <= 1.
    assert floor > .1

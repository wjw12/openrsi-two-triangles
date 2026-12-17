"""Exact scalar bounds for the coupled-triangle frequency proof. Python 3."""
from fractions import Fraction as Q
from math import comb, factorial as fac


def exp_upper(x, n=35):
    assert x >= 0 and x < n + 2
    return sum(x**k / fac(k) for k in range(n + 1)) + (
        x**(n + 1) / fac(n + 1) / (1 - x / (n + 2)))


def atan_partial(x, n):
    return sum((-1)**k * x**(2*k+1)/(2*k+1) for k in range(n))


def check():
    # Machin formula. First partial sum ends negative and second positive.
    pi_low = 16*atan_partial(Q(1, 5), 12) - 4*atan_partial(Q(1, 239), 5)
    gaussian = pi_low**2/2
    assert gaussian > Q(49348, 10000)

    b = Q(8, 3)
    p = Q(47, 100)
    eb = exp_upper(b)
    cap = 0
    for m in range(1, 7):
        lower = 2 / eb * sum(comb(m+j, m)*b**(2*j)/fac(2*m+2*j)
                             for j in range(15))
        cap += (p/2)**(2*m) / (fac(m)**2 * lower)
    # c_m >= 2 exp(-b)/(2m)! and binomial(2m,m) <= 4^m
    cap += eb/2 * p**14 / (1-p*p)
    jump = 4*pi_low*p - 6*cap
    assert cap < Q(384, 1000)
    assert jump > Q(3603, 1000)
    print('Gaussian floor > 4.9348, approximate bound %.10f' % float(gaussian))
    print('cosh excess < 0.384, approximate bound %.10f' % float(cap))
    print('Poisson floor > 3.603, approximate bound %.10f' % float(jump))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("assertions required")
    check()

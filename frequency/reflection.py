"""Exact checks of the scalar inequalities in reflection.md."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("assertions required")
a = Q(1,4)
k = a*(1-a)
eta = k*(1/a + 1/(1-a) + 1/(1+a) + 1/(2-a))/2
assert eta == Q(22,35)
delta = Q(27,1000)
r = Q(27,100)
assert 1-eta < Q(2,3) and delta/(1-eta) < r*r
lhs = Q(787,1000)
lo = Q(432,1000)
rhs = Q(764,1000)
assert 1-r*r > lhs and (1-r*r-lhs)**2 > 4*r*r/15
assert delta*(6+Q(35,39)) < lo**2
assert 4*(1/(2-a)+1/(2+a)) + (1/(2-a)+1/(4+a))/(1-a) < 1/k
assert 2*sum(1/t**2+1/t for t in (1+a,2-a)) < 1/k
assert lo+4*r*r+2*r**3 < rhs < lhs
pi0 = Q(314159,100000)
assert (1+delta)*pi0**2/2 > Q(5068,1000)
print('Reflection lower test > 0.787, upper test < 0.764')
print('Gaussian floor > 5.068')

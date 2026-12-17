"""Check the rate separation after the reflection bound."""
from fractions import Fraction as Q
from math import comb
from frequency.check import atan_partial

def verify():
    pi0 = Q(314159,100000)
    assert 16*atan_partial(Q(1,5),12)-4*atan_partial(Q(1,239),5)>pi0
    delta=Q(27,1000)
    L=(1+delta)*pi0**2/2
    assert L>Q(5068,1000)
    x2=L/9
    # Integrate a degree-17 upper Taylor polynomial for asinh on [0,x].
    upper=sum((-1)**j*comb(2*j,j)*x2**(j+1) /
              (4**j*(2*j+1)*(2*j+2)) for j in range(9))
    bound=L-18*upper
    assert bound>Q(205,1000)
    print("I_G > 5.068 and I_G - I_P > 0.205, gap bound approximately",float(bound))

if __name__=='__main__':
    if not __debug__: raise RuntimeError("assertions required")
    verify()

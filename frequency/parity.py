"""All-order even/odd analytic coefficient check. Python 3, integer arithmetic."""
from fractions import Fraction as Q
from math import comb, factorial, lcm
from check import exp_upper, atan_partial

N = 65536
scale = 10**24
mmax = 6
R = [Q(x, 1000) for x in (455,550,645,605,390,415)]
M = Q(24,100)


def ceil(n,d):
    return -(-n//d)


def tables():
    """Lower and upper scaled coefficients of (F_a F_b)^m."""
    low = [[] for _ in R]
    high = [[] for _ in R]
    pairs = [(a,b) for a in range(mmax+1) for b in range(mmax+1) if a+b]
    L = {ab: 0 for ab in pairs}
    U = L.copy()
    L[0,0] = U[0,0] = scale  # inclusive prefix sums, constant series
    last = {}
    for n in range(N):
        for a,b in pairs:  # each predecessor already includes index n
            den = 4*n+a+3*b
            lo = 4*(a*L.get((a-1,b),0)+b*L.get((a,b-1),0))//den
            hi = ceil(4*(a*U.get((a-1,b),0)+b*U.get((a,b-1),0)),den)
            if n==N-mmax:
                assert hi <= last[a,b]
            if n==N-mmax-1:
                last[a,b] = lo
            L[a,b] += lo
            U[a,b] += hi
            if a==b:
                low[a-1].append(lo)
                high[a-1].append(hi)
    return low,high


def evenodd():
    low,high = tables()
    d = Q(8,3)
    e = exp_upper(d)
    def c(m):
        return 2/e*sum(comb(m+j,m)*d**(2*j)/factorial(2*m+2*j) for j in range(15))
    def initial(k,parity):
        return sum(R[j-1]*Q(high[j-1][k-j],scale*factorial(2*j))
                   for j in range(1,k+1) if j%2==parity)
    first = [initial(k,k%2) for k in range(1,mmax+1)]
    caps = []
    for parity in (1,0):
        fac = [((R[j-1] if j%2==parity else 0)/Q(factorial(2*j))-M*c(j))
               for j in range(1,mmax+1)]
        den = lcm(*(f.denominator for f in fac))
        coeff = [int(f*den) for f in fac]
        rows = [hi if f>=0 else lo for hi,lo,f in zip(high,low,fac)]
        mx = max(sum(b*row[k-j] for j,(b,row) in enumerate(zip(coeff,rows),1))
                 for k in range(mmax+1,N+1))
        tail = M + sum(R[j-1]*Q(high[j-1][N-j],scale*factorial(2*j))
                       for j in range(1,mmax+1) if j%2==parity)
        cap = max(M+Q(mx,den*scale),tail,
                  *(initial(k,parity) for k in range(2,mmax+1)))
        caps.append(cap)
    print("B_odd(k), B_even(k) caps for k >= 2", *(float(x) for x in caps))
    print("B_m(m), m = 1..6", *(float(x) for x in first))
    p = Q(565,1000)
    def w(m):
        return (p/2)**(2*m)/factorial(m)**2
    rest = max(caps)/M * (sum(w(m)/c(m) for m in range(7,15))
                          + e/2*p**30/(1-p*p))
    # Restrict D's first coefficient to a small interval. The all-ones
    # probability in D^m is exactly this coefficient to the power m.
    def value(i,n=2048):
        total = rest
        for m in range(1,mmax+1):
            b = caps[(m-1)%2]
            dif = first[m-1]-b
            t = Q(i+(dif>0),n)
            total += w(m)*factorial(2*m)/R[m-1]*(b+dif*t**m)
        return total
    bound = max(value(i) for i in range(2048))
    pi_low = 16*atan_partial(Q(1,5),12)-4*atan_partial(Q(1,239),5)
    answer = 4*pi_low*p-6*bound
    print("cosh excess bound %.10f, Poisson floor %.10f" % (float(bound),float(answer)))
    assert answer > Q(41536,10000)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    evenodd()

"""Exact check of the free Gibbs marginal bounds. Standard Python only."""
from itertools import combinations
from math import factorial
from fractions import Fraction as Q

def run(count):
    states=list(combinations(range(6),count))
    n=len(states)
    # M = -30 dGamma(K), t=3, so the target exponential is exp(M/10).
    M=[[0]*n for _ in states]
    for j,s in enumerate(states):
        for a in s:
            for b in range(6):
                if b in s:continue
                h=10 if a//3==b//3 else [7,4,2][a%3] if a%3==b%3 else 0
                sign=(-1)**sum(min(a,b)<c<max(a,b) for c in s)
                i=states.index(tuple(sorted((set(s)-{a})|{b})))
                M[i][j]=3*h*sign
    assert all(list(x)==y for x,y in zip(zip(*M),M))
    R=Q(max(sum(map(abs,row)) for row in M),10)
    N=110
    # Horner after rescaling by 10^N N!. No intermediate divisions.
    T=[[int(i==j) for i in range(n)] for j in range(n)]
    scale=1
    for k in range(N,0,-1):
        scale*=10*k
        T=[[sum(a*b for a,b in zip(row,col))+scale*(i==j)
            for j,col in enumerate(zip(*T))] for i,row in enumerate(M)]
    assert scale==10**N*factorial(N) and R<N+2
    err=scale*R**(N+1)/factorial(N+1)/(1-R/(N+2))
    diag=[row[i] for i,row in enumerate(T)]
    assert min(diag)>err
    def bounds(i):
        def calc(a,b):
            return sum(d+a*err for d,s in zip(diag,states) if i in s)/(sum(diag)+b*n*err)
        return calc(-1,1),calc(1,-1)
    rho=list(map(bounds,range(6)))
    assert all(0<a<=b<1 for a,b in rho)
    mx=max(sum((1-a if i in s else b)**2 for i,(a,b) in enumerate(rho)) for s in states)
    print(count,'row norm',float(R),'occupations',*[round(float(a),9) for a,b in rho],
          'max squared distance <',float(mx)+1e-10)
    assert mx<Q(1407,1000)
    assert all(Q(315,1000)<a and b<Q(685,1000) for a,b in rho)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('assertions required')
    run(2)
    run(4)

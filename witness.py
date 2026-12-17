"""Standalone integer enclosures adapted from the R226 and R263 checkers."""
from pathlib import Path
from math import factorial, isqrt
import json

import numpy as np

W = 10**10
S = 10**130
ORDER = 128


def ceildiv(a, b):
    return -((-a)//b)


def norm(a):
    return max(abs(a).sum(axis=1))


def mul(X,Y):
    a,e = X
    b,f = Y
    return (a@b)//S, len(a) + ceildiv(e*norm(b)+f*norm(a)+e*f,S)


def poisson(m,beta):
    """Upper bound on beta^2 l_P(m/(W beta)), in units of 1/S."""
    a = abs(m)
    d = W*beta
    lo = isqrt((d*d+a*a)*S*S)//d
    # x = a/d, log(x + sqrt(1+x*x)) = 2 atanh(z)
    w = a*S + (lo+1)*d
    z = ceildiv(S*(w-S*d), w+S*d)
    assert 0 <= z < S
    zz = ceildiv(z*z,S)
    assert zz < S
    p, s = z, 0
    for j in range(160):
        s += ceildiv(p,2*j+1)
        p = ceildiv(p*zz,S)
    s += ceildiv(p*S,(2*160+1)*(S-zz))
    return beta**2*(ceildiv(2*a*s,d) + S-lo)


DATA = Path(__file__).parent
ORDER = 62


def hop(m):
    # Return -K times the field denominator W.
    n = 3*m
    b = np.zeros((n,n), dtype=object)
    for i in range(n):
        for j in range(3*(i//3),3*(i//3)+3):
            if i != j:
                b[i,j] = W
        if m > 1:
            j = (i+3)%n
            t = W//20 * (7,4,2)[i%3]
            b[i,j] += t
            b[j,i] += t
    return b


def endpoint(m, rows):
    n = 3*m
    den = W*len(rows)
    eye = S*np.eye(n,dtype=object)
    b = hop(m)
    idx = np.arange(n)
    nz = np.array([np.flatnonzero(row) for row in b+eye])
    assert (8**(ORDER+1))*factorial(ORDER+1) >= 2*S
    prod = eye,0
    for row in rows:
        b[idx,idx] = row
        assert 8 * 3 * norm(b) <= den
        sparse = 3*b[idx,nz.T].T[:,None,:]
        x = eye
        for j in range(ORDER,0,-1):
            x = eye + (sparse @ x[nz])[:,0,:]//(j*den)
        # ||3b/den||_inf <= 1/8. Horner rounding <= 2n, tail <= 1, in units of 1/S.
        prod = mul((x,2*n+1),prod)
    return prod


def coeff(prod, count):
    """e_j = tr(X B_{j-1})/j, B_j = e_j I - X B_{j-1}."""
    n = len(prod[0])
    eye = np.eye(n,dtype=object)
    pair = S*eye,0
    for j in range(1,count+1):
        a,err = mul(prod,pair)
        t = a.trace()//j
        e = ceildiv(n*err,j)+1
        pair = t*eye-a, e+err
    return t,e


def verify(tag, suffix=""):
    m = int(tag[1:])
    with np.load(DATA/f'{tag}{suffix}.npz',allow_pickle=False) as data:
        w = data['w']
    assert w.shape == ((4096 if suffix else 256),3*m) and w.dtype.kind == 'i'
    w = w.astype(object)
    assert all(type(x) is int for x in w.flat)
    up,du = coeff(endpoint(m,w),m)
    dn,dd = coeff(endpoint(m,-w),2*m)
    assert up > du and dn < -dd, (tag,up,du,dn,dd)
    if tag[0]=='P':
        a,b = 3*sum(poisson(x,1) for x in w.flat), len(w)*S
    else:
        assert tag[0]=='G'
        a,b = 3*sum(x*x for x in w.flat), 2*len(w)*W*W
    q,r = divmod(ceildiv(a*10**9,b),10**9)
    return f'{tag} {q}.{r:09d} {up/S:.6e} {du/S:.2e} {dn/S:.6e} {dd/S:.2e}'


if __name__=="__main__":
    if not __debug__: raise RuntimeError("assertions required")
    for suffix in ("","fine"):
        for tag in ("G2","P2"): print(suffix or "base",verify(tag,suffix),flush=True)

"""Check the cyclic first variation at a supplied time grid. Floating point only."""
from pathlib import Path
import numpy as np
from witness import W, hop

def flow(v):
    # Hole generator +K. Ordered cumulative products from both ends avoid inverting X.
    h = 3 / len(v)
    a = -np.asarray(hop(2),float) / W
    A = a[None,:,:]+np.eye(6)*v[:,None,:]
    l,U = np.linalg.eigh(A*h/2)
    half = (U*np.exp(l[:,None,:])) @ U.transpose(0,2,1)
    whole = half@half
    forward, back = np.empty_like(half),np.empty_like(half)
    f=g=np.eye(6)
    for i in range(len(v)):
        forward[i]=half[i]@f
        back[-1-i]=g@half[-1-i]
        f=whole[i]@f
        g=g@whole[-1-i]
    M=forward@back
    grad=np.trace(f)*np.diagonal(M,axis1=1,axis2=2)-np.diagonal(M@M,axis1=1,axis2=2)
    return (np.trace(f)**2-np.trace(f@f))/2, grad

def report(tag,v):
    f,g=flow(v)
    p=v if tag=="G" else np.arcsinh(v)
    c=-np.sum(p*g)/np.sum(g*g)
    residual=np.linalg.norm(p+c*g)/np.linalg.norm(p)
    L=v*v/2 if tag=="G" else p*v-np.hypot(v,1)+1
    print(tag,len(v),"action %.10f  c2 %.6g  multiplier %.8g  relative %.6g"%
          (3*L.sum()/len(v),f,c,residual),flush=True)

if __name__=="__main__":
    for tag in "GP":
        v=np.load(Path(__file__).with_name(tag+"2.npz"))["w"]/W
        for n in (64,128,256):
            report(tag,v.reshape(n,-1,6).mean(1))

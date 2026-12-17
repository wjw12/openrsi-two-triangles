"""Generate finer trial controls. The standalone integer verifier decides feasibility."""
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from stationary import flow, report
from witness import W

if __name__=="__main__":
    base=Path(__file__).parent
    for tag in "GP":
        v=np.load(base/(tag+"2.npz"))["w"]/W
        spline=CubicSpline(np.arange(len(v)+1), np.vstack([v,v[0]]), bc_type="periodic")
        for n in (512,1024,4096):
            x=spline((np.arange(n)+.5)*len(v)/n-.5)
            c=brentq(lambda c:flow(x*c)[0]+1.e-4,.999,1.001,xtol=1.e-14)
            w=np.rint(W*c*x).astype(np.int64)
            report(tag,w/W)
            if n==4096:
                np.savez(base/(tag+"2fine.npz"),w=w)

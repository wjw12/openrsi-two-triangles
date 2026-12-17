"""Print marginal and ratio intervals with the frozen guards."""
from analyse import load,summarise
from pathlib import Path
import sys,numpy as np
from scipy.stats import t
for L,target in [(0,13.96),(96,17.2)]:
    arms=[]
    for u in [1.6,2.0]:
        rows=load(Path(sys.argv[1])/f'{u}-{L}',24,717124)
        z=summarise(rows)
        e=max(z['scan'].values())*t.ppf(1-.05/8,23)
        p=z['sign']+np.array([e,0,-e])
        count=sum(z['entries'])
        occupied=np.count_nonzero(z['entries'])
        contrasts=[z[k]/z[k+'_se'] for k in ['start','drift']]
        ok=count>=100 and occupied>=12 and max(map(abs,contrasts))<=4 and z['discrepancy']<1e-6 and p.max()<1 and p.min()>0
        print(L,u,int(count),occupied,'max discrepancy',z['discrepancy'],'contrasts',*contrasts,'support',ok,'L',-np.log(p))
        arms.append((-np.log(p),ok))
    a,b=arms
    slope=8*np.log(b[0]/a[0][::-1])
    band=target*np.array([.93,1.07])
    print('slope',slope,'band',band,'decision',('unresolved' if not a[1]*b[1] else 'pass' if slope[0]>=band[0] and slope[-1]<=band[1] else 'reject' if slope[-1]<band[0] or slope[0]>band[1] else 'unresolved'))

"""Read completed chains without pooling a failed or missing cell."""
import json
import sys
from pathlib import Path
import numpy as np
from scipy.stats import t
from run import columns, child_seed


def load(folder,chains,root_seed):
    directory=Path(folder)
    if list(directory.glob('*.failure')):
        raise ValueError(f"{folder}: recorded failure")
    rows=[json.loads(p.read_text()) for p in sorted(directory.glob('chain-*.json'))]
    if len(rows)!=chains or chains<4:
        raise ValueError(f"{folder}: need all expected chains, minimum four")
    common=rows[0]['params']
    for j,row in enumerate(rows):
        p=row['params']
        seed=child_seed(root_seed,p['m'],p['u'],p['L'],p['w'],j)
        if (p!=dict(common,j=j,seed=seed,start=j%2)
              or row['columns']!=columns
              or np.asarray(row['sums']).shape!=(p['blocks'],len(columns))):
            raise ValueError(f"{folder}: incompatible chain {j}")
    return rows


def se(x):
    return x.std(ddof=1)/np.sqrt(x.size)


def scan(x):
    chains,blocks=x.shape
    divs=[2**i for i in range(blocks.bit_length()) if not blocks%(2**i)]
    return {str(d):se(x.reshape(chains,blocks//d,d).mean(axis=-1))
            for d in sorted(set(divs+[blocks]))}


def contrast(x):
    h=x.shape[1]//2
    early=x[:,:h].mean(axis=1)
    late=x[:,-h:].mean(axis=1)
    a,b=x[::2].mean(axis=1),x[1::2].mean(axis=1)
    return dict(drift=late.mean()-early.mean(),drift_se=se(late-early),
                start=b.mean()-a.mean(),start_se=np.hypot(se(a),se(b)))


def ratio(d,x):
    """Delete-chain jackknife and influence-series blocking."""
    N=len(d)
    loo_d=d.sum()-d.sum(axis=1)
    err=max(scan(d).values())
    if d.mean()<=t.ppf(.975,N-1)*err or np.any(loo_d<=0):
        return None
    estimate=x.mean()/d.mean()
    loo=(x.sum()-x.sum(axis=1))/loo_d
    influence=(x-estimate*d)/d.mean()
    return dict(mean=estimate,jk=(N-1)*se(loo),scan=scan(influence),**contrast(influence))


def summarise(rows):
    p=rows[0]['params']
    m,u,L,w=p['m'],p['u'],p['L'],p['w']
    C=len(rows)
    n=3*m
    data=np.asarray([row['sums'] for row in rows])
    if p['blocks']<2 or not np.isfinite(data).all():
        raise ValueError('non-finite blocks or fewer than two per chain')
    b={name:data[:,:,j]/p['size'] for j,name in enumerate(columns)}
    d=1-2*b['negative']/w
    err=scan(d)
    err_max=max(err.values())
    entries=data[:,:,1].sum(axis=1)
    result=dict(m=m,u=u,L=L,w=w,chains=C,seconds=sum(r['seconds'] for r in rows),
                discrepancy=data[:,:,11].max(),entries=entries.tolist(),
                longest=data[:,:,2].max(),accept=b['accepted'].mean()/w,
                swaps_per_sweep=b['swapped'].mean(),raw=b['raw'].mean(),raw_scan=scan(b['raw']),
                pin=b['pin'].mean()/n,pin_scan=scan(b['pin']/n),
                field=b['field'].mean()/n,field_scan=scan(b['field']/n),
                sign=d.mean(),chain_sign=d.mean(axis=1).tolist(),scan=err,**contrast(d))
    if entries.sum() and err_max>0:
        result.update(ess=(1-d.mean()**2)/err_max**2,
                      screen95=t.ppf(.975,C-1)*err_max)
    z=b['sign']
    r=b['signed_raw']/n
    if L:
        q=(r-L*z)/(3*u)
        f=-u
    else:
        q=2*(r-3*u*z/(2*np.cosh(u)-2))/(3*u)
        f=-u*u*np.sinh(u)/(2*np.cosh(u)-2)
    result.update(sweep_sign=z.mean(),sweep_scan=scan(z),double=ratio(z,(z-q)/2),
                  exact_field=f,physical_field=ratio(z,b['signed_field']/n))
    return result


def save_pilots(out):
    # Public grid only.
    reports=[]
    sums=[]
    for m in (2,3,4):
        for u in (2,3,4):
            for L,w in ((0,24),(24,12),(48,12),(96,12)):
                rows=load(out/f'{m}_{u}_{L}_{w}',8,2691304)
                sums.extend(rows)
                reports.append(summarise(rows))
    ed=json.loads((out/'checks.json').read_text())['reference']
    for label,values in [('summary',reports),('blocks',sums)]:
        with (out/(label+'.jsonl')).open('w') as f:
            for row in values:
                print(json.dumps(row,allow_nan=False,separators=(',',':')),file=f)
    for r in reports:
        f=r['physical_field']
        d=r['double']
        dz=(d['mean']-ed[f"{r['u']}_{r['L']}"]['double'])/max(d['jk'],*d['scan'].values())
        print(r['m'],r['u'],r['L'],
              f"{r['sign']:.6f} {max(r['scan'].values()):.6f} {r['ess']:.0f}",
              f"entries {sum(r['entries']):.0f} max {r['longest']:g}",
              f"drift {r['drift']/r['drift_se']:.2f} start {r['start']/r['start_se']:.2f}",
              f"F {(f['mean']-r['exact_field'])/max(f['jk'],*f['scan'].values()):.2f}",
              f"D {d['mean']:.5f} ±{max(d['jk'],*d['scan'].values()):.5f}",
              f"z {dz:.2f}" if r['m']==2 else '')


if __name__=='__main__':
    if sys.argv[1]=='pilot':
        save_pilots(Path('scratch')/sys.argv[2])
    else:
        report=summarise(load(sys.argv[1],int(sys.argv[2]),int(sys.argv[3])))
        print(json.dumps(report,allow_nan=False,indent=2))

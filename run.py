"""Block sums for independently seeded absolute canonical walks on M triangles."""
import argparse
import concurrent.futures as futures
import hashlib
import io
import json
from pathlib import Path
import subprocess
import time
import numpy as np

source = Path(__file__).with_name('sample.cpp')
columns = ('negative entries longest accepted swapped sign raw signed_raw '
           'field field2 pin discrepancy signed_field').split()
flags = ['-std=c++17', '-O3', '-march=native', '-fno-math-errno']

def kinetic(m):
    k = np.zeros((3*m,3*m))
    for c in range(m):
        for r,t in enumerate([.35,.20,.10]):
            i = 3*c+r
            j = 3*((c+1)%m)+r
            if m>1:
                k[i,j] -= t
                k[j,i] -= t
            for s in range(3):
                if r!=s:
                    k[i,3*c+s] = -1
    return k

def compile_to(out):
    out.mkdir(exist_ok=True, parents=True)
    binary = (out/'sample').resolve()
    subprocess.run(['g++', *flags, str(source), '-o', str(binary)],check=True)
    return binary

def inputs(m,u,L,w,seed,start,warm,blocks,size,swaps,validate=0):
    k = kinetic(m)
    levels,axes = np.linalg.eigh(k)
    def hop(s):
        return (axes*np.exp((3*s/max(L,1))*levels))@axes.T
    spec = np.concatenate([levels,axes.ravel(),hop(-1).ravel(),hop(1).ravel()])
    return ' '.join(map(str,[m,w,L//w,u,seed,start,warm,blocks,size,swaps,validate,*spec]))

def child_seed(seed,m,u,L,w,j):
    key = json.dumps([seed,m,float(u),L,w,j]).encode()
    return int.from_bytes(hashlib.sha256(key).digest()[:8],'little')

def execute(binary,out,params):
    dest = out/f"chain-{params['j']:04d}.json"
    if dest.exists():
        previous = json.loads(dest.read_text())
        if previous['params']!=params or previous['columns']!=columns:
            raise ValueError(f"incompatible restart {dest}")
        if np.asarray(previous['sums']).shape != (params['blocks'],len(columns)):
            raise ValueError(f"malformed restart {dest}")
        return
    args = {k:params[k] for k in ('m','u','L','w','seed','start','warm','blocks','size','swaps')}
    tic = time.monotonic()
    res = subprocess.run([str(binary)],input=inputs(**args),capture_output=True,text=True)
    elapsed = time.monotonic()-tic
    try:
        res.check_returncode()
        sums = np.loadtxt(io.StringIO(res.stdout),ndmin=2)
        if sums.shape != (args['blocks'], len(columns)) or not np.isfinite(sums).all():
            raise ValueError("invalid block output")
        row = dict(params=params,seconds=elapsed,columns=columns,sums=sums.tolist())
        tmp = dest.with_suffix('.tmp')
        tmp.write_text(json.dumps(row,allow_nan=False)+'\n')
        tmp.replace(dest)
    except Exception as err:
        dest.with_suffix('.failure').write_text(json.dumps(
            dict(params=params,seconds=elapsed,error=str(err),stderr=res.stderr,
                 stdout=res.stdout))+'\n')
        raise RuntimeError(f"{dest}: {err}, {res.stderr}") from err

def run(binary,out,m,u,L,w,seed,chains,warm,blocks,size,swaps,jobs):
    if (m not in {1,2,3,4,6,8} or not 0<u<=4 or w<1 or L<0 or L%w or seed<0
        or min(chains,blocks,size,jobs)<1 or min(warm,swaps)<0
        or size*w>=2**30 or (blocks*size+warm)*max(w,swaps)>=2**31):
        raise ValueError("invalid grid, nonpositive budget, or unsupported parameters")
    out.mkdir(parents=True,exist_ok=True)
    rev = hashlib.sha256(source.read_bytes()+Path(__file__).read_bytes()).hexdigest()
    binary_hash = hashlib.sha256(binary.read_bytes()).hexdigest()
    with futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        pending=[]
        for j in range(chains):
            p = dict(m=m,u=u,L=L,w=w,seed=child_seed(seed,m,u,L,w,j),j=j,start=j%2,
                     warm=warm,blocks=blocks,size=size,swaps=swaps,source=rev,binary=binary_hash)
            pending.append(pool.submit(execute,binary,out,p))
        for done in futures.as_completed(pending):
            done.result()

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('out',type=Path)
    a.add_argument('--binary',type=Path)
    a.add_argument('--u',type=float,required=True)
    for name in ['m','L','w','seed','chains','warm','blocks','size','jobs']:
        a.add_argument('--'+name,type=int,required=True)
    a.add_argument('--swaps',type=int,default=1)
    opts=vars(a.parse_args())
    if opts['binary'] is None:
        opts['binary']=compile_to(opts['out'])
    else:
        opts['binary']=opts['binary'].resolve()
    run(**opts)

if __name__=='__main__':
    main()

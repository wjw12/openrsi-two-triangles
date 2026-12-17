from pathlib import Path
from run import compile_to, run
import sys
base=Path(sys.argv[1])
binary=compile_to(base)
for u in (1.6,2.0):
    for L,w in [(0,24),(96,12)]:
        print(u,L,flush=True)
        run(binary,base/f'{u}-{L}',2,u,L,w,717124,24,1024,128,512,1,int(sys.argv[2]))

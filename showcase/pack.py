"""Runs beside the solver: packs each finished write time into frames/<t>.npz and deletes it."""
import sys,os,time,shutil,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from foam import field
NEED={'jet':('Q','magU'),'car':('Q','magU'),'dam':('alpha.water','magU'),'step':('rho',),'plume':('T',)}
c=sys.argv[1]; pid=int(sys.argv[2]); need=NEED[os.path.basename(c)]; out=c+'/frames'; os.makedirs(out,exist_ok=True)
def get(d,n):
    if n=='magU': U=field(d+'/U'); return np.sqrt((U**2).sum(-1))
    if n=='rho': return field(d+'/p')/field(d+'/T')
    return field(d+'/'+n)
def alive():
    try: os.kill(pid,0); return True
    except OSError: return False
while True:
    a=alive(); T=sorted((d for d in os.listdir(c) if d.replace('.','',1).isdigit() and float(d)>0),key=float)
    for t in (T[:-1] if a else T):
        try: np.savez(f'{out}/{t}.npz',**{n:np.clip(get(f'{c}/{t}',n),-6e4,6e4).astype(np.float16) for n in need})
        except Exception as e: print('pack',t,e,flush=True)
        shutil.rmtree(f'{c}/{t}')
    if not a: break
    time.sleep(1)
print(c,len(os.listdir(out)),'frames',flush=True)

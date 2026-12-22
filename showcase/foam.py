import numpy as np,re,os
def field(path):
    b=open(path,'rb').read(); i=b.index(b'internalField'); h=b[i:i+200]
    m=re.match(rb'internalField\s+uniform\s+\(?([^;)]*)\)?;',h)
    if m: return np.array([float(x) for x in m[1].split()])
    m=re.match(rb'internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(',h); n=int(m[2]); c={b'scalar':1,b'vector':3}[m[1]]
    s=i+m.end()
    if b'binary' in b[:400]: a=np.frombuffer(b,dtype='<f8',count=n*c,offset=s)
    else: a=np.array(b[s:b.index(b'\n;',s)].replace(b'(',b' ').replace(b')',b' ').split(),dtype=float)[:n*c]
    return a.reshape(n,c) if c>1 else a
def times(c):
    if os.path.isdir(c+'/frames'): return sorted((f[:-4] for f in os.listdir(c+'/frames')),key=float)
    t=[]
    for d in os.listdir(c):
        try: t.append((float(d),d))
        except ValueError: pass
    return [d for _,d in sorted(t)]
def load(c,t,n):
    """Field n of time t, from the packed frame if there is one, else from the case."""
    f=f'{c}/frames/{t}.npz'
    if os.path.exists(f): return np.load(f)[n].astype(np.float32)
    if n=='rho': return field(f'{c}/{t}/p')/field(f'{c}/{t}/T')
    if n=='magU':
        U=field(f'{c}/{t}/U'); return np.sqrt((U**2).sum(1)) if U.ndim==2 else np.zeros(cells(c),np.float32)
    return field(f'{c}/{t}/{n}')
def cells(c):
    import foamgrid; return foamgrid.labels(c+'/constant/polyMesh/owner').max()+1

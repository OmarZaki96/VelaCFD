"""Sample a snappyHexMesh (octree) solution on uniform grids, without VTK's OpenFOAM reader."""
import numpy as np, re
from scipy.ndimage import zoom, distance_transform_edt, gaussian_filter, label
from foam import field
def _list(path, dt, width=1):
    b=open(path,'rb').read(); i=b.index(b'}',b.index(b'FoamFile'))+1
    m=re.compile(rb'(\d+)\s*\(').search(b,i); return b,int(m[1]),m.end()
def labels(path):
    b,n,s=_list(path,'<i4'); return np.frombuffer(b,'<i4',n,s) if b'binary' in b[:600] else np.array(b[s:b.rindex(b')')].split(),dtype=np.int32)[:n]
def points(path):
    b,n,s=_list(path,'<f8'); 
    if b'binary' in b[:600]: return np.frombuffer(b,'<f8',3*n,s).reshape(n,3)
    return np.array(b[s:b.rindex(b')')].replace(b'(',b' ').replace(b')',b' ').split(),dtype=float)[:3*n].reshape(n,3)
def faces(path):
    b,n,s=_list(path,'<i4')
    if b'faceCompactList' in b[:600] and b'binary' in b[:600]:
        off=np.frombuffer(b,'<i4',n,s); m=re.compile(rb'\)\s*(\d+)\s*\(').match(b,s+4*n); k=int(m[1])
        return off,np.frombuffer(b,'<i4',k,m.end())
    t=np.array(b[s:b.rindex(b')')].replace(b'(',b' ').replace(b')',b' ').split(),dtype=np.int64)
    off=[0];val=[];i=0
    for _ in range(n): k=t[i]; val.append(t[i+1:i+1+k]); off.append(off[-1]+k); i+=k+1
    return np.array(off),np.concatenate(val)
class Octree:
    def __init__(s,case,origin,base,box,lo=3,hi=4):
        m=case+'/constant/polyMesh/'; P=points(m+'points'); off,v=faces(m+'faces'); own=labels(m+'owner'); nei=labels(m+'neighbour'); lev=labels(m+'cellLevel')
        n=len(lev); fc=np.stack([np.add.reduceat(P[v,k],off[:-1]) for k in range(3)],1)/np.diff(off)[:,None]
        c=np.zeros((n,3));w=np.zeros(n)
        for ids in (own,nei):
            for k in range(3): c[:,k]+=np.bincount(ids,fc[:len(ids),k],n)
            w+=np.bincount(ids,minlength=n)
        c/=w[:,None]; s.box=np.array(box,float); s.o=np.array(origin); s.h={l:np.broadcast_to(np.asarray(base,float),(3,))/2**l for l in (lo,hi)}; s.lo,s.hi=lo,hi
        h=s.h[lo]; a=np.round((s.box[::2]-s.o)/h).astype(int); e=np.round((s.box[1::2]-s.o)/h).astype(int); s.n=e-a; s.a=a
        def idx(sel,l):
            f=2**(l-lo); i=np.floor((c[sel]-s.o)/s.h[l]).astype(int)-a*f; d=s.n*f; ok=((i>=0)&(i<d)).all(1)
            return np.flatnonzero(sel)[ok],np.ravel_multi_index(i[ok].T,d)
        s.c0,s.i0=idx(lev<=lo,lo); s.c1,s.i1=idx(lev>=hi,hi)
        f=2**(hi-lo); q=np.unravel_index(s.i1,s.n*f); s.i10=np.ravel_multi_index([x//f for x in q],s.n)
        s.cnt=np.bincount(s.i10,minlength=s.n.prod()).astype(np.float32); s.cnt1=np.maximum(np.bincount(s.i1,minlength=(s.n*f).prod()),1).astype(np.float32); s.f=f
        # smooth blend: 1 where fine cells exist
        g=np.zeros(s.n.prod(),np.float32); g[s.i10]=1; s.fine=zoom(g.reshape(s.n),f,order=0,grid_mode=True,mode='nearest').astype(bool)
    def __call__(s,v,fill=0):
        g=np.full(s.n.prod(),fill,np.float32); g[s.i0]=v[s.c0]
        t=np.bincount(s.i10,v[s.c1],len(g)); k=s.cnt>0; g[k]=t[k]/s.cnt[k]
        up=zoom(g.reshape(s.n),s.f,order=1,grid_mode=True,mode='nearest')
        t=np.bincount(s.i1,v[s.c1],up.size).astype(np.float32)/s.cnt1; has=np.zeros(up.size,bool); has[s.i1]=True; has=has.reshape(up.shape)
        up[has]=t.reshape(up.shape)[has]
        if not hasattr(s,'solid'):   # voxels without a cell are the body, except stray single ones
            l,n=label(s.fine&~has); k=np.bincount(l.ravel()); k[0]=0; s.solid=(k>200)[l]
        up[s.solid]=fill
        return up
    @property
    def origin(s): return s.o+s.a*s.h[s.lo]+s.h[s.hi]/2
    def wall(s,a,b):
        """0 closer to the body than a fine cells, 1 beyond b: hides the grid-scale noise on the skin."""
        if not hasattr(s,'d'):
            one=np.ones(max(s.c0.max(initial=0),s.c1.max(initial=0))+1,np.float32); s.d=gaussian_filter(distance_transform_edt(s(one)>.5).astype(np.float32),.7)
        return np.clip((s.d-a)/(b-a),0,1)

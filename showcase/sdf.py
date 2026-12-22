import numpy as np
from scipy.interpolate import PchipInterpolator as P
from skimage.measure import marching_cubes
import pyvista as pv
def grid(b,h):
    ax=[np.arange(b[2*i],b[2*i+1]+h,h,dtype=np.float32) for i in range(3)]
    return ax,np.meshgrid(*ax,indexing='ij',sparse=True)
def smin(a,b,k):
    h=np.clip(.5+.5*(b-a)/k,0,1); return b*(1-h)+a*h-k*h*(1-h)
def loft(X,Y,Z,xs,a,b,zc,n=2.3,yc=0,ends=True):
    x=X.ravel(); xc=np.clip(x,xs[0],xs[-1])
    s=(len(x),1,1)
    f=lambda v:(P(xs,v)(xc) if np.ndim(v) else np.full_like(xc,v)).reshape(s).astype(np.float32)
    A,B,C,N=f(a),f(b),f(zc),f(n)
    r=((np.abs((Y-yc)/A)**N+np.abs((Z-C)/B)**N)**(1/N)-1)*np.minimum(A,B)
    if ends: r=np.maximum(r,np.maximum(xs[0]-X,X-xs[-1]))
    return r
def poly(px,py,pts):
    """signed distance to polygon (negative inside)"""
    d=np.full(np.broadcast(px,py).shape,1e9,np.float32); ins=np.zeros(d.shape,bool)
    n=len(pts)
    for i in range(n):
        x0,y0=pts[i];x1,y1=pts[(i+1)%n]
        ex,ey=x1-x0,y1-y0
        t=np.clip(((px-x0)*ex+(py-y0)*ey)/(ex*ex+ey*ey),0,1)
        d=np.minimum(d,np.hypot(px-x0-t*ex,py-y0-t*ey))
        c=((y0>py)!=(y1>py))
        ins^= c&(px<(ex)*(py-y0)/(ey if ey else 1e-12)+x0)
    return np.where(ins,-d,d)
def plate(d2,off,tm,s):
    """thin wing: d2 planform distance, off = normal offset, tm half thickness, s edge taper length"""
    u=np.clip(1+d2/s,0,1); h=np.where(d2<0,tm*np.sqrt(np.maximum(1-u*u,0)),-d2)
    return np.abs(off)-h
def rbox(X,Y,Z,c,h,r):
    q=[np.abs(v-ci)-(hi-r) for v,ci,hi in zip((X,Y,Z),c,h)]
    o=np.sqrt(sum(np.maximum(v,0)**2 for v in q)); return o+np.minimum(np.maximum(np.maximum(q[0],q[1]),q[2]),0)-r
def mesh(f,ax,h,mirror=True,target=None):
    if mirror: # f given on y>=0 with y[0]=0
        f=np.concatenate([f[:,:0:-1],f],1); y0=-ax[1][-1]
    else: y0=ax[1][0]
    v,t,_,_=marching_cubes(f,0,spacing=(h,h,h)); v+= [ax[0][0],y0,ax[2][0]]
    m=pv.PolyData(v,np.c_[np.full(len(t),3),t].ravel()).clean()
    m=m.extract_largest() if hasattr(m,'extract_largest') else m
    m=m.smooth_taubin(n_iter=12,pass_band=.08)
    if target: m=m.triangulate().decimate(1-target/m.n_cells)
    return m.compute_normals(auto_orient_normals=True,split_vertices=False)

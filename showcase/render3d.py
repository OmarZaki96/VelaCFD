from scipy.ndimage import map_coordinates,gaussian_filter
import sys,os,numpy as np,pyvista as pv
from foam import times,load; from foamgrid import Octree
from matplotlib.colors import LinearSegmentedColormap
pv.OFF_SCREEN=True
SPEED=LinearSegmentedColormap.from_list('speed',['#1b2a8a','#2d7dff','#37d5e8','#5fe0a0','#ffd84d','#ff8a2e','#ff3b2e'])
CASES={'jet':dict(origin=(-1.6,-1.6,-1.6),box=(-.1,1.5,-.42,.42,-.28,.42),geo='geo/jetR.vtp',q=22,clim=(0,2.0),
        cam=lambda s:((-.42+.10*s,-1.05+.10*s,.72),(.70,.0,-.0),(0,0,1)),color='#aeb6be',ground=None),
       'car':dict(origin=(-1.6,-1.6,.006),box=(-.08,1.5,-.24,.24,.006,.30),geo='geo/car.vtp',q=30,clim=(0,1.6),
        cam=lambda s:((-.86+.16*s,-1.34+.10*s,.72),(.60,-.03,.05),(0,0,1)),color='#c7ccd1',ground=.004)}
def drop(m,n):
    c=m.connectivity(); r=c.point_data['RegionId']; k=np.bincount(r)[r]>=n
    f=c.faces.reshape(-1,4); return pv.PolyData(c.points,f[k[f[:,1]]].ravel()).clean()
def scene(cfg,size):
    p=pv.Plotter(window_size=size,lighting='none',off_screen=True); p.set_background('black')
    for pos,i,c in (((-3,-2,4),.95,'#ffffff'),((2,4,2.5),.55,'#9fc4ff'),((4,-1,.6),.35,'#ffd2a8')):
        p.add_light(pv.Light(position=pos,focal_point=(.5,0,0),intensity=i,color=c,light_type='scene light'))
    g=pv.read(cfg['geo']); p.add_mesh(g,color=cfg['color'],smooth_shading=True,split_sharp_edges=True,feature_angle=40,specular=.5,specular_power=28,ambient=.10,diffuse=.75)
    if cfg['ground'] is not None:
        pl=pv.Plane(center=(.9,0,cfg['ground']),i_size=60,j_size=60,i_resolution=1,j_resolution=1); p.add_mesh(pl,color='#0c0e11',ambient=.2,diffuse=.5,specular=.1)
    return p
def main(name,case,out,only=None,q=None,size=(1920,1080),part=(0,1),base=None):
    base=base*3 if len(base)==1 else base
    cfg=CASES[name]; o=Octree(case,cfg['origin'],base,cfg['box']); T=times(case); T=[t for t in T if float(t)>0]
    todo=[only] if only else T; os.makedirs(out,exist_ok=True); p=scene(cfg,size); act=None
    p.enable_ssao(radius=.05,bias=.002,kernel_size=64); p.enable_anti_aliasing('ssaa')
    r=lambda n,both:np.clip(np.minimum(np.arange(n)[::-1],np.arange(n) if both else n)/8,0,1)
    n=o.n*o.f; fade=r(n[0],0)[:,None,None]*r(n[1],1)[None,:,None]*r(n[2],0)[None,None,:]   # close the vortices at the edge of the fine mesh
    for i,t in enumerate(todo):
        if i%part[1]!=part[0]: continue
        Q=gaussian_filter(o(load(case,t,'Q')),.8)*o.wall(1.2,2.6)*fade; s=o(load(case,t,'magU'))
        im=pv.ImageData(dimensions=Q.shape,spacing=tuple(o.h[o.hi]),origin=o.origin); im['Q']=Q.ravel('F'); pass
        iso=im.contour([q or cfg['q']],scalars='Q',method='flying_edges')
        if iso.n_points: iso=drop(iso,500)
        if iso.n_points: iso['s']=map_coordinates(s,((iso.points-o.origin)/o.h[o.hi]).T,order=1,mode='nearest')
        if act: p.remove_actor(act)
        act=p.add_mesh(iso,scalars='s',cmap=SPEED,clim=cfg['clim'],smooth_shading=True,specular=.25,specular_power=15,ambient=.22,diffuse=.8,show_scalar_bar=False) if iso.n_points else None
        a=T.index(t)/max(len(T)-1,1); pos,foc,up=cfg['cam'](a); p.camera_position=[pos,foc,up]; p.camera.view_angle=30
        p.screenshot(f'{out}/{T.index(t):04d}.png'); print(t,iso.n_points,flush=True)
if __name__=='__main__':
    import argparse; a=argparse.ArgumentParser(); a.add_argument('name');a.add_argument('case');a.add_argument('out');a.add_argument('--only');a.add_argument('--q',type=float);a.add_argument('--part',default='0/1');a.add_argument('--base',type=lambda v:[float(x) for x in v.split(',')],default=[.08]);a.add_argument('--size',default='1920x1080'); a=a.parse_args()
    main(a.name,a.case,a.out,a.only,a.q,tuple(map(int,a.size.split('x'))),tuple(map(int,a.part.split('/'))),a.base)

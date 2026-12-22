import sys,os,numpy as np,pyvista as pv,re
from PIL import Image
from matplotlib.colors import LinearSegmentedColormap as L
from scipy.ndimage import zoom,gaussian_filter,map_coordinates
from foam import field,times,load; import foamgrid as fg
pv.OFF_SCREEN=True
def cm(*c): 
    lut=(L.from_list('c',c)(np.linspace(0,1,1024))[:,:3]*255).astype(np.uint8); return lambda x:lut[(np.clip(x,0,1)*1023).astype(int)]
HEAT=cm('#123a8c','#2f9cf4','#0b0d12','#f2602b','#ffd27a'); FIRE=cm('#000000','#1a0d2e','#5a1a5c','#b8323f','#f57d15','#fcdd6f','#fffbe8'); RHO=cm('#050a1c','#0f2f86','#1583d8','#35c9c4','#f2c14e','#f0642a','#b3122e')
def save(im,out,k,W=1920,H=1080):
    im=np.asarray(im)[::-1]; bg=Image.new('RGB',(W,H)); i=Image.fromarray(im); s=min(W/i.width,H/i.height); i=i.resize((round(i.width*s),round(i.height*s)),Image.LANCZOS); bg.paste(i,((W-i.width)//2,(H-i.height)//2)); bg.save(f'{out}/{k:04d}.png',compress_level=1)
def step(c,t,out,k):
    r=load(c,t,'rho'); n=round((len(r)/2.52)**.5); g=np.full((n,3*n),np.nan); q=0
    for i0,i1,j0,j1 in ((0,3*n//5,0,n//5),(0,3*n//5,n//5,n),(3*n//5,3*n,n//5,n)):
        m=(i1-i0)*(j1-j0); g[j0:j1,i0:i1]=r[q:q+m].reshape(j1-j0,i1-i0); q+=m
    solid=np.isnan(g); f=g.copy(); a,b=n//5,3*n//5; f[:a,b:]=g[a:2*a,b:][::-1]; f[:a,b:b+a]=g[:a,b-a:b][:,::-1]
    f=np.where(np.isnan(f),1,f); f=np.maximum(gaussian_filter(zoom(f,4,order=3),3),.01); gy,gx=np.gradient(f,1/(4*n)); m=np.hypot(gx,gy)/f; v=1-np.exp(-(m/24)**1.8)
    im=RHO((np.clip(f,.2,7)/7)**.6).astype(np.float32)*.8+np.array([225,240,255])*(np.clip(v-.35,0,1)**1.2*.85)[...,None]; im=np.clip(im,0,255).astype(np.uint8); s=zoom(solid,4,order=0); im[s]=(34,39,45); save(im,out,k)
def plume(c,t,out,k):
    T=load(c,t,'T'); N=round((len(T)/4)**.5); T=T.reshape(N,4*N); 
    if not hasattr(plume,'j'):
        # graded column: cell heights from two mirrored geometric halves
        n=N//2; q=4**(1/(n-1)); h=q**np.arange(n); h*=.5/h.sum(); h=np.r_[h,h[::-1]]; yc=np.cumsum(h)-h/2; plume.j=np.interp((np.arange(960)+.5)/960,yc,np.arange(N))
    J,I=np.meshgrid(plume.j,(np.arange(3840)+.5)*N/960-.5,indexing='ij'); T=map_coordinates(T,(J,I),order=1,mode='nearest')
    save(HEAT(.5+np.sign(T)*np.abs(T*2)**.8*.5),out,k,1920,480)
def spray(c,t,out,k):
    T=field(f'{c}/{t}/T')
    if not hasattr(spray,'o'):
        m=c+'/constant/polyMesh/'; P=fg.points(m+'points'); off,v=fg.faces(m+'faces'); own=fg.labels(m+'owner'); nei=fg.labels(m+'neighbour'); fc=np.stack([np.add.reduceat(P[v,a],off[:-1]) for a in range(3)],1)/np.diff(off)[:,None]
        n=len(T); w=np.bincount(own,minlength=n)+np.bincount(nei,minlength=n); C=np.stack([(np.bincount(own,fc[:,a],n)+np.bincount(nei,fc[:len(nei),a],n))/w for a in range(3)],1)
        d=(.02/29,.001,.02/29); spray.o=np.ravel_multi_index(np.floor((C-[-.01,0,-.01])/d).astype(int).T,(29,100,29))
    g=np.zeros(29*100*29,np.float32); g[spray.o]=T; g=g.reshape(29,100,29)[:,::-1]   # x, axial from nozzle, z (first 62 mm shown)
    e=np.clip((g-900)/1700,0,1)**1.3; glow=zoom(1-np.exp(-e.sum(2)*.075),(384/29,19.2),order=1,grid_mode=True,mode='nearest'); glow=gaussian_filter(glow,5)
    im=FIRE(glow).astype(np.float32)
    try:
        b=open(f'{c}/{t}/lagrangian/sprayCloud/positions','rb').read(); m=re.compile(rb'\n(\d+)\s*\(').search(b,b.index(b'// * *')); n=int(m[1])
    except (FileNotFoundError,AttributeError): n=0
    if n:
        raw=np.frombuffer(b,np.uint8,n*POS,m.end()).reshape(n,POS); p=raw[:,POFF:POFF+24].copy().view('<f8'); D=field2(f'{c}/{t}/lagrangian/sprayCloud/d',n)
        lay=np.zeros((384,1920),np.float32); x=((p[:,0]+.01)/.02*384); y=((.1-p[:,1])/.1*1920); ok=(x>1)&(x<383)&(y>1)&(y<1919)
        np.add.at(lay,(x[ok].astype(int),y[ok].astype(int)),np.clip(D[ok]/4e-5,.15,2)); lay=gaussian_filter(lay,.9)*5+gaussian_filter(lay,3)*6
        a=np.clip(lay,0,1)[...,None]*.85; im=im*(1-a)+np.array([150,215,255])*a
    save(np.clip(im[:,:1200],0,255).astype(np.uint8),out,k,1920,614)
def field2(p,n):
    b=open(p,'rb').read(); m=re.compile(rb'\n(\d+)\s*\(').search(b,b.index(b'// * *')); return np.frombuffer(b,'<f8',int(m[1]),m.end())
POS,POFF=31,2
def mix(c,t,out,k):
    if not hasattr(mix,'f'):
        m=c+'/constant/polyMesh/'; off,v=fg.faces(m+'faces'); own=fg.labels(m+'owner'); s,n=155040,76800
        mix.f=np.c_[np.full(n,4),v[off[s]:off[s+n]].reshape(n,4)].ravel(); mix.c=own[s:s+n]; w=v[off[152160]:off[152160+1920]].reshape(-1,4); mix.w=w
        p=pv.Plotter(window_size=(1920,1080),off_screen=True); p.set_background('black'); p.camera_position=[(0,0,1),(0,0,0),(0,1,0)]; p.camera.parallel_projection=True; p.camera.parallel_scale=.1035; p.enable_anti_aliasing('ssaa'); mix.p=p; mix.a=None
    P=fg.points(f'{c}/{t}/polyMesh/points') if os.path.exists(f'{c}/{t}/polyMesh/points') else fg.points(f'{c}/constant/polyMesh/points')
    g=pv.PolyData(P,mix.f); U=field(f'{c}/{t}/U'); g['U']=(U if U.ndim==2 else np.zeros((len(mix.c),3)))[mix.c]; g=g.cell_data_to_point_data(); g['s']=g.compute_derivative('U',vorticity=True,gradient=False)['vorticity'][:,2]; g['s']=np.sign(g['s'])*np.abs(g['s']/40)**.6; q=P[mix.w]; zt=P[:,2].max()
    e=[]; 
    for f in q: 
        u=[x for x in f if x[2]>zt-1e-9]; e.append(u)
    e=np.array(e).reshape(-1,3); L_=pv.PolyData(e+[0,0,.001],lines=np.c_[np.full(len(e)//2,2),np.arange(len(e)).reshape(-1,2)].ravel())
    p=mix.p
    if mix.a: [p.remove_actor(x) for x in mix.a]
    mix.a=[p.add_mesh(g,scalars='s',cmap=L.from_list('d',['#bfe9ff','#2f9cf4','#123a8c','#0a0d14','#8f2a14','#f2602b','#ffe0a0']),clim=(-1,1),lighting=False,show_scalar_bar=False),p.add_mesh(L_,color='#d9dde1',line_width=6)]
    p.screenshot(f'{out}/{k:04d}.png')
def dam(c,t,out,k):
    h=H; N=tuple(round(v/h) for v in (1.6,.5,.7))
    if not hasattr(dam,'i'):
        m=c+'/constant/polyMesh/'; P=fg.points(m+'points'); off,v=fg.faces(m+'faces'); own=fg.labels(m+'owner'); nei=fg.labels(m+'neighbour'); fc=np.stack([np.add.reduceat(P[v,a],off[:-1]) for a in range(3)],1)/np.diff(off)[:,None]; n=own.max()+1
        w=np.bincount(own,minlength=n)+np.bincount(nei,minlength=n); C=np.stack([(np.bincount(own,fc[:,a],n)+np.bincount(nei,fc[:len(nei),a],n))/w for a in range(3)],1); dam.i=np.ravel_multi_index(np.floor(C/h).astype(int).T,N)
        p=pv.Plotter(window_size=(1920,1080),off_screen=True,lighting='none'); p.set_background('black')
        for pos,i,col in (((1,-3,3),.8,'#ffffff'),((-2,1,2),.5,'#8fc8ff'),((4,3,1.5),.5,'#ffd9b0')): p.add_light(pv.Light(position=pos,focal_point=(.8,.25,.1),intensity=i,color=col,light_type='scene light'))
        p.add_mesh(pv.Box((-.01,1.61,-.01,.51,-.02,-.001)),color='#1b2026',ambient=.25,diffuse=.6); p.add_mesh(pv.Box((.95,1.05,.175,.325,0,.2)),color='#d9dde1',ambient=.15,diffuse=.8,specular=.3)
        p.add_mesh(pv.Box((0,1.6,0,.5,0,.7)).extract_feature_edges(30),color='#3a434c',line_width=2)
        p.enable_ssao(radius=.08,bias=.004,kernel_size=64); p.enable_anti_aliasing('ssaa'); dam.p=p; dam.a=None
    def gr(v,fill=0):
        g=np.full(np.prod(N),fill,np.float32); g[dam.i]=v; return g.reshape(N)
    a=gr(load(c,t,'alpha.water')); s=gr(load(c,t,'magU'))
    a=np.pad(zoom(a,2,order=1,grid_mode=True,mode='nearest'),1); a=gaussian_filter(a,.8); im=pv.ImageData(dimensions=a.shape,spacing=(h/2,)*3,origin=(-h/4,)*3); im['a']=a.ravel('F'); iso=im.contour([.5],scalars='a',method='flying_edges')
    iso['s']=map_coordinates(gaussian_filter(s,.7),(iso.points/h-.5).T,order=1,mode='nearest'); p=dam.p
    if dam.a: p.remove_actor(dam.a)
    dam.a=p.add_mesh(iso,scalars='s',cmap=L.from_list('w',['#08306b','#0f5fc0','#2f9cf4','#7fe0f5','#f4fbff']),clim=(0,3.0),smooth_shading=True,specular=.7,specular_power=40,ambient=.18,diffuse=.75,show_scalar_bar=False)
    x=float(t)/1.6; p.camera_position=[(2.35-.25*x,-1.55+.05*x,1.05),(.80,.25,.20),(0,0,1)]; p.camera.view_angle=30; p.screenshot(f'{out}/{k:04d}.png')
H=float(os.environ.get('DAM_H','.0125'))
if __name__=='__main__':
    n,out=sys.argv[1:3]; only=sys.argv[3] if len(sys.argv)>3 else None; a,b=map(int,(sys.argv[4] if len(sys.argv)>4 else '0/1').split('/')); os.makedirs(out,exist_ok=True); c=os.environ.get('CASES','cases')+'/'+n; T=times(c)
    if n in ('step','plume'): T=[t for t in T if float(t)>0]   # skip the initial state
    for k,t in enumerate(T):
        if (only and only!='all' and t!=only) or k%b!=a or (only=='all' and os.path.exists(f'{out}/{k:04d}.png')): continue
        globals()[n](c,t,out,k)

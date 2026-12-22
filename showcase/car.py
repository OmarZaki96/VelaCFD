# open-wheel race car, nose at x=0, ground z=0, length ~1 (scaled)
from sdf import *
h=.0022
ax,(X,Y,Z)=grid((-.03,1.06,0,.21,.004,.24),h)
b=lambda a:a.astype(np.float32)
# survival cell and nose
f=loft(X,Y,Z,[.03,.10,.2,.33,.45,.55],[.012,.017,.026,.040,.052,.05],[.010,.015,.024,.036,.044,.045],[.052,.060,.074,.082,.083,.083],n=3)
# engine cover with airbox, tapering back
e=loft(X,Y,Z,[.47,.50,.58,.70,.82,.95],[.018,.022,.030,.030,.020,.010],[.055,.058,.052,.042,.030,.018],[.120,.120,.108,.090,.076,.066],n=2.4)
f=smin(f,e,.02)
ib=loft(X,Y,Z,[.45,.51],[.0115,.0115],[.011,.011],[.156,.156],n=2.4); f=np.maximum(f,-ib)
# sidepods
s=loft(X,Y,Z,[.44,.48,.56,.68,.80,.88],[.040,.044,.042,.034,.022,.008],[.030,.034,.034,.026,.018,.008],[.072,.070,.066,.056,.046,.038],n=3.4,yc=.080)
s=np.maximum(s,-loft(X,Y,Z,[.42,.485],[.030,.030],[.020,.020],[.080,.080],n=3.4,yc=.080))
f=smin(f,s,.016)
# cockpit opening + helmet + halo
co=rbox(X,Y,Z,(.405,0,.135),(.058,.028,.030),.02); f=np.maximum(f,-co)
f=np.minimum(f,np.sqrt((X-.43)**2+Y**2+(Z-.127)**2)-.024)
def cap(p,q,r):
    p=np.array(p);d=np.array(q)-p; t=np.clip(((X-p[0])*d[0]+(Y-p[1])*d[1]+(Z-p[2])*d[2])/d.dot(d),0,1)
    return np.sqrt((X-p[0]-t*d[0])**2+(Y-p[1]-t*d[1])**2+(Z-p[2]-t*d[2])**2)-r
ang=np.linspace(0,np.pi/2,7); hp=[(.40-.055*np.cos(a),.040*np.sin(a),.150) for a in ang]+[(.48,.042,.135)]
for p,q in zip(hp,hp[1:]): f=np.minimum(f,cap(p,q,.0055))
f=np.minimum(f,cap((.345,0,.150),(.315,0,.112),.005))
# floor and diffuser
d=poly(X[:,:,0:1],Y[:,:,0:1],[(.36,0),(.42,.12),(.84,.12),(.90,.07),(.95,.07),(.95,0),(.90,-.05),(.36,-.05)])
zf=.022+np.where(X>.83,(X-.83)*.30,0)
f=smin(f,plate(d,Z-zf,.0048,.004),.006)
# front wing: 3 elements, endplate
def elem(x0,x1,z0,z1,y0,y1,t=.0044):
    a=np.arctan2(z1-z0,x1-x0); xc=(X-x0)*np.cos(a)+(Z-z0)*np.sin(a); zc=-(X-x0)*np.sin(a)+(Z-z0)*np.cos(a); L=np.hypot(x1-x0,z1-z0)
    u=np.clip(xc/L,0,1); th=t*(.45+2.2*np.sqrt(u)*(1-u)); q=np.abs(zc+.10*L*4*u*(1-u)*1.)-th
    return np.maximum(np.maximum(q,np.maximum(-xc,xc-L)),np.maximum(y0-Y,Y-y1))
for x0,x1,z0,z1 in ((.0,.045,.026,.030),(.048,.080,.036,.048),(.082,.108,.054,.072)):
    f=np.minimum(f,elem(x0,x1,z0,z1,0 if x0<.01 else .022,.186))
f=np.minimum(f,rbox(X,Y,Z,(.056,.187,.045),(.060,.0042,.032),.003))
f=np.minimum(f,rbox(X,Y,Z,(.05,.014,.042),(.03,.0042,.016),.003))
# rear wing
for x0,x1,z0,z1 in ((.900,.955,.172,.180),(.952,.990,.187,.214)): f=np.minimum(f,elem(x0,x1,z0,z1,0,.105,.005))
f=np.minimum(f,rbox(X,Y,Z,(.945,.106,.150),(.055,.0042,.070),.003))
f=np.minimum(f,rbox(X,Y,Z,(.925,.106,.075),(.020,.0042,.03),.003))
f=np.minimum(f,elem(.915,.95,.092,.102,0,.105))
f=np.minimum(f,rbox(X,Y,Z,(.93,0,.12),(.016,.0045,.06),.003))
body=f
# wheels
def wheel(x,y,r,w):
    rr=np.sqrt((X-x)**2+(Z-r-.001)**2)
    q0=rr-(r-.012); q1=np.abs(Y-y)-(w-.012)
    t=np.hypot(np.maximum(q0,0),np.maximum(q1,0))+np.minimum(np.maximum(q0,q1),0)-.012
    dish=np.maximum(np.abs(rr)-.040,(y+w-.010)-Y); return np.maximum(t,-dish)
w=np.minimum(wheel(.205,.162,.066,.030),wheel(.835,.155,.066,.040))
for p,q in (((.20,.03,.085),(.205,.14,.082)),((.24,.03,.085),(.205,.14,.082)),((.19,.03,.060),(.205,.14,.052)),((.25,.035,.060),(.205,.14,.052)),
            ((.80,.02,.080),(.835,.13,.085)),((.88,.015,.080),(.835,.13,.085)),((.78,.02,.050),(.835,.13,.050)),((.88,.015,.050),(.835,.13,.050))):
    body=np.minimum(body,cap(p,q,.0045))
for n,q,t in (('car',np.minimum(body,w),260000),('carbody',body,200000),('wheels',w,60000)):
    m=mesh(b(q),ax,h,target=t) if n!='wheels' else None
    if m is None:
        import sdf
        parts=[]
        for wh in (wheel(.205,.162,.066,.030),wheel(.835,.155,.066,.040)):
            for sgn in (1,-1):
                k=ax[1]>.09; a2=[ax[0],ax[1][k],ax[2]]
                p=mesh(b(np.broadcast_to(wh,q.shape)[:,k]),a2,h,mirror=False,target=20000)
                if sgn<0: p=p.scale((1,-1,1),inplace=False).flip_faces()
                parts.append(p)
        for j,p in enumerate(parts): p.save(f'wheel{j}.stl')
        m=parts[0].merge(parts[1:])
    m.save(n+'.stl'); m.save(n+'.vtp'); print(n,m.n_cells,m.bounds)

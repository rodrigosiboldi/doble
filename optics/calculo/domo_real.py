"""El polarizador va en la cara de AFUERA del domo; el plastico queda hacia el ojo. Reajusta caras libres y verifica nitidez con el domo refractando."""
import sys,json,numpy as np; sys.path.insert(0,'calculo'); import ocular3 as o
from scipy.optimize import least_squares
L=o.abre(json.load(open('calculo/ocular3.json'))[0]['x']); z1=L['rel'];z2=z1+L['gap'];z3=z2+L['esp'];n=1.4935
r=np.linspace(0,24.5,50); rd=np.linspace(0,16.6,30); G=np.array([0,7,14,21,28,35,41.]); s_=lambda b,q:(b[0]+q[0]/1e3,b[1]+q[1],b[2]+q[2]*1e-6,b[3]+q[3]*1e-9,b[4]+q[4]*1e-12)
D0=np.concatenate([np.tile(np.array([np.tan(np.radians(a)),0,1.])/np.hypot(1,np.tan(np.radians(a))),(3,1)) for a in G]); P0=np.tile([[-1.5,0,0],[0,0,0],[1.5,0,0.]],(len(G),1))
def mundo(q):
    P,D=P0,D0
    for z0,s,mu in ((z1-q[5],s_(L['rp'],q[:5]),1/n),(z1,L['rp'],n),(z2,L['es'],1/n),(z2+q[11],s_(L['es'],q[6:11]),n)): P,N=o.corta(P,D,z0,s); D=o.rfr(D,N,mu)
    a=np.degrees(np.arctan2(D[:,0],D[:,2])).reshape(-1,3); return a[:,1]-G,np.radians(a[:,2]-a[:,0])/3e-3
def esp(q):
    s2,s4=s_(L['rp'],q[:5]),s_(L['es'],q[6:11]); return q[5]-o.asf(rd**2,L['rp'])+o.asf(rd**2,s2),q[11]-o.asf(r**2,s4)+o.asf(r**2,L['es']),(z2+q[11]-o.asf(r**2,s4))-(z3-o.asf(r**2,L['la']))
X,Y=o.malla(7,3.5)
def imagen(q,a,dz=0.,c=None,oj=0.):
    d=np.array([np.sin(np.radians(a)),0,np.cos(np.radians(a))]); D=np.tile(d,(len(X),1)); P=np.stack([X+oj,Y,0*X],1); m=n
    P,N=o.corta(P,D,z1-q[5],s_(L['rp'],q[:5])); D=o.rfr(D,N,1/m); P,N=o.corta(P,D,z1,L['rp']); D=o.rfr(D,N,m); P,N=o.corta(P,D,z2,L['es']); D=o.ref(D,N); P,N=o.corta(P,D,z1,L['rp']); D=o.ref(D,N); P,N=o.corta(P,D,z2,L['es']); D=o.rfr(D,N,1/m); P,_=o.corta(P,D,z3+dz,L['la']); return P[:,:2]
def f(q):
    d,p=mundo(q); td,t,tl=esp(q); e=[]
    for a,w in ((0,1),(15,1),(28,.8),(38,.6)): c=imagen(q,a,q[12]); e.append(w*12*(c-c.mean(0)).ravel())
    return np.concatenate([4*d,14*p,40*np.maximum(0,.8-td),4*np.maximum(0,td-1.6),40*np.maximum(0,.45-tl),.22*t,.01*q[:12],*e])
B=min((least_squares(f,np.r_[np.zeros(5),.9,np.zeros(5),t,0.],max_nfev=150) for t in (1.7,2.2)),key=lambda s:s.cost); q=B.x; d,p=mundo(q); td,t,tl=esp(q); w=lambda t,r:float(np.trapezoid(2*np.pi*r*t,r))/1e3*1.19
print('mundo: desvio max',round(float(abs(d).max()),2),'g, dioptrias',np.round(p,2)); print('domo',np.round([td.min(),td.max()],2),'cascara',np.round([t.min(),t.max()],2),'gramos',round(w(td,rd),2),round(w(t,r),2),'corrimiento lamina mm',round(q[12],2))
for a in (0,10,20,30,40,44):
    g=abs(imagen(q,a+.2,q[12])[:,0].mean()-imagen(q,a,q[12])[:,0].mean())/.2; print(a,[round(float(np.sqrt(((c-c.mean(0))**2).sum(1).mean())/g*60),2) for c in (imagen(q,a,q[12],oj=j) for j in (0,3,-3))],end=' | ')
json.dump(dict(q=list(q),domo=w(td,rd),cascara=w(t,r),diop=float(abs(p).max()),desvio=float(abs(d).max())),open('calculo/domo_real.json','w'))

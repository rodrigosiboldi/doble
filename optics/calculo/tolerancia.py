"""Fabricacion: cada lente corrida e inclinada al azar; el panel se puede acomodar al armar (foco y dos inclinaciones). Y nitidez final por zona."""
import sys,json,numpy as np; sys.path.insert(0,'calculo'); import lentepro as l, disenar as d
from concurrent.futures import ProcessPoolExecutor
q=np.array(json.load(open('calculo/disenos.json'))[0][1]); p={k:v[0] for k,v in d.desarma(q[None]).items()}
def S(s,x,y,g=False):
    r2=x*x+y*y; z,h,_=d.sag(r2,*(p[n][s] for n in 'ckabd')); gx,gy=2*h*x,2*h*y
    if s==7: a,b,c=d.libre(x[None],y[None],p['lib'][None]); z=z+a[0]; gx=gx+b[0]; gy=gy+c[0]
    return z,gx,gy
def tr(X,D,ic,pert=None,dT=0.):
    P=np.array(d.gira(X.T,*p['eje'])); V=np.array(d.gira(D.T,*p['eje'])); z0=0
    for s in range(8):
        e=s//2; de=pert[e] if pert is not None else np.zeros(5); z0+=p['t'][s]+(de[4] if s%2 else 0); t=(z0-P[2])/V[2]
        for _ in range(7):
            x,y=P[0]+t*V[0],P[1]+t*V[1]; z,gx,gy=S(s,x-de[0],y-de[1]); z=z+de[2]*x+de[3]*y; gx=gx+de[2]; gy=gy+de[3]; t=t-(P[2]+t*V[2]-z0-z)/(V[2]-gx*V[0]-gy*V[1])
        P=P+t*V; N=np.stack([-gx,-gy,np.ones_like(gx)]); N=N/np.linalg.norm(N,axis=0); nn=d.IDX[ic,e]-1.1e-4*dT; m=1/nn if s%2==0 else nn; c=(N*V).sum(0); V=m*V+(np.sqrt(np.maximum(1-m*m*(1-c*c),0))-m*c)*N
    return P,V,z0+2.6
F,W=l.campos(); NF,PU=l.NF,l.NPU
def panel(P,V,z0,a): ta,tb=np.tan(p['pan'])+a[1:]; t=(z0+a[0]+ta*P[0]+tb*P[1]-P[2])/(V[2]-ta*V[0]-tb*V[1]); return P[:2]+t*V[:2]
def mancha(A): A=A.reshape(2,NF,PU); return 1e3*(A-A.mean(2,keepdims=True))
def acomoda(P,V,z0):
    a=np.zeros(3); f=lambda a:mancha(panel(P,V,z0,a)).ravel()
    for _ in range(3): r=f(a); J=np.stack([(f(a+h*np.eye(3)[i])-r)/h for i,h in enumerate((1e-4,1e-5,1e-5))],1); a=a-np.linalg.lstsq(J,r,rcond=None)[0]
    m=f(a).reshape(2,NF,PU); return np.sqrt((m**2).sum(0).mean(1)),a
def uno(z): s,um,mr=z; g=np.random.default_rng(s); k=g.uniform(-1,1,(4,5))*np.array([um,um,mr,mr,um])*1e-3; return acomoda(*tr(l.X0,l.D0,0,k))[0]
if __name__=='__main__':
    m,_=acomoda(*tr(l.X0,l.D0,0)); print('nominal mediana %.1f peor %.1f'%(np.median(m),m.max()))
    with ProcessPoolExecutor(6) as ex:
        for um,mr in ((2,.5),(5,1),(10,2)):
            R=np.array(list(ex.map(uno,[(s,um,mr) for s in range(60)],chunksize=5))); md=np.median(R,1); pe=np.percentile(R,90,axis=1); print(f'+-{um} um y {mr} mrad: mancha tipica {np.median(md):.1f} um, borde {np.median(pe):.1f}; en el 80 % de los armados no pasa de {np.percentile(md,80):.1f} y {np.percentile(pe,80):.1f}')
    for dT in (-20,20):
        P=tr(l.X0,l.D0,0,None,dT); m,a=acomoda(*P); m0=np.sqrt((mancha(panel(*P,np.zeros(3)))**2).sum(0).mean(1)); print('temperatura',dT,'sin reenfocar %.1f, reenfocando %.1f (mover panel %.0f um)'%(np.median(m0),np.median(m),1e3*a[0]))
    # nitidez: puntos del panel por grado y mancha
    def c(t,a): f=l.lam(t,a)[None]; D,_=l.apunta(f,l.E[None]); ax,u,v=l.EJE; return panel(*tr(np.zeros((1,3)),-D@np.stack([u,v,-ax]).T,0),np.zeros(3))[:,0]
    T=[]; m,_=acomoda(*tr(l.X0,l.D0,0))
    for (t,a),s in zip(W,m):
        if t==0: continue
        h=.25; x0=c(t,a); g1=np.linalg.norm(c(t+h,a)-x0)/h; g2=np.linalg.norm(c(t,a+np.radians(h)/np.sin(np.radians(t)))-x0)/h; px=np.array([g1,g2])/3e-3
        dif=.42*.53*np.interp(t,[0,43],[4.3,4.7]); ef=np.array([g1,g2])*1e3/np.hypot(3.0,2.2*np.hypot(s,dif)*1.0); T.append((t,px.min(),np.sqrt(px.prod()),np.sqrt(ef.prod())))
    T=np.array(T); [print('vista',int(k),'puntos/grado min %.0f medio %.0f, con desenfoque %.0f'%tuple(T[T[:,0]==k][:,1:].mean(0))) for k in np.unique(T[:,0])]

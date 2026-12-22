"""Donde va el proyector, cuanto detalle llega a cada zona de la vista y si su reflejo directo cae en el ojo."""
import sys,json,itertools,numpy as np; sys.path.insert(0,'calculo'); import ocular3 as o
x=json.load(open('calculo/ocular3.json'))[0]['x']; L=o.abre(x); z1=L['rel']; z2=z1+L['gap']; z3=z2+L['esp']
# mapa vista->lamina
th=np.arange(0,44.1,2.); rr=np.array([np.hypot(*o.traza(L,t,m=3)[0][:,:2].mean(0)) for t in th]); C=np.polyfit(th,rr,7); rad=lambda t:np.polyval(C,t)
az=np.radians(np.arange(0,360,10)); V=[(t,a) for t in np.arange(2,43,4) for a in az]
def film(t,a):
    r=rad(t); return np.array([r*np.cos(a),r*np.sin(a),z3-o.asf(np.array([r*r]),L['la'])[0]])
P0=np.array([film(t,a) for t,a in V]); d=.25
Pt=np.array([film(t+d,a) for t,a in V])-P0; Pa=np.array([film(t,a+np.radians(d)/np.sin(np.radians(t))) for t,a in V])-P0   # 0,25 grados de vista
def normal(P):
    r2=(P[:,:2]**2).sum(1); g=(o.asf(r2+.01,L['la'])-o.asf(np.maximum(r2-.01,0),L['la']))/.02; N=np.stack([2*g*P[:,0],2*g*P[:,1],np.ones(len(P))],1); return N/np.linalg.norm(N,axis=1)[:,None]
NN=normal(P0); vert=np.array([abs(np.degrees(np.arctan(np.tan(np.radians(t))*np.sin(a))))<=36 for t,a in V])   # recorte vertical 72
def domo(E):
    """fraccion de rayos que cruza el domo del polarizador"""
    n=np.zeros(len(P0),bool)
    for s in np.linspace(.02,.98,40):
        Q=E+(P0-E)*s; r2=(Q[:,:2]**2).sum(1); n|=(r2<16.5**2)&(Q[:,2]<z1-o.asf(np.minimum(r2,16.5**2),L['rp']))
    return n
def uno(E,sel,panel):
    """camara estenopeica apuntada al centro de su zona; devuelve puntos por grado en cada direccion"""
    D=P0-E; ax=D[sel]/np.linalg.norm(D[sel],axis=1)[:,None]; ax=ax.mean(0); ax/=np.linalg.norm(ax); best=None
    u0=np.cross(ax,[0,0,1]); u0/=np.linalg.norm(u0); v0=np.cross(ax,u0)
    for g in np.radians(np.arange(0,180,15)):
        u=np.cos(g)*u0+np.sin(g)*v0; v=np.cross(ax,u); f=lambda Q:np.stack([(Q@u)/(Q@ax),(Q@v)/(Q@ax)],1)
        A=f(D); lo,hi=A[sel].min(0),A[sel].max(0); esc=min(panel[0]/(hi-lo)[0],panel[1]/(hi-lo)[1])
        a=np.linalg.norm(f(D+Pt)-A,axis=1)/d*esc; b=np.linalg.norm(f(D+Pa)-A,axis=1)/d*esc; m=np.minimum(a,b)
        q=np.percentile(m[sel],15)
        if best is None or q>best[0]: best=(q,a,b,np.degrees(2*np.arctan((hi-lo).max()/2)))
    inc=np.degrees(np.arccos(np.clip((D*NN).sum(1)/np.linalg.norm(D,axis=1),-1,1))); return best,inc
def ev(Es,panel):
    I=[]
    for E in Es: D=P0-E; I.append((D*NN).sum(1)/np.linalg.norm(D,axis=1))
    k=np.argmax(I,0); a=np.zeros(len(P0)); b=a.copy(); inc=a.copy(); cam=[]
    for i,E in enumerate(Es):
        s=(k==i)&vert
        if s.sum()<8: return None
        B,ic=uno(E,s,panel); a[k==i]=B[1][k==i]; b[k==i]=B[2][k==i]; inc[k==i]=ic[k==i]; cam.append(round(float(B[3])))
    t=np.array([v[0] for v in V]); m=np.minimum(a,b)[vert]; ce=np.sqrt(a*b)[(t<16)&vert]
    return dict(centro=round(float(ce.mean()),1),peor=round(float(np.percentile(m,5)),1),mediana=round(float(np.median(m)),1),inc_max=round(float(inc[vert].max())),apertura=cam,cruza_domo=round(float(np.mean([domo(E)[(k==i)&vert].mean() for i,E in enumerate(Es)])),2))
def pos(r,ang,z): return np.array([r*np.cos(np.radians(ang)),r*np.sin(np.radians(ang)),z])
if __name__=='__main__':
    print('lamina radio max',round(float(rad(43)),1))
    for n,panel in (('800x800',(800,800)),('1920x1080',(1920,1080)),('2560x1440',(2560,1440))):
        R=[]
        for r,z in itertools.product((26,),(6,10,14)):
            q=ev([pos(r,0,z)],panel); R.append((q['mediana'],'1 en sien',r,z,q))
            for a,b in ((0,180),(35,145),(90,-90),(50,130),(0,120)):
                q=ev([pos(r,a,z),pos(r,b,z)],panel)
                if q: R.append((q['mediana'],f'2 en {a},{b}',r,z,q))
        R.sort(key=lambda s:-s[0]); print('\n',n); [print(s[1:]) for s in [w for w in R if w[1][0]=='1'][:1]+[w for w in R if w[1][0]=='2'][:4]]

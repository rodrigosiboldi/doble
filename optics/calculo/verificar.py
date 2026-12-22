"""Comprobacion aparte: trazador propio sin topes ni recortes, 180 rayos por punto, y revision de que las piezas existan."""
import sys,json,numpy as np; sys.path.insert(0,'calculo'); import lentepro as l, disenar as d
q=np.array(json.load(open('calculo/disenos.json'))[int(sys.argv[1]) if len(sys.argv)>1 else 0][1]); p={k:v[0] for k,v in d.desarma(q[None]).items()}
def S(s,x,y):
    r2=x*x+y*y; c,k,a,b,dd=(p[n][s] for n in 'ckabd'); z=c*r2/(1+np.sqrt(1-(1+k)*c*c*r2))+a*r2**2+b*r2**3+dd*r2**4
    if s==7: f=p['lib']; z=z+f[0]*x*x+f[1]*y*y+f[2]*x*y+f[3]*x**3+f[4]*x*x*y+f[5]*x*y*y+f[6]*y**3+f[7]*x**4+f[8]*x**3*y+f[9]*x*x*y*y+f[10]*x*y**3+f[11]*y**4
    return z
def tr(X,D,ic):
    P=np.array(d.gira(X.T,*p['eje'])); V=np.array(d.gira(D.T,*p['eje'])); z0=0; H=[]
    for s in range(8):
        z0+=p['t'][s]; t=(z0-P[2])/V[2]
        for _ in range(60):
            x,y=P[0]+t*V[0],P[1]+t*V[1]; h=1e-5; gx=(S(s,x+h,y)-S(s,x-h,y))/2/h; gy=(S(s,x,y+h)-S(s,x,y-h))/2/h; t-=.9*(P[2]+t*V[2]-z0-S(s,x,y))/(V[2]-gx*V[0]-gy*V[1])
        P=P+t*V; x,y=P[0],P[1]; er=np.abs(P[2]-z0-S(s,x,y)).max(); N=np.stack([-gx,-gy,np.ones_like(gx)]); N/=np.linalg.norm(N,axis=0); n1,n2=(1,d.IDX[ic,s//2]) if s%2==0 else (d.IDX[ic,s//2],1); m=n1/n2; c=(N*V).sum(0); V=m*V+(np.sqrt(1-m*m*(1-c*c))-m*c)*N; H.append((np.nanmax(np.hypot(x,y)),er,P.copy(),t))
    z0+=2.6; ta,tb=np.tan(p['pan']); t=(z0+ta*P[0]+tb*P[1]-P[2])/(V[2]-ta*V[0]-tb*V[1]); P=P+t*V; return P,V,H,t,(ta,tb)
g=np.linspace(-1,1,17); a,b=np.meshgrid(g,g); ok=a*a+b*b<=1; pu=np.stack([a[ok],b[ok]],1)*l.DP/2
F,W=l.campos(); ax,u,v=l.EJE; M=np.stack([u,v,-ax]); St=l.E+pu[:,:1]*u+pu[:,1:]*v; n=len(pu)
D,e=l.apunta(np.repeat(F,n,0),np.tile(St,(len(F),1))); X=np.tile(np.c_[pu,np.zeros(n)],(len(F),1)); D=-D@M.T
print('punteria',e); M_=[]
for ic,nm in enumerate(('verde','rojo','azul')):
    P,V,H,t,(ta,tb)=tr(X,D,ic); A=P[:2].reshape(2,len(F),n); m=1e3*np.sqrt(((A-A.mean(2,keepdims=True))**2).sum(0).mean(1)); M_.append(m); print(nm,'mancha um mediana %.1f peor %.1f'%(np.nanmedian(m),np.nanmax(m)),'invalidos',int(np.isnan(P).any(0).sum()),'de',P.shape[1])
    if ic==0:
        c=A.mean(2); ext=(np.nanmax(c,1)-np.nanmin(c,1)); nn=np.sqrt(1+ta*ta+tb*tb); an=np.degrees(np.arccos((V[2]-ta*V[0]-tb*V[1])/nn)).reshape(len(F),n).mean(1); print('imagen en el panel mm',np.round(ext,2),'angulo sobre el panel max',round(float(np.nanmax(an)),1),'inclinacion panel',np.round(np.degrees(p['pan']),1)); print('radios de paso mm',[round(float(np.nanmax(h[2][0]**2+h[2][1]**2)**.5),2) for h in H],'error de cruce',np.nanmax([np.nanmax(h[1]) for h in H])); 
        print('camino en cada tramo min mm',[round(float(np.nanmin(h[3])),2) for h in H],'al panel',round(float(np.nanmin(t)),2),'| largo total',round(float(p['t'].sum()+2.6),2))
        R=[max(H[2*i][0],H[2*i+1][0])+.35 for i in range(4)]; th=np.linspace(0,2*np.pi,60); Zs=np.cumsum(p['t']); vol=0
        for i in range(4):
            r=np.linspace(0,R[i],30); T=np.array([[Zs[2*i+1]+S(2*i+1,x*np.cos(q_),x*np.sin(q_))-Zs[2*i]-S(2*i,x*np.cos(q_),x*np.sin(q_)) for q_ in th] for x in r]); w=float((T.mean(1)*2*np.pi*r).sum()*(r[1]-r[0])); vol+=w; print('  lente',i+1,'radio',round(R[i],2),'espesor min/max',round(float(np.nanmin(T)),2),round(float(np.nanmax(T)),2),'curvas mm',np.round(1/p['c'][2*i:2*i+2],1))
        print('vidrio total mm3',round(vol,1),'gramos',round(vol*1.1e-3,2)); esc=c
print('por zona (grados de vista -> mancha verde)',{int(k):round(float(np.nanmax(M_[0][W[:,0]==k])),1) for k in np.unique(W[:,0])})

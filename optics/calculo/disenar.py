import sys,time,json,numpy as np; sys.path.insert(0,'calculo'); import lentepro as l
from concurrent.futures import ProcessPoolExecutor
import os
ARCH='calculo/disenos'+os.environ.get('SUF','')+'.json'; NW=int(os.environ.get('NW','7'))
NS=8; IDX=np.array([[1.531,1.661,1.531,1.531],[1.526,1.645,1.526,1.526],[1.538,1.688,1.538,1.538]])  # verde, rojo, azul: COP / policarbonato de alto indice
# parametros: por superficie c,A4,A6,A8,k | espesores y aires | bfl | inclinacion eje(2) panel(2) | libre x2 y2 xy x3 x2y xy2 y3
NP=NS*5+8+4+12
def desarma(q):
    B=q.shape[0]; s=q[:,:40].reshape(B,NS,5); return dict(c=s[...,0]*.1,a=s[...,1]*1e-2,b=s[...,2]*1e-3,d=s[...,3]*1e-4,k=s[...,4],t=np.abs(q[:,40:48]),eje=q[:,48:50]*.1,pan=q[:,50:52]*.1,lib=q[:,52:64]*np.array([1e-2]*3+[1e-3]*4+[1e-4]*5))
def sag(r2,c,k,a,b,d):
    e=1-(1+k)*c*c*r2; m=np.sqrt(np.maximum(e,.04)); return c*r2/(1+m)+r2*r2*(a+r2*(b+r2*d)),.5*c/m+r2*(2*a+r2*(3*b+4*d*r2)),np.maximum(0,.15-e)
def libre(x,y,f):
    f=[f[:,i,None] for i in range(12)]; x2,y2=x*x,y*y
    return (f[0]*x2+f[1]*y2+f[2]*x*y+f[3]*x*x2+f[4]*x2*y+f[5]*x*y2+f[6]*y*y2+f[7]*x2*x2+f[8]*x2*x*y+f[9]*x2*y2+f[10]*x*y*y2+f[11]*y2*y2,
      2*f[0]*x+f[2]*y+3*f[3]*x2+2*f[4]*x*y+f[5]*y2+4*f[7]*x*x2+3*f[8]*x2*y+2*f[9]*x*y2+f[10]*y*y2,
      2*f[1]*y+f[2]*x+f[4]*x2+2*f[5]*x*y+3*f[6]*y2+f[8]*x*x2+2*f[9]*x2*y+3*f[10]*x*y2+4*f[11]*y*y2)
def gira(P,a,b):
    x,y,z=P; ca,sa,cb,sb=np.cos(a),np.sin(a),np.cos(b),np.sin(b); x,z=ca*x-sa*z,sa*x+ca*z; y,z=cb*y-sb*z,sb*y+cb*z; return x,y,z
def traza(q,X,D,ic,todo=False):
    p=desarma(q); B=len(q); z=[np.broadcast_to(X[:,i],(B,len(X))) for i in range(3)]; w=[np.broadcast_to(D[:,i],(B,len(D))) for i in range(3)]; ea,eb=p['eje'][:,:1],p['eje'][:,1:]
    x,y,zz=gira(z,ea,eb); dx,dy,dz=gira(w,ea,eb); pen=0; z0=np.zeros((B,1)); rm=[]; zs=[]
    for s in range(NS):
        z0=z0+p['t'][:,s,None]; c,k,a,b,d=(p[n][:,s,None] for n in 'ckabd'); t=(z0-zz)/dz; ult=s==NS-1
        for it in range(4):
            u,v=x+t*dx,y+t*dy; r2=np.minimum(u*u+v*v,30.); S,g,pe=sag(r2,c,k,a,b,d); gx,gy=2*g*u,2*g*v
            if ult: Fz,fx,fy=libre(u,v,p['lib']); S=S+Fz; gx=gx+fx; gy=gy+fy
            de=dz-gx*dx-gy*dy; t=t-np.clip((zz+t*dz-z0-S)/np.where(np.abs(de)<.2,.2,de),-1.5,1.5)
        x,y,zz=x+t*dx,y+t*dy,zz+t*dz; n1,n2=(1.,IDX[ic,s//2]) if s%2==0 else (IDX[ic,s//2],1.); m=n1/n2
        nn=np.sqrt(1+gx*gx+gy*gy); nx,ny,nz=-gx/nn,-gy/nn,1/nn; co=nx*dx+ny*dy+nz*dz; e=1-m*m*(1-co*co); pen=pen+np.maximum(0,.18-e)+pe+np.maximum(0,.5-co); f=np.sqrt(np.maximum(e,.03))-m*co; dx,dy,dz=m*dx+f*nx,m*dy+f*ny,m*dz+f*nz; dz=np.maximum(dz,.2); h=np.sqrt(dx*dx+dy*dy+dz*dz); dx,dy,dz=dx/h,dy/h,dz/h; rm.append(np.sqrt(x*x+y*y)); zs.append(zz-0)
    z0=z0+2.6   # panel fijo a 2,6 mm del ultimo lente + ajuste libre en t[0]..; plano inclinado
    ta,tb=np.tan(p['pan'][:,:1]),np.tan(p['pan'][:,1:]); t=(z0+ta*x+tb*y-zz)/(dz-ta*dx-tb*dy); return x+t*dx,y+t*dy,dx,dy,dz,pen,rm,zs,z0,ta,tb,t
_a=np.arange(6)*np.pi/3; _f=np.array([.45,.75,1.])[:,None]; GX=(_f*np.cos(_a)).ravel()[None]; GY=(_f*np.sin(_a)).ravel()[None]
def geo(p,R):
    """espesor real de cada lente y separacion entre lentes, en toda la zona util"""
    o=[]
    for s in range(NS-1):
        r=np.maximum(R[:,s],R[:,s+1])[:,None]+(.25 if s%2==0 else .15); x,y=GX*r,GY*r; r2=x*x+y*y; z=[]
        for j in (s,s+1):
            c,k,a,b,d=(p[n][:,j,None] for n in 'ckabd'); S,_,pe=sag(r2,c,k,a,b,d); S=S+(libre(x,y,p['lib'])[0] if j==NS-1 else 0)
            if j==s: o.append(30*pe)
            z.append(S)
        o.append((30 if s%2==0 else 25)*np.maximum(0,(.42 if s%2==0 else .06)-(p['t'][:,s+1,None]+z[1]-z[0])))
    return np.concatenate(o,1)
PU=l.NPU; NF=l.NF; W=np.array([1.25 if t<18 else 1.15 if t<34 else 1.3 for t,_ in l.WF])
def res(q,colores=(0,1,2)):
    q=np.atleast_2d(q); B=len(q); e=[]; p=desarma(q)
    for ic in colores:
        x,y,dx,dy,dz,pen,rm,zs,z0,ta,tb,t=traza(q,l.X0,l.D0,ic); X=x.reshape(B,NF,PU); Y=y.reshape(B,NF,PU); w=W[None,:,None]*(1. if ic==0 else .7)
        e+=[(w*1e3*(X-X.mean(2,keepdims=True))).reshape(B,-1)/3,(w*1e3*(Y-Y.mean(2,keepdims=True))).reshape(B,-1)/3]
        if ic==colores[0]:
            cx,cy=X[...,0],Y[...,0]; e+=[60*np.maximum(0,cx.max(1)-cx.min(1)-4.75)[:,None],60*np.maximum(0,cy.max(1)-cy.min(1)-4.3)[:,None],40*np.maximum(0,4.3-(cx.max(1)-cx.min(1)))[:,None],40*np.maximum(0,3.6-(cy.max(1)-cy.min(1)))[:,None]]
            nn=np.sqrt(1+ta*ta+tb*tb); co=(dz-ta*dx-tb*dy)/nn; ch=co.reshape(B,NF,PU)[...,0]; e.append(25*np.maximum(0,np.cos(np.radians(13))-ch)*10); e.append(50*pen.reshape(B,NF,PU).max(2)*10); e.append(6*np.maximum(0,2.2-t.reshape(B,NF,PU).min(2)))
            R=np.stack([r.max(1) for r in rm],1); e.append(60*np.maximum(0,R-3.85)); Z=np.stack([z.reshape(B,NF,PU)[...,0] for z in zs],1); e.append(geo(p,R)); G=np.diff(Z,axis=1); mn=np.array([.4,.12]*4)[:NS-1]; e.append(25*np.maximum(0,mn[None,:,None]-G).max(2)); cen=p['t'][:,1:]; e.append(12*np.maximum(0,np.array([.5,.12]*4)[:NS-1]-cen)); e.append(5*np.maximum(0,p['t'].sum(1)-8.2)[:,None]); e.append(20*np.maximum(0,.15-p['t'][:,:1]))
    e.append(.004*q); r=np.concatenate(e,1); return np.clip(np.nan_to_num(r,nan=300.,posinf=300.,neginf=-300.),-300,300)
def lm(q,n,colores=(0,1,2),lim=1e9):
    mu=1e-2; r=res(q,colores)[0]; c=(r*r).sum(); t0=time.time(); h=1e-4
    for i in range(n):
        if time.time()-t0>lim: break
        J=((res(q[None]+h*np.eye(NP),colores)-r)/h).T; A=J.T@J; g=J.T@r; dg=np.diag(A)+1e-6
        Q=np.stack([q-np.linalg.solve(A+np.diag(m*dg),g) for m in mu*np.array([.03,.2,1,6,60,900])]); C=(res(Q,colores)**2).sum(1); b=C.argmin()
        if C[b]<c*.99999: q=Q[b]; r=res(q,colores)[0]; c=C[b]; mu=max(1e-7,mu*[.03,.2,1,6,60,900][b])
        else: mu*=30
        if mu>1e8: break
    return q,c
def azar(rng,n):
    q=np.zeros((n,NP)); s=rng.choice([0,1,2],n)
    for i,(P1,P2) in enumerate(((.18,-.02),(-.12,.06),(.02,-.16),(.05,.10))):
        q[:,(2*i)*5]=10*(P1+rng.normal(0,.10,n)); q[:,(2*i+1)*5]=10*(P2+rng.normal(0,.10,n))
    q[:,40]=.3; q[:,41:48]=np.array([1.1,.4,.6,.6,1.3,.5,1.1])*rng.uniform(.6,1.5,(n,7)); return q
def tarea(a):
    sem,lim=a; rng=np.random.default_rng(sem); Q=np.concatenate([azar(rng,250) for _ in range(6)]); C=np.concatenate([(res(Q[i:i+125],(0,))**2).sum(1) for i in range(0,len(Q),125)]); best=None
    t=time.time(); L=[]
    for j in C.argsort()[:4]: q,c=lm(Q[j],14,(0,),lim*.12); L.append((c,q))
    L.sort(key=lambda z:z[0]); q,c=L[0][1],L[0][0]; q,c=lm(q,400,(0,1,2),lim-(time.time()-t)); return c,list(q)
def manchas(q):
    o=[]
    for ic in range(3): x,y,*_=traza(np.atleast_2d(q),l.X0,l.D0,ic); X=x.reshape(NF,PU);Y=y.reshape(NF,PU); o.append(1e3*np.sqrt(((X-X.mean(1,keepdims=True))**2+(Y-Y.mean(1,keepdims=True))**2).mean(1)))
    return np.array(o)
def refina(a):
    q,lim,s=a; rng=np.random.default_rng(s); q=np.array(q); q=np.r_[q,np.zeros(NP-len(q))]; q=q*(1+rng.normal(0,.03*s,NP)); q,c=lm(q,400,(0,1,2),lim); return c,list(q)
if __name__=='__main__' and sys.argv[2]=='ref':
    P=json.load(open(ARCH)); lim=float(sys.argv[1]); T=[(P[i%min(4,len(P))][1],lim,i//4) for i in range(NW)]
    with ProcessPoolExecutor(NW) as ex: R=sorted(ex.map(refina,T),key=lambda z:z[0])
    for c,q in R[:4]: m=manchas(np.array(q)); print('costo',round(c,1),'verde',np.round([np.median(m[0]),m[0].max()],1),'rojo',np.round([np.median(m[1]),m[1].max()],1),'azul',np.round([np.median(m[2]),m[2].max()],1))
    json.dump([list(r) for r in R],open(ARCH,'w'))
elif __name__=='__main__':
    t=time.time(); b=l.D0[:1]; r=res(np.zeros((60,NP))); print('evaluacion de 60 variantes s',round(time.time()-t,2),flush=True)
    lim=float(sys.argv[1]); sem=range(int(sys.argv[2]),int(sys.argv[2])+NW)
    with ProcessPoolExecutor(NW) as ex: R=sorted(ex.map(tarea,[(s,lim) for s in sem]),key=lambda z:z[0])
    for c,q in R[:4]: m=manchas(np.array(q)); print('costo',round(c,1),'mancha um (mediana,peor) verde',np.round([np.median(m[0]),m[0].max()],1),'rojo',np.round([np.median(m[1]),m[1].max()],1),'azul',np.round([np.median(m[2]),m[2].max()],1))
    try: P=json.load(open(ARCH))
    except Exception: P=[]
    P=sorted(P+[list(z) for z in R],key=lambda z:z[0])[:12]; json.dump(P,open(ARCH,'w')); print('mejor guardado',round(P[0][0],1),'seg',round(time.time()-t))

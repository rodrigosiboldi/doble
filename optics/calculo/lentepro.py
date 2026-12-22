"""Lente del proyector. Se traza al reves: punto de la lamina -> tope (pupila de 1,5 mm) -> 4 elementos asfericos plasticos -> panel inclinado.
La mancha en el panel tiene que ser del orden de un pixel (3 um). Todo por lotes: params (B,P)."""
import sys,json,time,numpy as np; sys.path.insert(0,'calculo')
import warnings; warnings.filterwarnings('ignore')
import ocular3 as o
L=o.abre(json.load(open('calculo/ocular3.json'))[0]['x']); z2=L['rel']+L['gap']; z3=z2+L['esp']; NPM=1.4935; import os; DP=float(os.environ.get('DP','1.25'))
import os
PR,PA,PZ=map(float,os.environ.get('PRO','27,55,16').split(','))                         # radio, angulo desde la sien, avance: no cruza el domo
E=np.array([PR*np.cos(np.radians(PA)),PR*np.sin(np.radians(PA)),PZ])
def lam(th,az):
    TH=np.arange(0,46,3.); R=lam.__dict__.setdefault('R',np.array([np.hypot(*o.traza(L,t,m=3)[0][:,:2].mean(0)) for t in TH])); r=np.interp(th,TH,R); return np.array([r*np.cos(az),r*np.sin(az),z3-o.asf(np.array([r*r]),L['la'])[0]])
def campos(n=28):
    F=[];W=[]
    for t in (0,8,16,24,32,40,43.5):
        for a in np.radians([-90,-112,-135,-158,180,158,135,112,90]) if t else [0.]:
            if np.degrees(np.arctan(np.tan(np.radians(t))*abs(np.sin(a))))<=36.5: F.append(lam(t,a)); W.append((t,a))
    return np.array(F),np.array(W)
def cruza(P,D,t):
    s=L['es']; T=np.linspace(.35,1.02,90)[:,None]*t; Q=P+D*T[...,None]; r2=(Q[...,:2]**2).sum(2); h=Q[...,2]-z2+o.asf(np.minimum(r2,27.**2),s); c=(h[1:]>0)&(h[:-1]<=0)&(r2[1:]<27**2); i=np.where(c.any(0),c.argmax(0),len(T)-4); t=T[i,np.arange(len(t))]
    for _ in range(8):
        Q=P+D*t[:,None]; r2=Q[:,0]**2+Q[:,1]**2; g=(o.asf(r2+1e-3,s)-o.asf(np.maximum(r2-1e-3,0),s))/2e-3; t=t-np.clip((Q[:,2]-z2+o.asf(r2,s))/(D[:,2]+2*g*(Q[:,0]*D[:,0]+Q[:,1]*D[:,1])),-1,1)
    Q=P+D*t[:,None]; N=np.stack([2*g*Q[:,0],2*g*Q[:,1],np.ones(len(Q))],1); return Q,N/np.sqrt((N*N).sum(1))[:,None]
def apunta(F,S):
    """direccion en aire desde S (tope) que, refractando en la cara interna, cae en F. Newton con jacobiano numerico"""
    di=np.linalg.norm(F-S,axis=1); d0=(F-S)/di[:,None]; a=np.cross(d0,[0.,0,1.]); a/=np.linalg.norm(a,axis=1)[:,None]; b=np.cross(d0,a); x=np.zeros((len(F),2))
    dd=lambda x:(lambda d:d/np.linalg.norm(d,axis=1)[:,None])(d0+x[:,:1]*a+x[:,1:]*b)
    def g(x):
        d=dd(x); P,N=cruza(S,d,di); D=o.rfr(d,N,1/NPM); t=((F-P)*D).sum(1); H=P+D*t[:,None]-F; return np.stack([(H*a).sum(1),(H*b).sum(1)],1),np.linalg.norm(H,axis=1)
    f,er=g(x)
    for k in range(25):
        h=1e-5; J=np.stack([(g(x+[h,0])[0]-f)/h,(g(x+[0,h])[0]-f)/h],2); J=J+1e-9*np.eye(2); s_=np.linalg.solve(J,f[...,None])[...,0]; s_*=np.minimum(1,.12/np.maximum(1e-12,np.linalg.norm(s_,axis=1)))[:,None]; q=1.
        x2=x-s_; f2,e2=g(x2); mal=e2>er
        if mal.any(): x3=np.where(mal[:,None],x-.3*s_,x2); f2,e2=g(x3); x2=x3
        x,f,er=x2,f2,e2
        if er.max()<1e-9: break
    return dd(x),er.max()
def rayos(np_=12,D=DP):
    F,W=campos(); ax=(F-E); ax=(ax/np.linalg.norm(ax,axis=1)[:,None]).mean(0); ax/=np.linalg.norm(ax); u=np.cross([0,0,1.],ax); u/=np.linalg.norm(u); v=np.cross(ax,u); h=F-E; c=np.stack([h@u,h@v],1)/(h@ax)[:,None]; g=min(np.radians(np.arange(0,180,3)),key=lambda g:max(np.ptp(c@[np.cos(g),np.sin(g)])/4.75,np.ptp(c@[-np.sin(g),np.cos(g)])/4.3)); u,v=np.cos(g)*u+np.sin(g)*v,-np.sin(g)*u+np.cos(g)*v
    pu=np.array([[0,0]]+[[.62*np.cos(a),.62*np.sin(a)] for a in np.arange(3)*2*np.pi/3+.5]+[[1.03*np.cos(a),1.03*np.sin(a)] for a in np.arange(np_-4)*2*np.pi/(np_-4)])*D/2
    S=E+pu[:,:1]*u+pu[:,1:]*v; Fr=np.repeat(F,len(pu),0); Sr=np.tile(S,(len(F),1)); d,e=apunta(Fr,Sr); d=-d     # hacia el panel
    M=np.stack([u,v,-ax]); return (Sr-E)@M.T,d@M.T,len(F),len(pu),W,(ax,u,v),e
X0,D0,NF,NPU,WF,EJE,ERR=rayos()
if __name__=='__main__':
    ch=D0.reshape(NF,NPU,3)[:,0]; print('campos',NF,'error de punteria mm',ERR,'semiangulo max',round(float(np.degrees(np.arccos(ch[:,2])).max()),1)); print('eje',EJE[0])
    print('angulos x',np.degrees(np.arctan(ch[:,0]/ch[:,2])).round().min(),np.degrees(np.arctan(ch[:,0]/ch[:,2])).round().max(),'y',np.degrees(np.arctan(ch[:,1]/ch[:,2])).round().min(),np.degrees(np.arctan(ch[:,1]/ch[:,2])).round().max())
    F,_=campos(); d=np.linalg.norm(F-E,axis=1); print('distancias',d.min().round(1),d.max().round(1)); D,e=apunta(F,np.tile(E,(len(F),1))); print('error por campo max',e)

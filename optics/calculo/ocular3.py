"""Lente doble, version 3: las dos caras curvas (polarizador en domo + semiespejo asferico) y la lamina en su propia forma.
z crece desde la pupila hacia afuera. Superficie: z = z0 - asf(r), comba hacia afuera si c>0."""
import sys,json,time,numpy as np
from scipy.optimize import least_squares
from concurrent.futures import ProcessPoolExecutor
def asf(r2,s):
    c,k,a,b,d=s; return c*r2/(1+np.sqrt(np.maximum(1e-6,1-(1+k)*c*c*r2)))+a*r2**2+b*r2**3+d*r2**4
def corta(P,D,z0,s):
    t=(z0-asf(P[:,0]**2+P[:,1]**2,s)*0-P[:,2])/D[:,2]
    for _ in range(9):
        Q=P+D*t[:,None]; r2=Q[:,0]**2+Q[:,1]**2; d=(asf(r2+1e-3,s)-asf(np.maximum(r2-1e-3,0),s))/np.where(r2>1e-3,2e-3,1e-3+r2)
        t=t-(Q[:,2]-z0+asf(r2,s))/(D[:,2]+2*d*(Q[:,0]*D[:,0]+Q[:,1]*D[:,1]))
    Q=P+D*t[:,None]; N=np.stack([2*d*Q[:,0],2*d*Q[:,1],np.ones(len(Q))],1); return Q,N/np.sqrt((N*N).sum(1))[:,None]
ref=lambda D,N:D-2*(D*N).sum(1)[:,None]*N
def rfr(D,N,mu):
    c=(D*N).sum(1); s=np.sign(c); N=N*s[:,None]; c=abs(c); return mu*D+(np.sqrt(np.maximum(1-mu*mu*(1-c*c),0))-mu*c)[:,None]*N
def abre(q):
    e=lambda c,k,a,b,d:(c/100,k,a*1e-6,b*1e-9,d*1e-12)
    return dict(rp=e(*q[0:5]),es=e(*q[5:10]),la=e(*q[10:15]),rel=q[15],gap=q[16],esp=q[17])
def malla(m,pup):
    g=np.linspace(-1,1,m); X,Y=np.meshgrid(g,g); q=X**2+Y**2<=1; return X[q]*pup/2,Y[q]*pup/2
def traza(L,ax,ay=0.,ojo=(0,0),n=1.4935,m=5,pup=3.5,giro=False):
    X,Y=malla(m,pup); d=np.array([np.tan(np.radians(ax)),np.tan(np.radians(ay)),1.]); d/=np.linalg.norm(d); D=np.tile(d,(len(X),1)); P=np.stack([X+ojo[0],Y+ojo[1],0*X],1)
    P,_=corta(P,D,L['rel'],L['rp']); a=P
    P,N=corta(P,D,L['rel']+L['gap'],L['es']); r1=np.hypot(P[:,0],P[:,1]).max(); D=ref(D,N)
    P,N=corta(P,D,L['rel'],L['rp']); r3=np.hypot(P[:,0],P[:,1]).max(); D=ref(D,N)
    P,N=corta(P,D,L['rel']+L['gap'],L['es']); D=rfr(D,N,1/n); P,_=corta(P,D,L['rel']+L['gap']+L['esp'],L['la'])
    return P,D,(np.hypot(a[:,0],a[:,1]).max(),r1,r3,np.hypot(P[:,0],P[:,1]).max())
CAMPO=[(0,0,1.6),(10,0,1.5),(20,0,1.3),(29,0,1.0),(37,0,.7),(44,0,.45)]
R=np.linspace(0,25,13)**2
OJ=[(0,0,1.),(3.,0,.55),(-3.,0,.55),(0,3.,.55)]
_x,_y=malla(4,3.5); NR=len(_x); PB=[];DB=[];WB=[]
for a,b,w in CAMPO:
    d=np.array([np.tan(np.radians(a)),np.tan(np.radians(b)),1.]); d/=np.linalg.norm(d)
    for ox,oy,u in OJ: PB.append(np.stack([_x+ox,_y+oy,0*_x],1)); DB.append(np.tile(d,(NR,1))); WB.append(w*u)
PB=np.concatenate(PB); DB=np.concatenate(DB); WB=np.array(WB); NF=len(CAMPO)
def err(q,emax):
    L=abre(q); P,D=PB,DB; z1=L['rel']; z2=z1+L['gap']; rad=[]
    P,_=corta(P,D,z1,L['rp']); rad.append(P); P,N=corta(P,D,z2,L['es']); rad.append(P); D=ref(D,N)
    P,N=corta(P,D,z1,L['rp']); rad.append(P); D=ref(D,N); P,N=corta(P,D,z2,L['es']); D=rfr(D,N,1/1.4935); P,_=corta(P,D,z2+L['esp'],L['la']); rad.append(P)
    G=P[:,:2].reshape(NF,4,NR,2); M=G.mean(2,keepdims=True); W=WB.reshape(NF,4,1,1)
    e=[(W*45*(G-M)).ravel(),(W[:,1:]*.25*45*(M[:,1:]-M[:,:1])).ravel()]
    e.append(5*np.maximum(0,[np.sqrt((x[-4*NR:-3*NR,:2]**2).sum(1)).max()-24.5 for x in rad]))
    zr=z1-asf(R,L['rp']); ze=z2-asf(R,L['es']); zl=z2+L['esp']-asf(R,L['la'])
    e+=[10*np.maximum(0,.7-(ze-zr)),10*np.maximum(0,.35-(zl-ze)),4*np.maximum(0,(zl-ze)-emax),6*np.maximum(0,9.5-zr[:10])]
    return np.clip(np.nan_to_num(np.concatenate(e),nan=60.,posinf=60.,neginf=-60.),-300,300)
lo=np.array([-.5,-8,-60,-90,-90, .3,-8,-60,-90,-90, -3,-8,-90,-150,-150, 13,5,.4]); hi=np.array([5,5,60,90,90, 4,5,60,90,90, 5,5,90,150,150, 19,15,6.])
xs=np.array([.5,1,5,10,10,.5,1,5,10,10,.5,1,8,15,15,1,1,.6])
def tarea(a):
    c1,c2,c3,g,emax=a; x0=[c1,0,0,0,0,c2,0,0,0,0,c3,0,0,0,0,15.,g,1.8]
    q=least_squares(err,x0,args=(emax,),bounds=(lo,hi),x_scale=xs,max_nfev=60); return a,q.cost,list(q.x)
def informe(L):
    T={}
    for g in (0,10,20,30,40,44,47):
        x1=traza(L,g)[0][:,0].mean(); x2=traza(L,g+.2)[0][:,0].mean(); mg=abs(x2-x1)/.2; f={}
        for n,oj in (('c',(0,0)),('+3',(3,0)),('-3',(-3,0))):
            P,D,r=traza(L,g,0,oj,m=11); f['am'+n]=round(float(np.sqrt(((P-P.mean(0))[:,:2]**2).sum(1).mean())/mg*60),2)
        P,D,r=traza(L,g); f['mm_g']=round(float(mg),3); f['radios']=[round(float(x),1) for x in r]; d=D.mean(0); f['ang']=round(float(np.degrees(np.arctan2(d[0],d[2]))),1); T[g]=f
    return T
if __name__=='__main__':
    t=time.time(); C=[(2.,1.8,0.,9,5.5),(3.,2.3,1.,8,5.5),(1.,1.8,.5,10,5.5),(3.6,2.4,-.5,8,5.5),(2.,2.,1.5,9,2.6),(3.2,2.2,2.,8,2.6),(1.5,2.4,1.,9,2.6),(4.,2.6,1.5,7.5,5.5)]
    with ProcessPoolExecutor(8) as ex: Z=sorted(ex.map(tarea,C),key=lambda x:x[1])
    for a,c,x in Z: print(a,round(c,1))
    for a,c,x in Z[:1]+[z for z in Z if z[0][4]<3][:1]:
        L=abre(x); print('\nCASO',a,round(c,1),[round(v,2) for v in x]); T=informe(L); [print(k,v) for k,v in T.items()]
    json.dump([dict(caso=a,costo=c,x=x) for a,c,x in Z],open('calculo/ocular3.json','w')); print('seg',round(time.time()-t))

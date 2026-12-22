"""Capas a escala nanometrica y polarizacion a lo largo del recorrido.
1 medio espejo (matriz de transferencia) 2 lamina holografica (Kogelnik s/p) 3 retardador+polarizador 4 fantasma/imagen por zona de la vista"""
import sys,json,time,numpy as np; sys.path.insert(0,'calculo'); import ocular3 as o
from scipy.optimize import differential_evolution,least_squares
LAM=np.array([460.,530.,630.]); NP=np.array([1.500,1.494,1.489])     # PMMA
nT=lambda l:2.28+.030/(l/1000)**2; nS=lambda l:1.447+.0036/(l/1000)**2 # TiO2 / SiO2 tipicos
def tmm(d,l,th,n0,n1):
    """capas alternadas TiO2/SiO2 desde el medio n0 (angulo th) hacia n1. devuelve r,t (s,p) con t normalizado en potencia"""
    k0=2*np.pi/l; kx=n0*np.sin(th); out=[]
    N=[nT(l) if i%2==0 else nS(l) for i in range(len(d))]; c=lambda n:np.sqrt(1-(kx/n)**2+0j)
    for pol in 'sp':
        q=(lambda n:n*c(n)) if pol=='s' else (lambda n:n/c(n)); M=np.eye(2,dtype=complex)
        for n,di in zip(N,d):
            f=k0*n*c(n)*di; M=M@np.array([[np.cos(f),-1j*np.sin(f)/q(n)],[-1j*q(n)*np.sin(f),np.cos(f)]])
        a,b=q(n0),q(n1); D=(M[0,0]+M[0,1]*b)*a+M[1,0]+M[1,1]*b; r=((M[0,0]+M[0,1]*b)*a-M[1,0]-M[1,1]*b)/D; t=2*a/D*np.sqrt((b/a).real+0j); out.append((r if pol=='s' else r,t))
    return out
# angulos reales en el espejo y el domo, por zona de la vista
L=o.abre(json.load(open('calculo/ocular3.json'))[0]['x']); z1=L['rel'];z2=z1+L['gap']
def angs(a):
    d=np.array([[np.sin(np.radians(a)),0,np.cos(np.radians(a))]]); P=np.zeros((1,3)); g=lambda D,N:float(np.arccos(min(1,abs((D*N).sum())))); 
    P,N=o.corta(P,d,z1,L['rp']); A=[g(d,N)]; P,N=o.corta(P,d,z2,L['es']); A.append(g(d,N)); D=o.ref(d,N); P,N=o.corta(P,D,z1,L['rp']); A.append(g(D,N)); D=o.ref(D,N); P,N=o.corta(P,D,z2,L['es']); A.append(g(D,N)); return A   # domo(sale), espejo(refleja), domo(refleja), espejo(entra)
CAM=np.arange(0,45,4.); ANG=np.array([angs(a) for a in CAM]); 
if __name__=='__main__':
    t0=time.time(); print('angulos max: domo sale %.0f, espejo refl %.0f, domo refl %.0f, espejo entra %.0f'%tuple(np.degrees(ANG.max(0))))
    TH=np.radians([0,20,35,50]); RO=.35
    def costo(d):
        e=0
        for l,n in zip(LAM,NP):
            for dl in (-10,10):
                for th in TH:
                    (rs,ts),(rp,tp)=tmm(d,l+dl,th,1.,n); w=1 if th<.7 else .5
                    e+=w*((abs(rs)**2+abs(rp)**2)/2-RO)**2*6+w*.25*abs(rs+rp)**2*0+w*.5*(abs(rs)-abs(rp))**2+w*.35*(1-np.cos(np.angle(-rp/rs*-1 if False else rp/rs)))+w*.35*(1-np.cos(np.angle(tp/ts)))
        return e
    R=differential_evolution(costo,[(15,130)]*5,maxiter=40,popsize=8,seed=3,tol=1e-6,polish=False); d=R.x; print('medio espejo nm (TiO2/SiO2 desde el aire)',np.round(d),'costo',round(R.fun,3),'seg',round(time.time()-t0))
    for l,n in zip(LAM,NP):
        F=[]
        for g in (0,20,35,50):
            (rs,ts),(rp,tp)=tmm(d,l,np.radians(g),1.,n); F.append((g,round((abs(rs)**2+abs(rp)**2)/2,2),'mal giro refl %.1f%%'%(100*abs(rs-rp)**2/(abs(rs-rp)**2+abs(rs+rp)**2)),'trans %.1f%%'%(100*abs(ts-tp)**2/(abs(ts-tp)**2+abs(ts+tp)**2))))
        print(l,F)
    json.dump(list(d),open('calculo/espejo.json','w'))
    # 2. lamina: onda acoplada s y p
    print('\nlamina: fraccion con el giro equivocado y eficiencia')
    def holo(inc,l,dn,D=16e3,n=1.5,led=25):
        a=np.arcsin(np.sin(np.radians(inc))/n)/2; wl=np.linspace(l-20,l+20,401); xi=2*np.pi*n*D*np.cos(a)*(1/l-1/wl); W=np.exp(-4*np.log(2)*((wl-l)/led)**2); r=[]
        for f in (1.,np.cos(2*a)):
            nu=np.pi*dn*f*D/(l*np.cos(a)); s=np.sqrt(nu**2-xi**2+0j)+1e-12; r.append(nu*np.sinh(s)/(s*np.cosh(s)+1j*xi*np.sinh(s)))
        mal=np.sum(W*abs(r[0]-r[1])**2)/4; bien=np.sum(W*abs(r[0]+r[1])**2)/4; return mal/(mal+bien),bien/np.sum(W)
    for dn in (.02,.03): print('dn',dn,{i:tuple('%.1f%%'%(100*x) for x in holo(i,530,dn)) for i in (0,20,35,50,60)})

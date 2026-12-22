"""Medio espejo pensado para lo que pasa de verdad: refleja la imagen casi de frente (0-10 grados) y deja pasar al proyector inclinado (0-66)."""
import sys,json,time,numpy as np; sys.path.insert(0,'calculo'); import nano as q
from scipy.optimize import differential_evolution
from concurrent.futures import ProcessPoolExecutor
TI=np.radians([15,35,50,62]); BA=np.array([-13,0,13.])
def costo(d):
    e=0
    for l,n in zip(q.LAM,q.NP):
        for b in BA: (rs,ts),(rp,tp)=q.tmm(d,l+b,.09,1.,n); e+=9*((abs(rs)**2+abs(rp)**2)/2-.35)**2
        for th in TI:
            z=[]; T=0
            for b in BA: (rs,ts),(rp,tp)=q.tmm(d,l+b,th,1.,n); z.append(tp/ts); T+=(abs(ts)**2+abs(tp)**2)/6
            z=np.array(z); m=z.mean(); e+=6*(abs(z-m)**2).mean()+.10*max(0,.66-T)+.03*abs(abs(m)-1)
    return e
def corre(a): n,s=a; r=differential_evolution(costo,[(14,150)]*n,maxiter=26,popsize=6,seed=s,polish=False,tol=1e-7); return r.fun,list(r.x)
if __name__=='__main__':
    t=time.time(); 
    with ProcessPoolExecutor(5) as ex: R=sorted(ex.map(corre,[(5,1),(5,2),(7,1),(7,2),(6,3)]),key=lambda z:z[0])
    print('actual',round(costo(json.load(open('calculo/espejo.json'))),3)); [print(round(c,3),np.round(d)) for c,d in R]; d=R[0][1]
    for l,n in zip(q.LAM,q.NP): print(l,'refleja de frente',[round(float((abs(x[0][0])**2+abs(x[1][0])**2)/2),2) for x in (q.tmm(d,l+b,.09,1.,n) for b in BA)],'deja pasar a 15/50/62',[round(float((abs(x[0][1])**2+abs(x[1][1])**2)/2),2) for x in (q.tmm(d,l,np.radians(g),1.,n) for g in (15,50,62))])
    json.dump(d,open('calculo/espejo2.json','w')); print('seg',round(time.time()-t))

"""Busca lugares para los proyectores donde el reflejo fuerte no entre al ojo: cada punto de la lamina lo tiene que
dibujar un proyector cuyo rebote doble caiga lejos de la pupila."""
import sys,json,numpy as np,itertools; sys.path.insert(0,'calculo'); import ocular3 as o, contextlib,io
from concurrent.futures import ProcessPoolExecutor
with contextlib.redirect_stdout(io.StringIO()): import proyector as p
L,z1,z2=o.abre(p.x),p.z1,p.z2; F=p.P0; NN=p.NN; V=p.vert
def reb(E):
    """para cada punto de la lamina: distancia a la pupila del rebote doble (99 si no llega) e incidencia"""
    D=F-E; D=D/np.linalg.norm(D,axis=1)[:,None]; inc=np.degrees(np.arccos(np.clip((D*NN).sum(1),-1,1))); P,N=o.corta(np.tile(E,(len(D),1)),D,z2,L['es']); D=o.ref(D,N); P,N=o.corta(P,D,z1,L['rp']); D=o.ref(D,N); ok=np.hypot(P[:,0],P[:,1])<17
    P,N=o.corta(P,D,z2,L['es']); ok&=np.hypot(P[:,0],P[:,1])<25; D=o.ref(D,N); Q=P-D*(P[:,2]/D[:,2])[:,None]; d=np.hypot(Q[:,0],Q[:,1]); ok&=(D[:,2]<0)&np.isfinite(d); return np.where(ok,d,99.),inc
def ficha(a): return a,*reb(p.pos(*a))
if __name__=='__main__':
    C=[(r,a,z) for r in (26,29) for z in (4,8,12,16) for a in range(-180,180,20)]
    with ProcessPoolExecutor(6) as ex: T=list(ex.map(ficha,C))
    ok=np.array([(d>6.5)&(i<72) for _,d,i in T])[:,V]; inc=np.array([i for *_,i in T])[:,V]
    print('un solo proyector, mejor cobertura limpia',round(ok.mean(1).max()*100)); R=[]
    for i,j in itertools.combinations(range(len(C)),2):
        u=(ok[i]|ok[j]).mean()
        if u>.9: R.append((round(u*100,1),round(float(np.percentile(np.where(ok[i]&ok[j],np.minimum(inc[i],inc[j]),np.where(ok[i],inc[i],inc[j])),95))),C[i],C[j]))
    R.sort(key=lambda s:(-s[0],s[1])); print('pares',len(R)); [print(s) for s in R[:12]]
    json.dump(R[:200],open('calculo/pares.json','w'))

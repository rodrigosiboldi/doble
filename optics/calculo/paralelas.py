"""Prueba honesta de la afirmacion central: que tan bueno puede ser el lente con las dos caras paralelas (como el reclamo de Meta) o con el domo plano."""
import json,sys,numpy as np; sys.path.insert(0,'calculo'); import ocular3 as o
from scipy.optimize import least_squares
from concurrent.futures import ProcessPoolExecutor
def arma(x,modo):
    q=np.zeros(18); 
    if modo=='plano': q[5:]=x
    elif modo=='paralelas': q[5:]=x; q[0:5]=x[0:5]                      # misma superficie corrida en z
    elif modo=='concentricas':                                          # mismo centro: espesor constante
        q[5:]=x; R=100/x[0]; q[0]=100/max(5,R-x[11]); q[1]=x[1]; q[2:5]=x[2:5]
    return q
def t(a):
    modo,c,g,cf=a; i=slice(5,18); f=lambda x:o.err(arma(x,modo),2.6); x0=np.array([c,0,0,0,0,cf,0,0,0,0,15.,g,1.5]); r=least_squares(f,np.clip(x0,o.lo[i]+1e-6,o.hi[i]-1e-6),bounds=(o.lo[i],o.hi[i]),x_scale=o.xs[i],max_nfev=70); return modo,r.cost,arma(r.x,modo)
if __name__=='__main__':
    A=[(m,c,g,cf) for m in ('plano','paralelas','concentricas') for c,g,cf in ((2,10,1.),(2.6,9,2.),(3.2,8,2.5),(1.6,11,.5))]
    with ProcessPoolExecutor(7) as ex: R=list(ex.map(t,A))
    for m in ('plano','paralelas','concentricas'):
        b=min((r for r in R if r[0]==m),key=lambda r:r[1]); T=o.informe(o.abre(b[2])); print(m,'costo',round(b[1],1),'desenfoque arcmin',{k:(v['amc'],v['am+3']) for k,v in T.items() if k<=44},'R domo/cascara',round(100/b[2][0],1) if b[2][0] else 'plano',round(100/b[2][5],1),'hueco',round(b[2][16],1))
    z=json.load(open('calculo/ocular3.json'))[0]['x']; print('distintas costo',round(.5*(o.err(np.array(z),2.6)**2).sum(),1))

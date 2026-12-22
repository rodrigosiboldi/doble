"""Los rayos del proyector que atraviesan el domo: cuantos, con que inclinacion. Y el reflejo fuerte con las mitades reales."""
import sys,numpy as np; sys.path.insert(0,'calculo'); import fantasma as f, ocular3 as o; p=f.p; L=p.L; z1=p.z1; az=np.array([a for _,a in p.V]); y=p.P0[:,1]
def domo(E,F):
    """interseca segmento E->F con la superficie del domo (r<16.6)"""
    s=np.linspace(0,1,400)[:,None,None]; Q=E+(F-E)*s; r2=(Q[...,:2]**2).sum(2); h=Q[...,2]-(z1-o.asf(np.minimum(r2,16.6**2),L['rp'])); c=(np.sign(h[1:])!=np.sign(h[:-1]))&(r2[1:]<16.6**2); hit=c.any(0); i=c.argmax(0); P=Q[i,np.arange(len(F))]; r2=(P[:,:2]**2).sum(1); g=(o.asf(r2+1e-3,L['rp'])-o.asf(np.maximum(r2-1e-3,0),L['rp']))/2e-3; N=np.stack([2*g*P[:,0],2*g*P[:,1],np.ones(len(P))],1); N/=np.linalg.norm(N,axis=1)[:,None]; D=(F-E)/np.linalg.norm(F-E,axis=1)[:,None]; return hit,np.degrees(np.arccos(abs((D*N).sum(1)))),c.sum(0)
if __name__=='__main__':
  for lado in ('opuesta','propia'):
      print('mitad',lado); R=[]
      for r in (25,27,29):
          for z in (4,7,10,12,14,16):
              for a in (15,30,45,60):
                  E=p.pos(r,a,z); m=p.vert&((y<=.5) if lado=='opuesta' else (y>=-.5)); _,d,i=f.ficha((r,a,z)); h,inc,_=domo(E,p.P0[m]); R.append((round(h.mean()*100),round((d[m]>6.5).mean()*100),round(np.percentile(i[m],98)),r,a,z,round(np.median(inc[h])) if h.any() else 0,round(np.linalg.norm(p.P0[m]-E,axis=1).min(),0)))
      ok=[x for x in R if x[1]>=99 and x[2]<76]; ok.sort(); print(' limpios',len(ok)); [print('  cruza domo %d%%, limpio %d%%, incidencia %d, r %d ang %d z %d, incl. en domo %d, dist min %d'%x) for x in ok[:6]]
      print('  actual:',[x for x in R if x[3]==25 and x[4]==30 and x[5]==4])

"""Suma todo: proyector -> medio espejo -> lamina -> domo. Cuanta luz queda con el giro equivocado y que contraste deja."""
import sys,json,numpy as np; sys.path.insert(0,'calculo'); import nano as q, ocular3 as o, proyector as p
from scipy.optimize import least_squares
d=json.load(open(sys.argv[2] if len(sys.argv)>2 else 'calculo/espejo.json')); PO=tuple(map(float,(sys.argv[1] if len(sys.argv)>1 else '27,55,16').split(','))); Es=[p.pos(*PO),p.pos(PO[0],180-PO[1],PO[2])]; F,N,V=p.P0,p.NN,p.vert; z2=p.z2
inc=[]; mir=[]
for E in Es:
    D=F-E; D=D/np.linalg.norm(D,axis=1)[:,None]; inc.append(np.degrees(np.arccos((D*N).sum(1)))); _,n=o.corta(np.tile(E,(len(D),1)),D,z2,p.L['es']); mir.append(np.degrees(np.arccos(np.abs((D*n).sum(1)))))
k=(p.P0[:,0]>0).astype(int); I=np.where(k==0,*inc); M=np.where(k==0,*mir); print('incidencia en lamina',round(I[V].min()),round(I[V].max()),'en espejo',round(M[V].min()),round(M[V].max()))
def holo(i,l,wl,dn=None,D=16e3,n=1.5):
    dn=dn or DN; a=np.arcsin(np.sin(np.radians(i))/n)/2; xi=2*np.pi*n*D*np.cos(a)*(1/l-1/wl); r=[]
    for f in (1.,np.cos(2*a)): nu=np.pi*dn*f*D/(l*np.cos(a)); s=np.sqrt(nu**2-xi**2+0j)+1e-12; r.append(nu*np.sinh(s)/(s*np.cosh(s)+1j*xi*np.sinh(s)))
    return r
BD=float(sys.argv[3]) if len(sys.argv)>3 else 7.; DN=float(sys.argv[4]) if len(sys.argv)>4 else .025 
def cadena(im,il,l,comp):
    """fraccion equivocada y eficiencia; comp: correccion previa fija del proyector para el color central"""
    wl=np.linspace(l-BD,l+BD,11); W=np.exp(-4*np.log(2)*((wl-l)/25)**2); n=np.interp(l,q.LAM,q.NP); A=[]
    hs,hp=holo(il,l,wl)
    for j,w in enumerate(wl): (rs,ts),(rp,tp)=q.tmm(d,w,np.radians(im),1.,n); A.append((ts*hs[j],tp*hp[j]))
    A=np.array(A)
    if comp: ro=(W*np.conj(A[:,0])*A[:,1]).sum()/(W*abs(A[:,0])**2).sum(); g=np.array([ro,1.]); g=g/np.sqrt((abs(g)**2).mean()); A=A*g
    mal=(W*abs(A[:,0]-A[:,1])**2).sum()/4; bien=(W*abs(A[:,0]+A[:,1])**2).sum()/4; return mal/(mal+bien),bien*(wl[1]-wl[0])/(25*1.0645)
pares=[(a,b) for a,b in zip(M[V],I[V])]; sel=pares[::9]
R={c:np.array([[cadena(a,b,l,c) for l in q.LAM] for a,b in sel]) for c in (False,True)}
for c in R: print('con correccion' if c else 'sin corregir','giro equivocado % (mediana, peor) por color',np.round(100*np.median(R[c][...,0],0),2),np.round(100*R[c][...,0].max(0),2),'eficiencia',np.round(np.median(R[c][...,1],0),2))
# domo: retardador de dos capas (media + cuarto) y polarizador. angulos <=8 grados: se toma incidencia normal
def ret(dl,th): c,s=np.cos(th),np.sin(th); r=np.array([[c,-s],[s,c]]); return r@np.diag([np.exp(-1j*dl/2),np.exp(1j*dl/2)])@r.T
bl=lambda w:1+.0115/((w/1000)**2)-.0115/(.53**2)          # dispersion tipica del cristal liquido
wl=np.concatenate([np.linspace(l-16,l+16,9) for l in q.LAM]); W=np.tile(np.exp(-4*np.log(2)*(np.linspace(-16,16,9)/25)**2),3)
B=bl(wl)/wl
def fuga(x,una=False):
    v=np.tile(np.array([1,1j])/np.sqrt(2),(len(wl),1))
    for dl,th in (((x[0],x[2]),) if una else ((x[0],x[2]),(x[1],x[3]))):
        c,s=np.cos(th),np.sin(th); a=c*v[:,0]+s*v[:,1]; b=-s*v[:,0]+c*v[:,1]; f=np.pi*dl*B; a=a*np.exp(-1j*f); b=b*np.exp(1j*f); v=np.stack([c*a-s*b,s*a+c*b],1)
    return abs(v[:,0])**2
f1=lambda x:np.sqrt(W*fuga(x,True)+1e-12); f2=lambda x:np.sqrt(W*fuga(x)+1e-12)
u=min((least_squares(f1,[132,0,s],max_nfev=60) for s in (.78,-.78)),key=lambda r:r.cost); b=min((least_squares(f2,[a,c,s,t],max_nfev=80) for a in (132,265) for c in (132,265) for s in (.26,1.3,-.26,-1.3) for t in (1.3,-1.3,-.26,.26)),key=lambda r:r.cost)
m=lambda x,una=False:[(fuga(x,una)[i*9:i*9+9]*W[:9]).sum()/W[:9].sum() for i in range(3)]
q1,q2=np.array(m(u.x,True)),np.array(m(b.x)); print('domo una capa, fuga %',np.round(100*q1,2),'| dos capas',np.round(100*q2,3),'nm de retardo',np.round(b.x[:2]),'angulos',np.round(np.degrees(b.x[2:])),'espesor um con dn 0.1',np.round(b.x[:2]/100,2))
POL=.001; res={}
for nom,w in (('basico',R[False][...,0]+q1),('con capas corregidas',R[True][...,0]+q2)):
    h=(w+POL)/(.93*.35); res[nom]=1/h; print(nom,'velo % de la imagen: mediana',round(100*float(np.median(h)),1),'peor',round(100*float(h.max()),1),'=> contraste',round(float(1/np.median(h))),'a 1, peor',round(float(1/h.max())))
ef=float(np.median(R[True][...,1])); print('eficiencia espejo+lamina',round(ef,2)); Lf=4*.85/22.1e-4*ef/(np.pi*np.sin(np.radians(18))**2); print('nits en el ojo',round(Lf*.65*.93*.35*.88),'si la lamina pierde otro 40% al difundir',round(Lf*.6*.65*.93*.35*.88))
json.dump(dict(espejo=[float(x) for x in d],qwp=[float(x) for x in b.x],contraste={k:[float(1/np.median(1/v)),float(v.min())] for k,v in res.items()},ef=ef),open('calculo/nano%s.json'%('' if len(sys.argv)<2 else '_'+sys.argv[1].replace(',','_')),'w'))

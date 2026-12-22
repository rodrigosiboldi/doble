"""Corte real del lente con los rayos calculados, para el dibujo. Salida: doble/corte.json (mm; z hacia afuera, x hacia la sien)"""
import sys,json,numpy as np; sys.path.insert(0,'calculo'); import ocular3 as o
L=o.abre(json.load(open('calculo/ocular3.json'))[0]['x']); q=np.array(json.load(open('calculo/domo_real.json'))['q']); z1=L['rel'];z2=z1+L['gap'];z3=z2+L['esp']
s_=lambda b,q:(b[0]+q[0]/1e3,b[1]+q[1],b[2]+q[2]*1e-6,b[3]+q[3]*1e-9,b[4]+q[4]*1e-12); s2,s4=s_(L['rp'],q[:5]),s_(L['es'],q[6:11])
perf=lambda z0,s,rm:[[round(float(x),2),round(float(z0-o.asf(np.array([x*x]),s)[0]),2)] for x in np.linspace(-rm,rm,61)]
S=dict(domo_in=perf(z1-q[5],s2,16.6),domo_out=perf(z1,L['rp'],16.6),espejo=perf(z2,L['es'],24.5),lamina=perf(z3,L['la'],24.5),afuera=perf(z2+q[11],s4,24.5))
E=np.array([26,0,4.]); R=[]; n=1.4935
for a in (-34,-17,0,17,34):
    d=np.array([[np.tan(np.radians(a)),0,1.]]); d/=np.linalg.norm(d); P=np.zeros((1,3)); T=[P[0]]
    P,_=o.corta(P,d,z1,L['rp']); T.append(P[0]); P,N=o.corta(P,d,z2,L['es']); T.append(P[0]); D=o.ref(d,N); P,N=o.corta(P,D,z1,L['rp']); T.append(P[0]); D=o.ref(D,N); P,N=o.corta(P,D,z2,L['es']); T.append(P[0]); D=o.rfr(D,N,1/n); P,_=o.corta(P,D,z3,L['la']); T.append(P[0])
    R.append(dict(a=a,ojo=[[round(float(t[0]),2),round(float(t[2]),2)] for t in T]))
json.dump(dict(sup=S,rayos=R,proy=[22.1,16],z=[z1-q[5],z1,z2,z3,z2+q[11]]),open('doble/corte.json','w')); print('apice afuera',round(z2+q[11],2),'borde',S['afuera'][0],'cascara',len(S['espejo']))

import sys,json,numpy as np; sys.path.insert(0,'calculo'); import lentepro as l, disenar as d, tolerancia as T
p=T.p; Z=np.cumsum(p['t']); P,V,z0=T.tr(l.X0,l.D0,0); R=[1.33,2.6,3.45,3.95]; o=dict(lentes=[],rayos=[])
for i in range(4):
    r=np.linspace(-R[i],R[i],41); o['lentes'].append([[[round(float(Z[2*i+j]+T.S(2*i+j,0*x+0,np.array([x]))[0][0]),3),round(float(x),3)] for x in r] for j in (0,1)])
# rayos en el plano y: 5 campos con 3 rayos cada uno
g=np.linspace(-28,15,6)
for a in g:
    for h in (-.6,0,.6):
        X=np.array([[0,h,0.]]); D=np.array([[0,np.sin(np.radians(a)),np.cos(np.radians(a))]]); Pt=np.array(d.gira(X.T,*p['eje'])); Vt=np.array(d.gira(D.T,*p['eje'])); tr=[[float(Pt[2,0]-3*Vt[2,0]),float(Pt[1,0]-3*Vt[1,0])]]; z=0; ok=True
        for s in range(8):
            z+=p['t'][s]; t=(z-Pt[2])/Vt[2]
            for _ in range(8):
                x,y=Pt[0]+t*Vt[0],Pt[1]+t*Vt[1]; S,gx,gy=T.S(s,x,y); t=t-(Pt[2]+t*Vt[2]-z-S)/(Vt[2]-gx*Vt[0]-gy*Vt[1])
            Pt=Pt+t*Vt; N=np.stack([-gx,-gy,np.ones_like(gx)]); N/=np.linalg.norm(N,axis=0); n=d.IDX[0,s//2]; m=1/n if s%2==0 else n; c=(N*Vt).sum(0); Vt=m*Vt+(np.sqrt(1-m*m*(1-c*c))-m*c)*N; tr.append([float(Pt[2,0]),float(Pt[1,0])])
        q=T.panel(Pt,Vt,z+2.6,np.zeros(3)); ta,tb=np.tan(p['pan']); tr.append([float(z+2.6+ta*q[0,0]+tb*q[1,0]),float(q[1,0])])
        if np.isfinite(tr).all(): o['rayos'].append([[round(v,3) for v in k] for k in tr])
A=T.panel(P,V,z0,np.zeros(3)).reshape(2,l.NF,l.NPU)[1,:,0]; c=(A.min()+A.max())/2; RY=(round(float(c-2.4),2),round(float(c+2.4),2)); o['panel']=[[round(float(z0+np.tan(p['pan'][1])*y),3),y] for y in RY]; json.dump(o,open('doble/lente.json','w')); print('rayos',len(o['rayos']),'panel',o['panel'])

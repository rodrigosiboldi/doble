# Gafas de doble modo, con las superficies del trazado de rayos. blender -b -P doble.py -- toma muestras ancho alto
import os,json
_a=os.path.dirname(os.path.abspath(__file__)); s=open(os.path.join(_a,'nada.py'),encoding='utf8').read()
exec(s[:s.index("if TOMA=='medir':")])
SAL=os.path.join(AQUI,'..','doble'); K=json.load(open(os.path.join(SAL,'corte.json')))['sup']
CARA=json.load(open(os.path.join(AQUI,'cara2.json'))) if os.path.exists(os.path.join(AQUI,'cara2.json')) else None
def zf(nom,r):
    P=[(x/10,z/10) for x,z in K[nom] if x>=0]; r=min(r,P[-1][0])
    for (a,za),(b,zb) in zip(P,P[1:]):
        if r<=b: return za+(zb-za)*(r-a)/max(1e-6,b-a)
    return P[-1][1]
YP=-13.60; CANT=5; PD=3.10       # pupila; y = YP - z
ACERO=mat('grafito',(.075,.078,.082),.38,.0,Coat_Weight=.25); ACENTO=mat('cobre',(.62,.34,.20),.25,1)
def lente_mat(cerrado):
    if cerrado:
        m=mat('cerrado',(.004,.004,.006),.02,Coat_Weight=1.0,Specular_IOR_Level=.8); return m
    m=bpy.data.materials.new('abierto'); m.use_nodes=True; t=m.node_tree; o=t.nodes['Material Output']
    tr=nodo(m,'ShaderNodeBsdfTransparent'); tr.inputs[0].default_value=(.60,.60,.61,1); g=nodo(m,'ShaderNodeBsdfGlossy'); g.inputs['Roughness'].default_value=.012; g.inputs['Color'].default_value=(.95,.93,.90,1)
    fr=nodo(m,'ShaderNodeFresnel'); fr.inputs[0].default_value=1.5; ma=nodo(m,'ShaderNodeMath'); ma.operation='MULTIPLY_ADD'; ma.inputs[1].default_value=.85; ma.inputs[2].default_value=.10
    mx=nodo(m,'ShaderNodeMixShader'); L=t.links.new; L(fr.outputs[0],ma.inputs[0]); L(ma.outputs[0],mx.inputs[0]); L(tr.outputs[0],mx.inputs[1]); L(g.outputs[0],mx.inputs[2]); L(mx.outputs[0],o.inputs['Surface']); return m
def cascara(n,L,nom,k,m,padre,dy=0.,esp=.06):
    """superficie calculada recortada al contorno; k=escala del contorno"""
    C=contorno(L,.06); N=len(C); ks=[.02]+[q/18 for q in range(1,19)]
    f=lambda off:[[Vector((p.x*q*k,YP-zf(nom,10**0*math.hypot(p.x*q*k,p.z*q*k))+off+dy,p.z*q*k)) for p in C] for q in ks]
    A=f(0)+f(esp)[::-1]; v=[p for a in A for p in a]; M=len(A); F=[(j*N+i,j*N+(i+1)%N,(j+1)*N+(i+1)%N,(j+1)*N+i) for j in range(M-1) for i in range(N)]+[tuple(range(N)),tuple(range((M-1)*N,M*N))]
    return malla(n,v,F,m,padre=padre)
def armar(cerrado=False,explota=0.,sello=True,solo=0):
    raiz=bpy.data.objects.new('gafas',None); liga(raiz); LM=lente_mat(cerrado); E=explota
    for L in (1,-1):
        if solo and L!=solo: continue
        ojo=bpy.data.objects.new('ojo',None); liga(ojo,raiz); ojo.location=(PD*L,YP,0); ojo.rotation_euler=(0,0,math.radians(CANT*L)); W0=Vector((0,-YP,0))
        def pt(p,z): return Vector((p.x,YP-z,p.z))+W0
        rad=lambda p:math.hypot(p.x,p.z)
        def aro(d,dz): return [pt(p,zf('afuera',rad(q))+dz-E*0) for p,q in zip(contorno(L,d),contorno(L,.06))]
        A=[aro(.075,.0),aro(.03,.045),aro(-.05,.05),aro(-.11,-.02),aro(-.135,-.22),aro(-.12,-.46),aro(-.02,-.52),aro(.06,-.50),aro(.09,-.42),aro(.09,-.08)]
        anillos('aro',A,ACERO,padre=ojo)
        c=lambda n,nom,k,m,dy,esp:(lambda o:setattr(o,'location',W0))(cascara(n,L,nom,k,m,ojo,dy,esp))
        if E:
            c('atenuador','afuera',1,vidrio('aten',(.16,.17,.20),.0),-E*3.6,.05); c('lamina','lamina',1,V_DIF,-E*2.1,.03); V=vidrio('cas',(1,1,1),0); dicro(V,.35); c('cascara','espejo',1,V,-E*.9,.10); V2=vidrio('dom',(1,.93,.88),0); dicro(V2,.6); c('domo','domo_out',.68,V2,E*1.0,.08)
        else:
            c('lente','afuera',1,LM,0,.05)
            if not cerrado: c('domo','domo_out',.68,LM,0,.04)
        fondo=CARA if CARA else [1.2]*240
        # ala: cubre la sien, aloja los dos proyectores y la placa
        def suav(x): x=max(0,min(1,x)); return x*x*(3-2*x)
        U=[suav((p.x*L/2.5-.42)/.42) for p in contorno(1 if L>0 else -1,0)]
        def ala(d,q): return [pt(p,(zf('afuera',rad(b))-.40)*(1-q*u)+max(-.75,min(f,.4)-.12)*q*u) for p,b,f,u in zip(contorno(L,d),contorno(L,.06),fondo,U)]
        anillos('ala',[[p+Vector((0,E*.0,0)) for p in a] for a in (ala(-.10,0),ala(-.17,.18),ala(-.24,.42),ala(-.26,.7),ala(-.22,.94),ala(-.15,1.),ala(-.07,.97),ala(.0,.7),ala(.03,.3),ala(.03,0))],ACERO,padre=ojo)
        if sello:
            def piel(d,q): return [pt(p,(zf('afuera',rad(b))-.45)*(1-q)+f*q) for p,b,f in zip(contorno(L,d),contorno(L,.06),fondo)]
            anillos('sello',[[p+Vector((0,E*2.2,0)) for p in a] for a in (piel(-.03,0),piel(-.07,.15),piel(-.09,.5),piel(-.07,.86),piel(-.02,1),piel(.05,1.02),piel(.10,.9),piel(.10,.4),piel(.07,0))],SILI,padre=ojo)
        # dos proyectores a la altura de la sien (r=26 mm, z=4 mm)
        for a in ():
            r,z=2.62,.55; q=Vector((r*math.cos(math.radians(a))*L,YP-z,r*math.sin(math.radians(a))))+W0+Vector((L*(.0+E*1.6),0,0)); bpy.ops.mesh.primitive_cylinder_add(radius=.20,depth=.62,vertices=48,location=q); o=bpy.context.object; o.parent=ojo
            d=Vector((-L*.75,-.66,0)); o.rotation_euler=d.to_track_quat('Z','Y').to_euler(); o.data.materials.append(ACENTO if E else NEGRO); bpy.ops.object.shade_auto_smooth(angle=.6); w=o.modifiers.new('b','BEVEL'); w.width=.03; w.segments=3
        # proyectores: lente de 8 mm de diametro y 11 de largo, los dos arriba (r=27, 55 grados, z=16)
        for sx in (1,-1):
            e=Vector((.70*L*sx,.40,.59)).normalized(); p0=Vector((1.549*L*sx,-1.60,2.212))
            if E:
                q=p0+e*.55+Vector((0,-E*.3,E*1.3)); bpy.ops.mesh.primitive_cylinder_add(radius=.42,depth=1.1,vertices=64,location=q); o=bpy.context.object; o.parent=ojo; o.rotation_euler=e.to_track_quat('Z','Y').to_euler(); o.data.materials.append(ACENTO); w=o.modifiers.new('b','BEVEL'); w.width=.05; w.segments=4; bpy.ops.object.shade_auto_smooth(angle=.6)
        if E: continue
        # patilla: nace ancha (proyectores, placa) y se afina
        x0=PD*L+2.62*L; y0=YP-1.9
        P=suave([Vector((x0+.02*L,y0+.35,.30)),Vector((x0+.16*L,y0+.8,.36)),Vector((x0+.42*L,y0+1.6,.52)),Vector((x0+1.35*L,y0+4.6,.82)),Vector((x0+2.02*L,y0+8.4,.98)),Vector((x0+2.22*L,y0+10.6,.96)),Vector((x0+2.20*L,y0+12.5,-.05)),Vector((x0+1.98*L,y0+13.5,-2.3))],84); n=len(P)
        sec=[(.34-.16*min(1,2.3*i/n),1.55-1.18*min(1,1.9*i/n)**.62+.10*max(0,(i/n-.75)*4)) for i in range(n)]; barrido('patilla',P,sec,ACERO,1,raiz)
        # camara y parlante
        bpy.ops.mesh.primitive_cylinder_add(radius=.13,depth=.10,vertices=48,location=(x0-.02*L,y0-.36,.88)); o=bpy.context.object; o.rotation_euler=(math.pi/2,0,0); o.data.materials.append(NEGRO); o.parent=raiz; bpy.ops.object.shade_auto_smooth(angle=.6)
    if not E:
        N=[((0,-1.52,2.84),1.0,1.00),((1.9,-1.46,2.80),1.10,1.36),((3.6,-1.32,2.76),1.14,1.42),((4.9,-1.02,2.62),1.10,1.38),((5.75,-.52,2.22),.95,1.22),((6.22,.10,1.55),.66,1.02),((6.40,.9,.98),.44,.80),((6.62,1.9,.66),.32,.60),((6.95,3.0,.68),.27,.50)]
        lado=lambda sg:[(Vector((p[0]*sg,YP+p[1],p[2])),w,h) for p,w,h in N]
        T=lado(-1)[::-1]+lado(1)[1:]; C=suave([t[0] for t in T],96); q=(len(C)-1)/(len(T)-1)
        def sc(i,k): a=min(int(i/q),len(T)-2); f=i/q-a; f=f*f*(3-2*f); return T[a][k]*(1-f)+T[a+1][k]*f
        barrido('ceja',C,[(sc(i,1),sc(i,2)) for i in range(len(C))],ACERO,2,raiz)
    if not solo:
        yb=YP-2.62; B=suave([Vector((-.80,yb+.20,.66)),Vector((-.45,yb+.02,.86)),Vector((0,yb-.04,.93)),Vector((.45,yb+.02,.86)),Vector((.80,yb+.20,.66))],32); barrido('puente',B,[(.36,.30+.2*abs(2*k/(len(B)-1)-1)**2) for k in range(len(B))],ACERO,1,raiz)
        # cable: sale de la patilla derecha hacia el bolsillo
    return raiz
def hdri(n,rot,f):
    k=bpy.data.worlds.new('w'); S.world=k; k.use_nodes=True; t=k.node_tree; e=t.nodes.new('ShaderNodeTexEnvironment'); e.image=bpy.data.images.load(os.path.abspath(os.path.join(AQUI,'..','datos_hdri',n))); m=t.nodes.new('ShaderNodeMapping'); c=t.nodes.new('ShaderNodeTexCoord'); m.inputs['Rotation'].default_value=(0,0,math.radians(rot)); t.links.new(c.outputs['Generated'],m.inputs[0]); t.links.new(m.outputs[0],e.inputs[0]); t.links.new(e.outputs[0],t.nodes['Background'].inputs[0]); t.nodes['Background'].inputs[1].default_value=f
Z0=154.35
if TOMA=='medir':
    b=busto(); bpy.context.view_layer.update(); D=[]; M=Matrix.Translation((PD,YP,Z0))@Matrix.Rotation(math.radians(CANT),4,'Z')
    for p in contorno(1,.03):
        o=M@Vector((p.x,-2.6,p.z)); h,q,_,_=b.ray_cast(o,Vector((0,1,0)),distance=9); D.append((2.6-(q-o).length) if h else -1.6)
    D=[max(-1.6,min(1.75,x)) for x in D]
    for _ in range(14): D=[(D[a-1]+2*D[a]+D[(a+1)%240])/4 for a in range(240)]
    json.dump(D,open(os.path.join(AQUI,'cara2.json'),'w')); print('CARA',[round(x,2) for x in D[::15]]); sys.exit()
EXPO=.35
if TOMA in('abiertas','cerradas','perfil2'):
    b=busto(); g=armar(TOMA!='abiertas',sello=TOMA!='abiertas'); g.location=(0,0,Z0)
    hdri('konigsallee.jpg',110,.45); luz('a',(-60,-66,200),(0,-12,151),46,36000,(1,.93,.84)); luz('b',(56,20,180),(0,-10,150),34,22000,(1,.96,.92)); tarjeta((70,-95,190),(0,-16,154),130,70,1.6); [setattr(o,'visible_glossy',False) for o in S.objects if o.type=='LIGHT']
    malla('pared',[(-500,700,-300),(900,-100,-300),(900,-100,900),(-500,700,900)] if TOMA=='perfil2' else [(-900,300,-300),(900,300,-300),(900,300,900),(-900,300,900)],[(0,1,2,3)],mat('pared',(.34,.30,.26),.9)); luz('pp',(90,60,260),(60,280,150),60,200000,(1,.95,.88))
    camara(*(((-60,-66,157.5),(0,-10.2,153.2),88) if TOMA=='perfil2' else ((-22,-94,156),(0,-10,153),96)))
elif TOMA=='hero':
    g=armar(False,sello=False); g.location=(0,12.5,2.72); g.rotation_euler=(math.radians(-1),0,math.radians(27)); ciclorama((.52,.44,.37),70)
    luz('a',(-24,-10,30),(0,2,2),14,5600,(1,.95,.88)); luz('c',(8,38,26),(0,4,2),16,5200,(1,.97,.93)); tarjeta((38,-9,13),(0,0,3),46,34,7); tarjeta((4,-46,16),(0,0,3),50,26,2); camara((-18,-33,10),(2.6,2.6,1.9),58,9,(4,-1,2.8)); EXPO=.3
elif TOMA=='piezas':
    g=armar(False,explota=.62,solo=1,sello=True); g.location=(-PD,13.6,5.5); ciclorama((.30,.25,.22),60,-3)
    luz('a',(-14,-6,30),(0,0,5),16,4600,(1,.95,.9)); luz('b',(26,10,14),(0,0,5),14,4200,(.85,.93,1),26); tarjeta((26,-34,13),(0,0,5),40,34,4); tarjeta((-34,28,14),(0,0,5),44,40,4); camara((-28,-16,12.5),(.9,-.4,6.2),84)
[setattr(o,'visible_glossy',False) for o in S.objects if o.type=='LIGHT' and TOMA in('abiertas','cerradas','perfil2')]
exec(s[s.index("S.render.engine='CYCLES'"):])

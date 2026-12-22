# Gafas "Nada" y su base. 1 unidad = 1 cm. blender -b -P nada.py -- toma muestras ancho alto
import bpy, sys, math, os
from mathutils import Vector, Matrix
A=sys.argv[sys.argv.index('--')+1:]; TOMA=A[0]; MUE=int(A[1]); W=int(A[2]); H=int(A[3])
AQUI=os.path.dirname(os.path.abspath(__file__)); SAL=os.path.join(AQUI,'..','imagenes')
bpy.ops.wm.read_factory_settings(use_empty=True)
S=bpy.context.scene
def nodo(m,t): return m.node_tree.nodes.new(t)
def mat(n,color,rug=.5,metal=0,**k):
    m=bpy.data.materials.new(n); m.use_nodes=True; b=m.node_tree.nodes['Principled BSDF']
    b.inputs['Base Color'].default_value=(*color,1); b.inputs['Roughness'].default_value=rug; b.inputs['Metallic'].default_value=metal
    for q,v in k.items(): b.inputs[q.replace('_',' ')].default_value=v
    return m
HUESO=mat('hueso',(.80,.765,.70),.42,Subsurface_Weight=.12,Subsurface_Scale=.1)
HUESO.node_tree.nodes['Principled BSDF'].inputs['Subsurface Radius'].default_value=(.3,.2,.12)
SILI=mat('silicona',(.045,.047,.05),.62)
NEGRO=mat('negro',(.008,.009,.011),.12,Coat_Weight=1.0)
TIT=mat('titanio',(.55,.52,.48),.28,1)
RETRO=mat('retro',(.9,.9,.9),.2,1)
FILTRO=mat('filtro',(.012,.014,.022),.035,Coat_Weight=1.0,Specular_IOR_Level=.9)
def vidrio(n,c,r=.0,alfa=.25):
    m=mat(n,c,r); b=m.node_tree.nodes['Principled BSDF']; b.inputs['Transmission Weight'].default_value=1; b.inputs['IOR'].default_value=1.49; return m
def dicro(m,fuerza=1.,trans=0.):
    """espejo de interferencia: el color del reflejo cambia con el angulo, como en un filtro de tres bandas"""
    t=m.node_tree; b=t.nodes['Principled BSDF']; out=t.nodes['Material Output']
    lw=nodo(m,'ShaderNodeLayerWeight'); lw.inputs['Blend'].default_value=.42
    r=nodo(m,'ShaderNodeValToRGB'); e=r.color_ramp.elements
    e[0].position=0; e[0].color=(.80,.12,.34,1); e[1].position=1; e[1].color=(.95,.80,.45,1)
    for p,c in ((.22,(.78,.20,.20,1)),(.42,(.75,.42,.10,1)),(.62,(.15,.50,.36,1)),(.8,(.10,.38,.62,1))):
        x=e.new(p); x.color=c
    g=nodo(m,'ShaderNodeBsdfGlossy'); g.inputs['Roughness'].default_value=.03
    mx=nodo(m,'ShaderNodeMixShader'); mx.inputs[0].default_value=.62*fuerza
    t.links.new(lw.outputs['Facing'],r.inputs[0]); t.links.new(r.outputs[0],g.inputs['Color'])
    t.links.new(b.outputs[0],mx.inputs[1]); t.links.new(g.outputs[0],mx.inputs[2]); t.links.new(mx.outputs[0],out.inputs['Surface'])
dicro(FILTRO)
V_DIF=vidrio('difusor',(.93,.96,1),.28); V_HOE=vidrio('hoe',(.96,1,.97),.0); V_POL=vidrio('polar',(.55,.56,.60),.02); V_VEN=vidrio('ventana',(1,1,1),0)
dicro(V_HOE,.55)

def contorno(lado,dentro=0.,n=240):
    """forma del lente vista de frente; lado=+1 ojo derecho del dibujo"""
    P=[]
    for i in range(n):
        a=2*math.pi*i/n; c,s=math.cos(a),math.sin(a); e=2/2.55
        x=math.copysign(abs(c)**e,c)*2.50; z=math.copysign(abs(s)**e,s)*2.20
        z+= .12*(x/2.5)*(z>0)*(z/2.2)          # esquina de afuera apenas mas alta
        x-= .30*max(0,-z/2.2)*max(0,-x/2.5)*-1  # sisa para la nariz
        P.append(Vector((x,0,z)))
    if dentro:
        Q=[]
        for i,p in enumerate(P):
            t=(P[(i+1)%n]-P[i-1]).normalized(); nrm=Vector((-t.z,0,t.x)); Q.append(p+nrm*dentro)
        P=Q
    return [Vector((p.x*lado,0,p.z)) for p in P]
def liga(o,padre=None):
    S.collection.objects.link(o)
    if padre: o.parent=padre
    return o
def malla(n,v,f,m,suave=True,sub=0,padre=None):
    me=bpy.data.meshes.new(n); me.from_pydata([tuple(q) for q in v],[],f); me.validate(); me.update()
    o=bpy.data.objects.new(n,me); me.materials.append(m); liga(o,padre)
    if suave: 
        for p in me.polygons: p.use_smooth=True
    bpy.context.view_layer.objects.active=o; o.select_set(True)
    bpy.ops.object.mode_set(mode='EDIT'); bpy.ops.mesh.select_all(action='SELECT'); bpy.ops.mesh.normals_make_consistent(inside=False); bpy.ops.object.mode_set(mode='OBJECT'); o.select_set(False)
    if sub: q=o.modifiers.new('s','SUBSURF'); q.levels=q.render_levels=sub
    return o
def anillos(n,A,m,cerrar=True,**k):
    """une anillos de igual cantidad de puntos"""
    N=len(A[0]); v=[p for a in A for p in a]; f=[]; M=len(A)
    for j in range(M if cerrar else M-1):
        for i in range(N):
            a,b=j*N,((j+1)%M)*N; f.append((a+i,a+(i+1)%N,b+(i+1)%N,b+i))
    return malla(n,v,f,m,**k)
COMBA=.045
def placa(n,lado,dentro,y,esp,m,padre):
    """lamina apenas combada hacia afuera"""
    c=contorno(lado,dentro); N=len(c); b=.02
    def cara(yy,ks): return [[Vector((p.x*k,yy-COMBA*(5.2-(p.x*p.x+p.z*p.z)*k*k),p.z*k)) for p in c] for k in ks]
    ks=[.04]+[q/12 for q in range(1,12)]+[.985]
    A=cara(y,ks)+[[Vector((p.x*.998,q.y+b,p.z*.998)) for p,q in zip(c,cara(y,[1])[0])],[Vector((p.x*.998,q.y+esp-b,p.z*.998)) for p,q in zip(c,cara(y,[1])[0])]]+cara(y+esp,ks[::-1])
    v=[p for a in A for p in a]; M=len(A)
    f=[(j*N+i,j*N+(i+1)%N,(j+1)*N+(i+1)%N,(j+1)*N+i) for j in range(M-1) for i in range(N)]+[tuple(range(N)),tuple(range((M-1)*N,M*N))]
    return malla(n,v,f,m,padre=padre)
def barrido(n,pts,sec,m,sub=2,padre=None):
    """barre una seccion elipsoidal (ancho,alto) por puntos"""
    v=[];f=[];K=16
    for i,p in enumerate(pts):
        t=(pts[min(i+1,len(pts)-1)]-pts[max(i-1,0)]).normalized(); lado=t.cross(Vector((0,0,1)))
        if lado.length<.2: lado=Vector((1,0,0))
        lado.normalize(); up=lado.cross(t).normalized(); w,h=sec[i]
        for k in range(K):
            a=2*math.pi*k/K; e=2/3.2; c,s=math.cos(a),math.sin(a)
            v.append(p+lado*(math.copysign(abs(c)**e,c)*w/2)+up*(math.copysign(abs(s)**e,s)*h/2))
    for i in range(len(pts)-1):
        for k in range(K): f.append((i*K+k,i*K+(k+1)%K,(i+1)*K+(k+1)%K,(i+1)*K+k))
    f+=[tuple(range(K)),tuple(range((len(pts)-1)*K,len(pts)*K))]
    return malla(n,v,f,m,sub=sub,padre=padre)
def suave(P,n=40):
    """Catmull-Rom"""
    R=[];P=[P[0]*2-P[1]]+P+[P[-1]*2-P[-2]]
    for i in range(1,len(P)-2):
        for j in range(n//(len(P)-3)):
            t=j/(n//(len(P)-3)); a,b,c,d=P[i-1:i+3]
            R.append(.5*((2*b)+(c-a)*t+(2*a-5*b+4*c-d)*t*t+(3*b-a-3*c+d)*t**3))
    return R+[P[-2]]
PD=3.12
import json
FCARA=os.path.join(AQUI,'cara.json'); CARA=json.load(open(FCARA)) if os.path.exists(FCARA) else None
def gafas(explota=0.):
    raiz=bpy.data.objects.new('gafas',None); liga(raiz)
    for L in (1,-1):
        ojo=bpy.data.objects.new('ojo',None); liga(ojo,raiz); ojo.location=(PD*L,0,0); ojo.rotation_euler=(0,0,math.radians(-5*L))
        # y negativo = afuera (hacia la base), positivo = cara
        d=lambda C,y:[p+Vector((0,y,0)) for p in C]
        o,i=(-.10,.10)
        aro=[d(contorno(L,.045),-.045),d(contorno(L,-.01),-.05),d(contorno(L,-.055),.0),d(contorno(L,-.10),.30),d(contorno(L,-.13),.62),d(contorno(L,-.11),.80),d(contorno(L,-.03),.86),d(contorno(L,.09),.84),d(contorno(L,.10),.78),d(contorno(L,.10),.10),d(contorno(L,.07),.0)]
        ar=anillos('aro',aro,HUESO,padre=ojo)
        E=explota
        placa('filtro',L,.055,.0-E*3.4,.07,FILTRO,ojo)
        if E:
            placa('difusor',L,.11,.10-E*2.3,.05,V_DIF,ojo); placa('polar',L,.11,.45-E*1.45,.04,V_POL,ojo); placa('hoe',L,.11,.70-E*.75,.05,V_HOE,ojo)
        placa('ventana',L,.11,.88+E*.9,.06,V_VEN if E else NEGRO,ojo)
        # sello de silicona, sigue la cara: mas hondo hacia la sien
        fondo=CARA if CARA else [.9]*240
        def piel(dentro,q,k):
            """q=0 contra el aro, q=1 contra la piel"""
            return [p+Vector((0,.82+yE+(fondo[a]+k-.82)*q,0)) for a,p in enumerate(contorno(L,dentro))]
        yE=E*2.0
        s=[piel(.02,0,0),piel(-.04,.12,0),piel(-.06,.5,0),piel(-.07,.85,0),piel(-.03,1,.02),piel(.05,1,.03),piel(.12,.9,0),piel(.13,.5,0),piel(.11,0,0)]
        anillos('sello',s,SILI,padre=ojo)
        # tres marcas que la base mira
        for a in (.62,2.45,4.75):
            C=contorno(L,0.02); p=C[int(a/(2*math.pi)*len(C))%len(C)]
            bpy.ops.mesh.primitive_uv_sphere_add(radius=.045,segments=24,ring_count=12); q=bpy.context.object; q.scale=(1,.35,1); q.location=p+Vector((0,-.03,0)); q.data.materials.append(RETRO); q.parent=ojo; bpy.ops.object.shade_smooth()
        # patilla
        x0=PD*L+2.60*L
        P=suave([Vector((x0-.20*L,.34,.95)),Vector((x0+.12*L,.55,.97)),Vector((x0+.42*L,1.5,.98)),Vector((x0+1.35*L,5,.98)),Vector((x0+2.02*L,8.8,1.02)),Vector((x0+2.22*L,11.0,.98)),Vector((x0+2.20*L,12.9,-.05)),Vector((x0+1.98*L,13.9,-2.3))],84)
        n=len(P); sec=[(.17-.05*min(1,3*i/n),.62-.30*min(1,2.2*i/n)+.08*max(0,(i/n-.75)*4)) for i in range(n)]
        barrido('patilla',P,sec,HUESO,1,raiz)
        T=[Vector((x0+.02*L,.46,z)) for z in (.70,.80,1.16,1.26)]
        barrido('bisagra',T,[(.12,.12)]*4,TIT,1,raiz)
    B=suave([Vector((-.86,.36,.62)),Vector((-.52,.27,.80)),Vector((0,.24,.87)),Vector((.52,.27,.80)),Vector((.86,.36,.62))],32)
    barrido('puente',B,[(.42,.30+.16*abs(2*k/(len(B)-1)-1)**2) for k in range(len(B))],HUESO,1,raiz)
    return raiz
def cilindro(r,h,z,m,bisel=.15,padre=None,loc=(0,0)):
    bpy.ops.mesh.primitive_cylinder_add(radius=r,depth=h,vertices=160,location=(*loc,z)); o=bpy.context.object; o.data.materials.append(m)
    b=o.modifiers.new('b','BEVEL'); b.width=bisel; b.segments=8; bpy.ops.object.shade_auto_smooth(angle=.6)
    if padre:o.parent=padre
    return o
def base(alt=40.):
    r=bpy.data.objects.new('base',None); liga(r)
    cilindro(6.2,1.7,.85,HUESO,.55,r); cilindro(1.0,.35,1.78,TIT,.08,r)
    P=[Vector((0,0,1.7+(alt-3.2)*q/20)) for q in range(21)]
    barrido('tallo',P,[(.62,.62)]*len(P),TIT,1,r)
    cab=bpy.data.objects.new('cabeza',None); liga(cab,r); cab.location=(0,0,alt)
    # capsula
    def aro(y,k,n=128,a=5.2,b=2.35):
        R=[]
        for i in range(n):
            t=2*math.pi*i/n; c,s=math.cos(t),math.sin(t); e=2/3.6
            R.append(Vector((math.copysign(abs(c)**e,c)*(a-k),y,math.copysign(abs(s)**e,s)*(b-k))))
        return R
    prof=[(-1.75,.95),(-1.75,.62)]+[(-1.75*max(0,math.cos(q))**.8 if q<math.pi/2 else 2.1*abs(math.cos(q))**.62,.62*(1-math.sin(q)) if q<math.pi/2 else 1.35*(1-math.sin(q)**.75)) for q in [math.pi*k/36 for k in range(1,35)]]+[(2.1,1.6)]
    A=[aro(y,k) for y,k in prof]; N=128; v=[p for a in A for p in a]
    f=[(j*N+i,j*N+(i+1)%N,(j+1)*N+(i+1)%N,(j+1)*N+i) for j in range(len(A)-1) for i in range(N)]+[tuple(range(N)),tuple(range((len(A)-1)*N,len(A)*N))]
    malla('capsula',v,f,HUESO,padre=cab)
    for x in (-3.1,3.1):
        for rr,yy,h,m in ((1.62,-1.78,.16,TIT),(1.47,-1.84,.12,NEGRO),(1.28,-1.87,.10,LENTE)):
            o=cilindro(rr,h,0,m,.04,cab); o.rotation_euler=(math.pi/2,0,0); o.location=(x,yy,0)
    for z,rr in ((.55,.34),(-.45,.20)):
        o=cilindro(rr,.12,0,NEGRO,.03,cab); o.rotation_euler=(math.pi/2,0,0); o.location=(0,-1.80,z)
    return r
LENTE=mat('lente',(.004,.006,.012),.02,Coat_Weight=1.0); dicro(LENTE,.5)
def luz(n,loc,mira,tam,w,col=(1,1,1),tamy=None):
    d=bpy.data.lights.new(n,'AREA'); d.energy=w; d.size=tam; d.color=col
    if tamy: d.shape='RECTANGLE'; d.size_y=tamy
    o=bpy.data.objects.new(n,d); liga(o); o.location=loc; o.rotation_euler=(Vector(mira)-Vector(loc)).to_track_quat('-Z','Y').to_euler(); return o
def camara(loc,mira,mm,f=None,foco=None):
    c=bpy.data.cameras.new('c'); c.lens=mm; c.clip_end=5000; o=bpy.data.objects.new('c',c); liga(o); o.location=loc; o.rotation_euler=(Vector(mira)-Vector(loc)).to_track_quat('-Z','Y').to_euler(); S.camera=o
    if f: c.dof.use_dof=True; c.dof.aperture_fstop=f; c.dof.focus_distance=(Vector(foco or mira)-Vector(loc)).length
def ciclorama(col,y=40,z=0,rug=.85):
    m=mat('fondo',col,rug); v=[];f=[]
    per=[(-120,0)]+[(y-14+14*math.sin(a),14-14*math.cos(a)) for a in [math.pi/2*i/20 for i in range(21)]]+[(y,500)]
    for yy,zz in per: v+=[(-900,yy,zz+z),(900,yy,zz+z)]
    f=[(2*i,2*i+1,2*i+3,2*i+2) for i in range(len(per)-1)]; malla('fondo',v,f,m)
def mundo(c,w):
    k=bpy.data.worlds.new('w'); S.world=k; k.use_nodes=True; k.node_tree.nodes['Background'].inputs[0].default_value=(*c,1); k.node_tree.nodes['Background'].inputs[1].default_value=w
mundo((.8,.86,.95),.18)
def haz(a,b,ra,cont,m):
    """luz que viaja de la base al lente"""
    n=len(cont); d=(b-a).normalized(); u=d.cross(Vector((0,0,1))).normalized(); w=u.cross(d)
    A=[]
    for k in range(25):
        t=k/24; fila=[]
        for i,p in enumerate(cont):
            an=math.atan2((p-b).dot(w),(p-b).dot(u)); q=a+u*math.cos(an)*ra+w*math.sin(an)*ra; fila.append(q.lerp(p,t))
        A.append(fila)
    v=[p for f in A for p in f]; f=[(j*n+i,j*n+(i+1)%n,(j+1)*n+(i+1)%n,(j+1)*n+i) for j in range(24) for i in range(n)]
    return malla('haz',v,f,m)
def mat_haz(col,fz):
    m=bpy.data.materials.new('haz'); m.use_nodes=True; t=m.node_tree; o=t.nodes['Material Output']
    e=nodo(m,'ShaderNodeEmission'); e.inputs[0].default_value=(*col,1); tr=nodo(m,'ShaderNodeBsdfTransparent'); ad=nodo(m,'ShaderNodeAddShader')
    lw=nodo(m,'ShaderNodeLayerWeight'); inv=nodo(m,'ShaderNodeMath'); inv.operation='MULTIPLY_ADD'; inv.inputs[1].default_value=-fz; inv.inputs[2].default_value=fz
    t.links.new(lw.outputs['Facing'],inv.inputs[0]); t.links.new(inv.outputs[0],e.inputs[1]); t.links.new(e.outputs[0],ad.inputs[0]); t.links.new(tr.outputs[0],ad.inputs[1]); t.links.new(ad.outputs[0],o.inputs['Surface']); return m
def busto():
    import addon_utils, bmesh
    addon_utils.enable('bl_ext.user_default.mpfb'); antes=set(bpy.data.objects); bpy.ops.mpfb.create_human()
    o=bpy.context.object; me=bpy.data.meshes.new_from_object(o.evaluated_get(bpy.context.evaluated_depsgraph_get()))
    vg={g.name:g.index for g in o.vertex_groups}; gi=vg['body']; ojos=(vg['helper-l-eye'],vg['helper-r-eye'])
    guarda={v.index for v in o.data.vertices if any(g.group==gi or g.group in ojos for g in v.groups)}
    esc=o.matrix_world.copy()
    for q in set(bpy.data.objects)-antes: bpy.data.objects.remove(q)
    bm=bmesh.new(); bm.from_mesh(me); bm.verts.ensure_lookup_table()
    bmesh.ops.delete(bm,geom=[v for v in bm.verts if v.index not in guarda],context='VERTS')
    bmesh.ops.scale(bm,vec=(100,100,100),verts=bm.verts)
    n=bpy.data.meshes.new('busto'); bm.to_mesh(n); b=bpy.data.objects.new('busto',n); liga(b); n.materials.clear(); n.materials.append(ARCI)
    for p in n.polygons: p.use_smooth=True; p.material_index=0
    q=b.modifiers.new('s','SUBSURF'); q.levels=q.render_levels=2; bpy.context.view_layer.update()
    n2=bpy.data.meshes.new_from_object(b.evaluated_get(bpy.context.evaluated_depsgraph_get())); b.modifiers.clear(); b.data=n2
    bm=bmesh.new(); bm.from_mesh(n2)
    for co,no in (((0,-3,140.2),(0,.42,-1)),):
        g=bm.verts[:]+bm.edges[:]+bm.faces[:]; R=bmesh.ops.bisect_plane(bm,geom=g,plane_co=co,plane_no=Vector(no).normalized(),clear_outer=True)
        E=[e for e in R['geom_cut'] if isinstance(e,bmesh.types.BMEdge)]
        for c in bmesh.ops.holes_fill(bm,edges=E,sides=0)['faces']: c.smooth=False
        for e in E: e.smooth=False
    bm.to_mesh(n2); return b
def tarjeta(loc,mira,an,al,fz,col=(1,1,1)):
    """pantalla de estudio con borde difuso"""
    me=bpy.data.meshes.new('t'); me.from_pydata([(-an/2,-al/2,0),(an/2,-al/2,0),(an/2,al/2,0),(-an/2,al/2,0)],[],[(0,1,2,3)]); o=bpy.data.objects.new('tarjeta',me); liga(o)
    o.location=loc; o.rotation_euler=(Vector(mira)-Vector(loc)).to_track_quat('Z','Y').to_euler()
    m=bpy.data.materials.new('t'); m.use_nodes=True; t=m.node_tree; me.materials.append(m)
    tc=nodo(m,'ShaderNodeTexCoord'); mp=nodo(m,'ShaderNodeMapping'); mp.inputs['Location'].default_value=(-1,-1,0); mp.inputs['Scale'].default_value=(2,2,0)
    g=nodo(m,'ShaderNodeTexGradient'); g.gradient_type='SPHERICAL'; ra=nodo(m,'ShaderNodeValToRGB'); ra.color_ramp.interpolation='EASE'; ra.color_ramp.elements[1].position=.75
    e=nodo(m,'ShaderNodeEmission'); e.inputs[0].default_value=(*col,1); mu=nodo(m,'ShaderNodeMath'); mu.operation='MULTIPLY'; mu.inputs[1].default_value=fz
    tr=nodo(m,'ShaderNodeBsdfTransparent'); ad=nodo(m,'ShaderNodeAddShader')
    L=t.links.new; L(tc.outputs['Generated'],mp.inputs[0]); L(mp.outputs[0],g.inputs[0]); L(g.outputs[0],ra.inputs[0]); L(ra.outputs[0],mu.inputs[0]); L(mu.outputs[0],e.inputs[1]); L(e.outputs[0],ad.inputs[0]); L(tr.outputs[0],ad.inputs[1]); L(ad.outputs[0],t.nodes['Material Output'].inputs['Surface'])
    o.visible_camera=False; return o
ARCI=mat('arcilla',(.33,.315,.295),.7)
MESA=mat('mesa',(.085,.06,.045),.38)
def puestas(g): g.location=(0,YG,154.35)
YG=-16.25
EXPO=.55
if TOMA=='medir':
    b=busto(); bpy.context.view_layer.update(); D=[]
    M=Matrix.Translation((PD,YG,154.35))@Matrix.Rotation(math.radians(-5),4,'Z')
    for p in contorno(1,.03):
        o=M@p; h,q,_,_=b.ray_cast(o,Vector((0,1,0)),distance=9); D.append(min(4.2,(q.y-o.y)+p.y) if h else 4.2)
    D=[max(.92,x) for x in D]
    for _ in range(14): D=[(D[a-1]+2*D[a]+D[(a+1)%240])/4 for a in range(240)]
    json.dump(D,open(FCARA,'w')); print('CARA',[round(x,2) for x in D[::15]]); sys.exit()
if TOMA=='portada':
    g=gafas(); g.location=(0,0,2.62); g.rotation_euler=(math.radians(-1.0),0,math.radians(27))
    ciclorama((.30,.335,.30),70)
    luz('a',(-24,-10,30),(0,2,2),14,5200,(1,.95,.88)); luz('c',(8,38,26),(0,4,2),16,4600,(1,.97,.93))
    tarjeta((38,-9,13),(0,0,3),46,34,9,(1,.97,.94)); tarjeta((4,-46,16),(0,0,3),50,26,2.2)
    camara((-19,-39,11),(-1.6,3.4,1.7),58,8,(-1.5,-1,2.8))
elif TOMA=='capas':
    g=gafas(1.)
    for o in list(S.objects):
        if o.name.startswith(('patilla','bisagra','puente')): bpy.data.objects.remove(o)
    for o in [q for q in S.objects if q.name.startswith('ojo')][1:]:
        for h in list(o.children): bpy.data.objects.remove(h)
    g.location=(-PD,1.0,5.5); ciclorama((.10,.115,.12),90,-3)
    luz('a',(-14,-6,30),(0,0,5),16,4600,(1,.95,.9)); luz('b',(26,10,14),(0,0,5),14,4200,(.85,.93,1),26)
    tarjeta((26,-34,13),(0,0,5),40,34,5,(1,.97,.94)); tarjeta((-34,28,14),(0,0,5),44,40,4); luz('d',(-30,-30,10),(0,0,5),18,1500)
    camara((-24,-14.5,12),(0,-.55,5.3),80)
elif TOMA in('uso','perfil','frente'):
    b=busto(); g=gafas(); puestas(g)
    if TOMA=='uso':
        alt=33; zb=154.35; k=base(alt); k.location=(0,YG-60,zb-alt); k.rotation_euler=(0,0,math.pi)
        bpy.context.view_layer.update()
        ojos=[o for o in S.objects if o.name.startswith('ojo')]; M=mat_haz((1,.80,.58),.045)
        for o in ojos:
            L=1 if o.location.x>0 else -1; C=[o.matrix_world@p for p in contorno(L,.1)]; c=sum(C,Vector())/len(C)
            haz(Vector((3.1*L,YG-60+1.9,zb)),c,1.25,C,M)
        bpy.ops.mesh.primitive_cube_add(size=1,location=(40,YG-60-24,zb-alt-1.5)); t=bpy.context.object; t.scale=(190,100,3); bpy.ops.object.transform_apply(location=False,rotation=False); t.data.materials.append(MESA); q=t.modifiers.new('b','BEVEL'); q.width=.5; q.segments=5
        me=mat('pared',(.075,.092,.092),.9); malla('pared',[(170,-400,-100),(170,400,-100),(170,400,400),(170,-400,400)],[(0,1,2,3)],me)
        luz('a',(-70,-60,225),(0,-16,150),44,60000,(1,.94,.86)); luz('b',(60,40,200),(0,-10,150),30,42000,(.82,.91,1)); luz('p',(90,-60,250),(170,-40,130),40,60000,(1,.93,.85)); tarjeta((-60,-120,170),(0,-20,152),90,70,1.6)
        camara((-150,-50,163),(0,-42.5,142.5),52)
    elif TOMA=='perfil':
        malla('pared',[(-500,700,-300),(900,-100,-300),(900,-100,900),(-500,700,900)] if TOMA=='perfil' else [(-900,300,-300),(900,300,-300),(900,300,900),(-900,300,900)],[(0,1,2,3)],mat('pared',(.17,.19,.18),.9)); luz('pp',(90,60,260) if TOMA=='perfil' else (60,60,240),(120,250,140) if TOMA=='perfil' else (0,300,150),60,260000,(1,.95,.88))
        luz('a',(-46,-60,200),(0,-12,152),36,26000,(1,.94,.86)); luz('b',(40,40,185),(0,-10,150),30,26000,(.82,.91,1)); tarjeta((40,-90,160),(0,-16,154),80,60,4); tarjeta((-90,-70,150),(0,-12,150),70,70,1.4)
        camara((-60,-66,157.5),(0,-9.6,153.2),92)
    else:
        malla('pared',[(-500,700,-300),(900,-100,-300),(900,-100,900),(-500,700,900)] if TOMA=='perfil' else [(-900,300,-300),(900,300,-300),(900,300,900),(-900,300,900)],[(0,1,2,3)],mat('pared',(.17,.19,.18),.9)); luz('pp',(90,60,260) if TOMA=='perfil' else (60,60,240),(120,250,140) if TOMA=='perfil' else (0,300,150),60,260000,(1,.95,.88))
        luz('a',(-40,-60,200),(0,-12,152),36,24000,(1,.94,.86)); luz('b',(44,30,185),(0,-10,150),30,24000,(.82,.91,1)); tarjeta((60,-95,170),(0,-16,154),90,60,4)
        camara((14,-96,156),(0,-9,152.8),98)
elif TOMA=='base':
    b=base(33); ciclorama((.30,.335,.30),90)
    luz('a',(-40,-30,70),(0,0,22),24,16000,(1,.94,.87)); tarjeta((50,-60,40),(0,0,28),60,60,4,(.9,.95,1)); luz('c',(0,45,60),(0,0,24),30,12000)
    camara((-34,-92,33),(0,0,19.2),56,11,(-1,-2,33))
S.render.engine='CYCLES'; C=S.cycles; C.samples=MUE; C.use_denoising=True; C.denoiser='OPENIMAGEDENOISE'; C.max_bounces=14; C.transmission_bounces=12; C.caustics_refractive=False; C.caustics_reflective=False
p=bpy.context.preferences.addons['cycles'].preferences; p.compute_device_type='OPTIX'; p.get_devices()
for d in p.devices: d.use=d.type=='OPTIX'
C.device='GPU'
S.render.resolution_x=W; S.render.resolution_y=H; S.view_settings.exposure=EXPO; S.view_settings.view_transform='AgX'; S.view_settings.look='AgX - Medium High Contrast'
S.render.filepath=os.path.abspath(os.path.join(SAL,TOMA+'.png')); bpy.ops.render.render(write_still=True)
bpy.ops.wm.save_as_mainfile(filepath=os.path.abspath(os.path.join(AQUI,TOMA+'.blend')))

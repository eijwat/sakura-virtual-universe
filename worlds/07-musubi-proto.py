import sys, math
def mulberry(a):
    def r():
        nonlocal a
        a = (a + 0x6D2B79F5) & 0xFFFFFFFF
        t = a
        t = ((t ^ (t >> 15)) * (t | 1)) & 0xFFFFFFFF
        t ^= (t + (((t ^ (t >> 7)) * (t | 61)) & 0xFFFFFFFF)) & 0xFFFFFFFF
        return ((t ^ (t >> 14)) & 0xFFFFFFFF) / 4294967296
    return r
seed=int(sys.argv[1]); T_END=int(sys.argv[2])
P=dict(W=120.0,T=0.1,KICK=0.01,CS=4.0,MINL=40,CONS=1)
for a in sys.argv[4:]:
    k,v=a.split('='); P[k]=float(v)
W=P['W'];TEN=P['T'];KICK=P['KICK'];CS=P['CS'];MINL=int(P['MINL']);CONS=int(P['CONS'])
SIZES=[int(v) for v in sys.argv[3].split(',')]
H=W/2; C=int(W/CS)
rnd=mulberry(seed)
x=[];y=[];vx=[];vy=[];nx=[];pv=[]
for n in SIZES:
    ox=rnd()*W; oy=rnd()*W; base=len(x)
    spin=1.0 if rnd()<0.5 else -1.0
    dvx=(rnd()*2-1)*P.get('DRIFT',0.1); dvy=(rnd()*2-1)*P.get('DRIFT',0.1)
    t=math.pi/n; t=t*(1+t*t/3); c=(1-t*t)/(1+t*t); sn=2*t/(1+t*t)
    r=n/(2*math.pi); px=r; py=0.0
    w=spin*math.sqrt(TEN)*math.sqrt((px*c-py*sn-px)**2+(px*sn+py*c-py)**2)/r
    for i in range(n):
        x.append((ox+px)%W); y.append((oy+py)%W)
        vx.append(-py*w+dvx+(rnd()*2-1)*KICK); vy.append(px*w+dvy+(rnd()*2-1)*KICK)
        nx.append(base+(i+1)%n); pv.append(base+(i-1)%n)
        px,py=px*c-py*sn,px*sn+py*c
N=len(x)
def wrap(d):
    if d>H: return d-W
    if d<-H: return d+W
    return d
def energy():
    e=0
    for i in range(N):
        j=nx[i]; dx=wrap(x[j]-x[i]); dy=wrap(y[j]-y[i])
        e+=0.5*(vx[i]**2+vy[i]**2)+0.5*TEN*(dx*dx+dy*dy)
    return e
ROUGH=[]
def loops():
    ROUGH.clear()
    seen=[False]*N; out=[]
    for i in range(N):
        if seen[i]: continue
        c=0; j=i; per=0; ux=0.0;uy=0.0;sx=0.0;sy=0.0;sxx=0.0
        while not seen[j]:
            seen[j]=True; c+=1; k=nx[j]; dx=wrap(x[k]-x[j]); dy=wrap(y[k]-y[j]); per+=math.hypot(dx,dy)
            sx+=ux; sy+=uy; sxx+=ux*ux+uy*uy; ux+=dx; uy+=dy; j=k
        rg=math.sqrt(max(1e-9,sxx/c-(sx/c)**2-(sy/c)**2))
        ROUGH.append((c,per/(2*math.pi*rg)))
        out.append(c)
    return out
def kick():
    fx=[0.0]*N; fy=[0.0]*N
    for i in range(N):
        p=pv[i]; q=nx[i]
        fx[i]=0.5*TEN*(wrap(x[p]-x[i])+wrap(x[q]-x[i])); fy[i]=0.5*TEN*(wrap(y[p]-y[i])+wrap(y[q]-y[i]))
    for i in range(N):
        vx[i]+=fx[i]; vy[i]+=fy[i]
rec=skipE=skipS=0
def try_reconnect(i,j):
    global rec,skipE,skipS
    a=i; a2=nx[i]; b=j; b2=nx[j]
    if a2==b or b2==a or a==b: return
    # coordinates relative to a
    ax2=wrap(x[a2]-x[a]); ay2=wrap(y[a2]-y[a])
    bx=wrap(x[b]-x[a]); by=wrap(y[b]-y[a])
    bx2=bx+wrap(x[b2]-x[b]); by2=by+wrap(y[b2]-y[b])
    d1=ax2*by-ay2*bx; d2=ax2*by2-ay2*bx2
    if not ((d1>0 and d2<0) or (d1<0 and d2>0)): return
    ex=bx2-bx; ey=by2-by
    d3=ex*(0-by)-ey*(0-bx); d4=ex*(ay2-by)-ey*(ax2-bx)
    if not ((d3>0 and d4<0) or (d3<0 and d4>0)): return
    # loop sizes
    k=1; j2=a2; found=-1
    while True:
        if j2==b: found=k
        j2=nx[j2]
        if j2==a2: break
        k+=1
    if found>=0 and (found<MINL or k-found<MINL): skipS+=1; return
    if CONS:
        uold=ax2*ax2+ay2*ay2+ex*ex+ey*ey
        unew=bx2*bx2+by2*by2+(ax2-bx)**2+(ay2-by)**2
        dU=0.5*TEN*(uold-unew)
        cx=(vx[a]+vx[a2]+vx[b]+vx[b2])/4; cy=(vy[a]+vy[a2]+vy[b]+vy[b2])/4
        kr=0.5*sum((vx[q]-cx)**2+(vy[q]-cy)**2 for q in (a,a2,b,b2))
        if kr<=0 or kr+dU<0: skipE+=1; return
        s=math.sqrt((kr+dU)/kr)
        for q in (a,a2,b,b2): vx[q]=cx+s*(vx[q]-cx); vy[q]=cy+s*(vy[q]-cy)
    nx[a]=b2; pv[b2]=a; nx[b]=a2; pv[a2]=b; rec+=1
for t in range(T_END+1):
    kick()
    for i in range(N):
        x[i]=(x[i]+vx[i])%W; y[i]=(y[i]+vy[i])%W
    kick()
    cells={}
    for i in range(N):
        j=nx[i]; x0=x[i]; y0=y[i]; x1=x0+wrap(x[j]-x0); y1=y0+wrap(y[j]-y0)
        for cy in range(int(math.floor(min(y0,y1)/CS)),int(math.floor(max(y0,y1)/CS))+1):
            for cx in range(int(math.floor(min(x0,x1)/CS)),int(math.floor(max(x0,x1)/CS))+1):
                cells.setdefault((cx%C,cy%C),[]).append(i)
    for lst in cells.values():
        L=len(lst)
        for u in range(L):
            for v in range(u+1,L):
                try_reconnect(lst[u],lst[v])
    if t%250==0:
        ls=sorted(loops(),reverse=True)
        seg=[math.hypot(wrap(x[nx[i]]-x[i]),wrap(y[nx[i]]-y[i])) for i in range(N)]
        print(t,"loops",len(ls),"top",ls[:5],"tri",sum(1 for v in ls if v==3),"E %.2f"%energy(),"rec",rec,"skipE",skipE,"skipS",skipS,"rough %.2f"%(sum(c*r for c,r in ROUGH)/N),"seg mean/max %.2f %.1f"%(sum(seg)/N,max(seg)),flush=True); rec=skipE=skipS=0

# Modori (cosmo 25) prototype — same laws as worlds/25-modori.html, at a quarter of the size (W=64, 20x20 particles; pass W=128 SIDE=40 for the page's size)
# python3 worlds/25-modori-proto.py <seed int> <ticks> [W=64 SIDE=20 REP=500 BACK=0 G=0.005 A=0.3 S0=1.0 V0=0.01]
# places are whole numbers (65536 steps to a unit); next = 2*now - before + round(force). BACK=1 then runs the same number of ticks backward
#   and prints whether every particle is exactly where it was born.
# output per REP ticks: ke = mean kinetic energy; vmax = fastest particle (units per tick); clusters (particles within 1.3 of each other), the biggest, singles;
#   S = disorder over 8x8 squares (0 one place, 1 even). (Python rounds halves to even, the page rounds them up: the two differ in rare last steps.)
import sys,math
seed=int(sys.argv[1]);T=int(sys.argv[2])
P=dict(W=64,SIDE=20,R=3,REP=500,BACK=0);F=dict(G=0.005,A=0.3,S0=1.0,V0=0.01,BETA=1/3)
for a in sys.argv[3:]:
    k,v=a.split('=')
    if k in P: P[k]=int(v)
    else: F[k]=float(v)
W=P['W'];SIDE=P['SIDE'];N=SIDE*SIDE;R=P['R'];SC=65536;WS=W*SC;G=F['G'];A=F['A'];BETA=F['BETA'];GC=W//R
def mulberry(a):
    a&=0xffffffff
    def r():
        nonlocal a
        a=(a+0x6D2B79F5)&0xffffffff
        t=a
        t=((t^(t>>15))*(t|1))&0xffffffff
        t^=(t+(((t^(t>>7))*(t|61))&0xffffffff))&0xffffffff
        return ((t^(t>>14))&0xffffffff)/4294967296.0
    return r
rnd=mulberry(seed)
o=(W-SIDE*F['S0'])/2
X=[int((o+(i%SIDE+0.5)*F['S0'])*SC) for i in range(N)];Y=[int((o+(i//SIDE+0.5)*F['S0'])*SC) for i in range(N)]
PX=[(X[i]-int((rnd()*2-1)*F['V0']*SC))%WS for i in range(N)];PY=[(Y[i]-int((rnd()*2-1)*F['V0']*SC))%WS for i in range(N)]
X0=X[:];Y0=Y[:];PX0=PX[:];PY0=PY[:]
HW=WS//2;CW=WS/GC
def nbrs():
    cells=[[] for _ in range(GC*GC)]
    for i in range(N): cells[min(GC-1,int(Y[i]/CW))*GC+min(GC-1,int(X[i]/CW))].append(i)
    return cells
def step():
    global X,Y,PX,PY
    cells=nbrs();NX=[0]*N;NY=[0]*N;pe=0.0
    for i in range(N):
        cx=min(GC-1,int(X[i]/CW));cy=min(GC-1,int(Y[i]/CW));fx=fy=0.0
        for oy in (-1,0,1):
            for ox in (-1,0,1):
                for j in cells[(cy+oy)%GC*GC+(cx+ox)%GC]:
                    if j==i: continue
                    dx=X[j]-X[i];dy=Y[j]-Y[i]
                    if dx>HW: dx-=WS
                    elif dx<-HW: dx+=WS
                    if dy>HW: dy-=WS
                    elif dy<-HW: dy+=WS
                    dx/=SC;dy/=SC;d2=dx*dx+dy*dy
                    if d2>=R*R or d2==0: continue
                    d=math.sqrt(d2);q=d/R
                    if q<BETA: f=G*(q/BETA-1)
                    else: f=G*A*(1-abs(2*q-1-BETA)/(1-BETA))
                    fx+=f*dx/d;fy+=f*dy/d
        NX[i]=(2*X[i]-PX[i]+round(fx*SC))%WS;NY[i]=(2*Y[i]-PY[i]+round(fy*SC))%WS
    PX,PY,X,Y=X,Y,NX,NY
def stats():
    ke=0;vm=0
    for i in range(N):
        vx=(X[i]-PX[i]+HW)%WS-HW;vy=(Y[i]-PY[i]+HW)%WS-HW
        v2=(vx*vx+vy*vy)/SC/SC;ke+=v2/2;vm=max(vm,v2)
    # clusters within 1.3
    cells=nbrs();par=list(range(N))
    def find(a):
        while par[a]!=a: par[a]=par[par[a]];a=par[a]
        return a
    nb=0
    for i in range(N):
        cx=min(GC-1,int(X[i]/CW));cy=min(GC-1,int(Y[i]/CW))
        for oy in (-1,0,1):
            for ox in (-1,0,1):
                for j in cells[(cy+oy)%GC*GC+(cx+ox)%GC]:
                    if j<=i: continue
                    dx=(X[j]-X[i]+HW)%WS-HW;dy=(Y[j]-Y[i]+HW)%WS-HW
                    if dx*dx+dy*dy<(1.3*SC)**2: par[find(i)]=find(j);nb+=1
    sz={}
    for i in range(N): r=find(i);sz[r]=sz.get(r,0)+1
    v=sorted(sz.values(),reverse=True)
    # coarse entropy on 8x8 blocks
    occ=[0]*64
    for i in range(N): occ[min(7,int(Y[i]*8/WS))*8+min(7,int(X[i]*8/WS))]+=1
    S=-sum(c/N*math.log(c/N) for c in occ if c)/math.log(64)
    return 'ke %.5f vmax %.2f clusters %d big %s single %d S %.2f'%(ke/N,math.sqrt(vm),len(v),v[:4],sum(1 for x in v if x==1),S)
for t in range(1,T+1):
    step()
    if t%P['REP']==0: print(t,stats(),flush=True)
if P['BACK']:
    X,PX=PX,X;Y,PY=PY,Y
    for t in range(T): step()
    X,PX=PX,X;Y,PY=PY,Y
    print('back: exact' if (X,Y,PX,PY)==(X0,Y0,PX0,PY0) else 'back: DIFFERENT')

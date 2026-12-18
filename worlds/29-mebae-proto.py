# Mebae (cosmo 29) prototype — same laws as worlds/29-mebae.html, at a quarter of the area (W=125, N=1250, same density)
# python3 worlds/29-mebae-proto.py <seed int> <ticks> [REP=500 N=1250 W=125 R=5 V=0.67 TB=0.15 FLIP=1]
# TB = tangent of half the turning angle; FLIP=0 leaves out the half turn
# output per REP ticks: particles by neighbour count (<5, <10, <15, <25, 25+); the largest count;
#   cells = groups of 8 or more particles with 15+ neighbours linked within 3, and their sizes (touching cells count as one)
import sys,math
seed=int(sys.argv[1]);T=int(sys.argv[2])
P=dict(W=125,N=1250,R=5,REP=500,FLIP=1)
F=dict(V=0.67,TB=0.15)
for a in sys.argv[3:]:
    k,v=a.split('=')
    if k in P: P[k]=int(v)
    else: F[k]=float(v)
W=P['W'];N=P['N'];R=P['R'];V=F['V'];tb=F['TB']
C=(1-tb*tb)/(1+tb*tb);S=2*tb/(1+tb*tb)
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
X=[rnd()*W for _ in range(N)];Y=[rnd()*W for _ in range(N)]
HX=[0.0]*N;HY=[0.0]*N
for i in range(N):
    while 1:
        a=rnd()*2-1;b=rnd()*2-1;q=a*a+b*b
        if 0.01<q<1: break
    q=math.sqrt(q);HX[i]=a/q;HY[i]=b/q
GC=W//R;NB=[0]*N
for t in range(1,T+1):
    cells=[[] for _ in range(GC*GC)]
    for i in range(N): cells[int(Y[i]/R)%GC*GC+int(X[i]/R)%GC].append(i)
    NH=[0.0]*N;NK=[0.0]*N
    for i in range(N):
        cx=int(X[i]/R)%GC;cy=int(Y[i]/R)%GC;xi=X[i];yi=Y[i];hx=HX[i];hy=HY[i];L=0;Rr=0
        for oy in (-1,0,1):
            for ox in (-1,0,1):
                for j in cells[(cy+oy)%GC*GC+(cx+ox)%GC]:
                    if j==i: continue
                    dx=X[j]-xi;dy=Y[j]-yi
                    if dx>W/2: dx-=W
                    elif dx<-W/2: dx+=W
                    if dy>W/2: dy-=W
                    elif dy<-W/2: dy+=W
                    if dx*dx+dy*dy<R*R:
                        cr=hx*dy-hy*dx
                        if cr>0: L+=1
                        elif cr<0: Rr+=1
        n=L+Rr;NB[i]=n
        if P['FLIP']: hx=-hx;hy=-hy
        s=-S if Rr>L else (S if L>Rr else 0)
        if s:
            for _ in range(n): hx,hy=hx*C-hy*s,hx*s+hy*C
        q=math.sqrt(hx*hx+hy*hy);NH[i]=hx/q;NK[i]=hy/q
    HX=NH;HY=NK
    for i in range(N):
        X[i]=(X[i]+HX[i]*V)%W;Y[i]=(Y[i]+HY[i]*V)%W
    if t%P['REP']==0:
        h=[0]*5
        for n in NB: h[0 if n<5 else 1 if n<10 else 2 if n<15 else 3 if n<25 else 4]+=1
        # clusters of particles with n>=15, linked within 3
        idx=[i for i in range(N) if NB[i]>=15];par={i:i for i in idx}
        def f(a):
            while par[a]!=a: par[a]=par[par[a]];a=par[a]
            return a
        for a in idx:
            for b in idx:
                if b<=a: continue
                dx=abs(X[a]-X[b]);dy=abs(Y[a]-Y[b]);dx=min(dx,W-dx);dy=min(dy,W-dy)
                if dx*dx+dy*dy<9: par[f(a)]=f(b)
        sz={}
        for a in idx: sz[f(a)]=sz.get(f(a),0)+1
        big=sorted([v for v in sz.values() if v>=8],reverse=True)
        print(t,'N<5,10,15,25,+',h,'max',max(NB),'cells',len(big),big[:12],flush=True)

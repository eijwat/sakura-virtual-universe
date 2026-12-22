# 35 Ori — prototype (same size as the page)
# usage: python3 35-ori-proto.py <seed int> <ticks> [L=30 SEEDS=16 RF=3 DV=-2 ORD=1 REP=500 LAY=0]
#   DV  : a link flips when (links of the two it faces) - (links of the two it joins) == DV
#   ORD : 1 = longest-rested link first, 0 = index order
#   LAY : sweeps per tick of the drawing layout (not a law); reports triangles drawn inside out
#         then the mean and longest drawn link and the repeating tile, once the tile's shape has settled too (v2)
# output every REP ticks: flips, candidates this tick, sum of (links-6)^2, points without six links,
#   counts by number of links, farthest point and mean distance from point 0 (in links),
#   share of links unchanged since the last report, links flipped in the period, [inverted triangles]
import sys
from collections import deque
seed=int(sys.argv[1]); T=int(sys.argv[2])
P=dict(L=30,REP=500,SEEDS=16,RF=3,DV=-2,ORD=1,LAY=0)
for a in sys.argv[3:]:
    k,v=a.split('='); P[k]=int(v)
L=P['L'];N=L*L
def mul(s):
    def r():
        nonlocal s
        s=(s+0x6D2B79F5)&0xffffffff; t=s
        t=((t^(t>>15))*(t|1))&0xffffffff
        t^=(t+(((t^(t>>7))*(t|61))&0xffffffff))&0xffffffff
        return ((t^(t>>14))&0xffffffff)/4294967296
    return r
rnd=mul(seed)
org=[];nxt=[];twin=[];vhe=[0]*N;deg=[6]*N
def V(x,y): return (y%L)*L+(x%L)
mp={}
for y in range(L):
    for x in range(L):
        for tri in ((V(x,y),V(x+1,y),V(x+1,y+1)),(V(x,y),V(x+1,y+1),V(x,y+1))):
            b=len(org)
            for k in range(3):
                org.append(tri[k]);nxt.append(b+(k+1)%3);twin.append(-1)
                mp[(tri[k],tri[(k+1)%3])]=b+k; vhe[tri[k]]=b+k
for (a,b),e in mp.items(): twin[e]=mp[(b,a)]
PX=[float(v%L) for v in range(N)];PY=[float(v//L) for v in range(N)]
wx=[0]*len(org);wy=[0]*len(org)
for (a,b),e in mp.items():
    dx=(b%L)-(a%L);dy=(b//L)-(a//L)
    wx[e]=1 if dx<-1 else (-1 if dx>1 else 0); wy[e]=1 if dy<-1 else (-1 if dy>1 else 0)
def relax(k,om=1.5):
    for _ in range(k):
        for v in range(N):
            h=vhe[v];h0=h;sx=sy=0.0;n=0
            while True:
                w=org[twin[h]];sx+=PX[w]+wx[h]*L;sy+=PY[w]+wy[h]*L;n+=1
                h=nxt[twin[h]]
                if h==h0:break
            PX[v]+=om*(sx/n-PX[v]);PY[v]+=om*(sy/n-PY[v])
def shape():
    a=b=c=0.0;D=[]
    for e in edges:
        du=PX[org[twin[e]]]+wx[e]*L-PX[org[e]];dv=PY[org[twin[e]]]+wy[e]*L-PY[org[e]]
        a+=du*du;b+=du*dv;c+=dv*dv;D.append((du,dv))
    k=0.8660254037844386/(a*c-b*b)**0.5
    g11=k*c;g12=-k*b;g22=k*a
    p1x=g11**0.5;p2x=g12/p1x;p2y=(g22-p2x*p2x)**0.5
    ls=[(((du*p1x+dv*p2x)**2+(dv*p2y)**2)**0.5) for du,dv in D]
    # reduce tile basis
    q=[L*p1x,0.0,L*p2x,L*p2y]
    for _ in range(100):
        n1=q[0]**2+q[1]**2;n2=q[2]**2+q[3]**2
        if n1>n2: q=[q[2],q[3],q[0],q[1]];continue
        m=round((q[0]*q[2]+q[1]*q[3])/n1)
        if m==0:break
        q[2]-=m*q[0];q[3]-=m*q[1]
    return 'len mean %.2f max %.2f  tile %.1f,%.1f %.1f,%.1f'%(sum(ls)/E,max(ls),q[0],q[1],q[2],q[3])
def inverted():
    bad=0
    for h in range(0,len(org)):
        h1=nxt[h];h2=nxt[h1]
        if h<h1 and h<h2:
            ax=PX[org[h1]]+wx[h]*L-PX[org[h]];ay=PY[org[h1]]+wy[h]*L-PY[org[h]]
            bx=-(PX[org[h]]+wx[h2]*L-PX[org[h2]]);by=-(PY[org[h]]+wy[h2]*L-PY[org[h2]])
            if ax*by-ay*bx<=0: bad+=1
    return bad
H=len(org); edges=[e for e in range(H) if e<twin[e]]; E=len(edges)
hot=[0]*N
def adj(c,d):
    h=vhe[c];h0=h
    while True:
        if org[nxt[h]]==d: return True
        h=nxt[twin[h]]
        if h==h0: return False
def quad(e):
    t=twin[e];return org[e],org[t],org[nxt[nxt[e]]],org[nxt[nxt[t]]]
def flip(e):
    t=twin[e];en=nxt[e];ep=nxt[en];tn=nxt[t];tp=nxt[tn]
    a=org[e];b=org[t];c=org[ep];d=org[tp]
    if vhe[a]==e: vhe[a]=tn
    if vhe[b]==t: vhe[b]=en
    nx_=wx[tp]+wx[en];ny_=wy[tp]+wy[en]
    wx[e]=nx_;wy[e]=ny_;wx[t]=-nx_;wy[t]=-ny_
    org[e]=d;org[t]=c
    nxt[e]=ep;nxt[ep]=tn;nxt[tn]=e
    nxt[t]=tp;nxt[tp]=en;nxt[en]=t
    deg[a]-=1;deg[b]-=1;deg[c]+=1;deg[d]+=1
def can(a,b,c,d): return deg[a]>3 and deg[b]>3 and c!=d and not adj(c,d)
for i in range(P['SEEDS']):
    while True:
        e=edges[int(rnd()*E)]
        a,b,c,d=quad(e)
        if can(a,b,c,d): flip(e);break
def bfs(s):
    D=[-1]*N;D[s]=0;q=deque([s]);tot=0;mx=0
    while q:
        v=q.popleft();h=vhe[v];h0=h
        while True:
            w=org[twin[h]]
            if D[w]<0: D[w]=D[v]+1;tot+=D[w];mx=D[w];q.append(w)
            h=nxt[twin[h]]
            if h==h0:break
    return mx,tot/(N-1)
def links(): return set((min(org[e],org[twin[e]]),max(org[e],org[twin[e]])) for e in edges)

RF=P['RF'];DV=P['DV'];last=[-10**9]*H
prev=links();fl=0;mark=[0]*N;sites=set();fp=0
print('tick flips cands energy non6 deg3 4 5 7 8 9+ ecc mean same sitesflipped')
for tick in range(1,T+1):
    cs=[]
    for e in edges:
        if tick-last[e]<=RF: continue
        a,b,c,d=quad(e)
        if deg[c]+deg[d]-deg[a]-deg[b]==DV and can(a,b,c,d): cs.append(e)
    if P['ORD']: cs.sort(key=lambda e:(last[e],e))
    nc=len(cs)
    for e in cs:
        a,b,c,d=quad(e)
        if mark[a]==tick or mark[b]==tick or mark[c]==tick or mark[d]==tick: continue
        flip(e);last[e]=tick;fl+=1;sites.add(e)
        mark[a]=mark[b]=mark[c]=mark[d]=tick
    if P['LAY']: relax(P['LAY'])
    if tick%P['REP']==0:
        hs=[0]*40
        for v in range(N): hs[min(deg[v],39)]+=1
        cur=links();mx,mn=bfs(0)
        print(tick,fl,nc,sum((x-6)**2 for x in deg),N-hs[6],hs[3],hs[4],hs[5],hs[7],hs[8],sum(hs[9:]),mx,'%.2f'%mn,'%.2f'%(len(cur&prev)/E),len(sites),inverted() if P['LAY'] else '', shape())
        prev=cur;fl=0;sites=set()

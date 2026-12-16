# Awase (cosmo 22) prototype — same laws as worlds/22-awase.html, at a quarter of the area (W=100, N=600, same density)
# python3 worlds/22-awase-proto.py <seed int> <ticks> [REP=500 META=1 NC=45 W=100 N=600 ...]
# m = the commonest kind within reach (of equals, the lower). META chooses the kind whose share sets how kind a is drawn to kind b:
#   1 = a+b+m (the page), 0 = a+b (Kagami), 2 = m*a+b, 4 = (m+1)*a+b (discarded)
# output per REP ticks: mean speed; mean neighbours within reach; |a| = mean strength of the law in force;
#   turn = share of particles that changed 25x25 block or kind count since the last report (0 frozen, 1 all new);
#   trans = transmutations; kinds = particles of each kind; m = particles whose commonest kind is each kind; occ = fewest and most particles in a block
import sys,math
seed=int(sys.argv[1]);T=int(sys.argv[2])
P=dict(W=100,N=600,K=6,R=10,REP=500,MAP=1,NC=45,SELF=1,META=1)
F=dict(BETA=0.3,MU=0.9,G=0.03,GAIN=1.0)
for a in sys.argv[3:]:
    k,v=a.split('=')
    if k in P: P[k]=int(v)
    else: F[k]=float(v)
W=P['W'];N=P['N'];K=P['K'];R=P['R'];REP=P['REP'];BETA=F['BETA'];MU=F['MU'];G=F['G']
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
X=[rnd()*W for _ in range(N)];Y=[rnd()*W for _ in range(N)];KD=[int(rnd()*K) for _ in range(N)]
VX=[0.0]*N;VY=[0.0]*N;HEAT=[0.0]*N
GC=W//R
def cmap(a,b):
    m=P['MAP']
    if m==0: return (2*a+b)%K
    if m==1: return (a+b)%K
    if m==2: return (b-a)%K
    if m==3: return (a+2*b)%K
    if m==5: return (2*b-a)%K
    return (3*a+b+1)%K
prev=None;trans=0
def blocks():
    B=4;v=[[0]*K for _ in range(B*B)]
    for i in range(N): v[int(Y[i]*B/W)*B+int(X[i]*B/W)][KD[i]]+=1
    return v
for t in range(1,T+1):
    cells=[[] for _ in range(GC*GC)]
    for i in range(N): cells[int(Y[i]/R)%GC*GC+int(X[i]/R)%GC].append(i)
    nbr=[[] for _ in range(N)]
    for i in range(N):
        cx=int(X[i]/R)%GC;cy=int(Y[i]/R)%GC;xi=X[i];yi=Y[i];l=nbr[i]
        for oy in (-1,0,1):
            for ox in (-1,0,1):
                for j in cells[(cy+oy)%GC*GC+(cx+ox)%GC]:
                    if j==i: continue
                    dx=X[j]-xi;dy=Y[j]-yi
                    if dx>W/2: dx-=W
                    elif dx<-W/2: dx+=W
                    if dy>W/2: dy-=W
                    elif dy<-W/2: dy+=W
                    d2=dx*dx+dy*dy
                    if d2<R*R and d2>0: l.append((j,dx,dy,math.sqrt(d2)))
    amean=0;an=0;nmean=0;MC=[0]*K;MM=[0]*N
    FX=[0.0]*N;FY=[0.0]*N
    for i in range(N):
        l=nbr[i];cnt=[0]*K
        if P['SELF']: cnt[KD[i]]=1
        for j,_,_,_ in l: cnt[KD[j]]+=1
        tot=sum(cnt);nmean+=len(l)
        if not l: continue
        a=KD[i];law=[]
        m=0
        for c in range(1,K):
            if cnt[c]>cnt[m]: m=c
        MC[m]+=1;MM[i]=m
        mt=P['META']
        for b in range(K):
            if mt==0: c=cmap(a,b)
            elif mt==1: c=(a+b+m)%K
            elif mt==2: c=(m*a+b)%K
            elif mt==3: c=(a+m*b)%K
            elif mt==4: c=((m+1)*a+b)%K
            v=F['GAIN']*(K*cnt[c]/tot-1)
            law.append(1 if v>1 else (-1 if v<-1 else v))
        fx=fy=0
        for j,dx,dy,d in l:
            q=d/R
            if q<BETA: f=q/BETA-1
            else:
                f=law[KD[j]]*(1-abs(2*q-1-BETA)/(1-BETA));amean+=abs(law[KD[j]]);an+=1
            fx+=f*dx/d;fy+=f*dy/d
        FX[i]=fx;FY[i]=fy
        if P['NC']:
            if len(l)>P['NC']: HEAT[i]+=0.01
            else: HEAT[i]=max(0,HEAT[i]-0.005)
    sp=0
    for i in range(N):
        VX[i]=VX[i]*MU+FX[i]*G;VY[i]=VY[i]*MU+FY[i]*G
        X[i]=(X[i]+VX[i])%W;Y[i]=(Y[i]+VY[i])%W
        sp+=math.sqrt(VX[i]**2+VY[i]**2)
        if HEAT[i]>=1: HEAT[i]=0;KD[i]=(KD[i]+1)%K;trans+=1
    if t%REP==0:
        b=blocks();cor=''
        if prev:
            d=sum(abs(b[k][c]-prev[k][c]) for k in range(16) for c in range(K))/(2*N)
            cor='turn %.2f'%d
        prev=b
        kc=[KD.count(c) for c in range(K)]
        occ=[sum(v) for v in b]
        print(t,'speed %.3f'%(sp/N),'nbr %.1f'%(nmean/N),'|a| %.2f'%(amean/max(1,an)),cor,'trans',trans,'kinds',kc,'m',MC,'occ',min(occ),max(occ),flush=True);trans=0

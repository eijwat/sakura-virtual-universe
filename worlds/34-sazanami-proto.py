# 34 Sazanami prototype: particles that strike a wave surface every PER ticks and are pushed by its slope
# usage: python3 34-sazanami-proto.py <seed int> <ticks> [M=64 N=40 G=2 CAP=0.4 TWO=1 GAM=0.01 K=0.002 PER=8 MU=0.95 REP=500 SYNC=0]
#   defaults are the page (same size). TWO=0: one kind only. CAP=0: no speed limit, momentum with v=u/sqrt(1+u2/c2). SYNC=1: clocks in step.
# output every REP ticks: cl = groups (links < 3), top = largest groups, pol = |mean velocity| / mean speed |
#   tick, speed (10th percentile / median / max), nearest-neighbour distance (min/median/max),
#   particles with a neighbour within 4, kept = same nearest neighbour as at the previous report,
#   disp = displacement since the previous report (median/max, on the torus), hrms = rms height.
import sys, math
P=dict(M=64,N=40,C=0.5,GAM=0.01,PER=8,A=1.0,G=2.0,MU=0.95,REP=500,TWO=1,SYNC=0,CAP=0.4,K=0.002)
seed=int(sys.argv[1]); T=int(sys.argv[2])
for a in sys.argv[3:]:
    k,v=a.split('='); P[k]=type(P[k])(v)
M=P['M'];N=P['N'];C2=P['C']**2;GAM=P['GAM'];PER=P['PER'];A=P['A'];G=P['G'];MU=P['MU'];REP=P['REP'];TWO=P['TWO']
MM=M*M;CAP=P['CAP']
def mulberry(a):
    def f():
        nonlocal a
        a=(a+0x6D2B79F5)&0xFFFFFFFF; t=a
        t=((t^(t>>15))*(t|1))&0xFFFFFFFF
        t^=(t+(((t^(t>>7))*(t|61))&0xFFFFFFFF))&0xFFFFFFFF
        return ((t^(t>>14))&0xFFFFFFFF)/4294967296
    return f
rnd=mulberry(seed)
X=[rnd()*M for i in range(N)];Y=[rnd()*M for i in range(N)]
PH=[0 if P['SYNC'] else int(rnd()*PER) for i in range(N)]
S=[(-1.0 if (TWO and i%2) else 1.0) for i in range(N)]
VX=[(rnd()-0.5)*0.02 for i in range(N)];VY=[(rnd()-0.5)*0.02 for i in range(N)]
H=[0.0]*MM;Gf=[0.0]*MM
fl=math.floor
OX=list(X);OY=list(Y);OVX=list(VX);OVY=list(VY);OLDP=[-1]*N
def dist(a,b):
    dx=abs(X[a]-X[b]);dx=min(dx,M-dx);dy=abs(Y[a]-Y[b]);dy=min(dy,M-dy);return math.sqrt(dx*dx+dy*dy)
def report(t):
    global OX,OY,OVX,OVY,OLDP
    sp=sorted(math.sqrt((VX[i]**2+VY[i]**2)/((1+(VX[i]**2+VY[i]**2)/C2) if CAP==0 else 1)) for i in range(N))
    nn=[];part=[]
    for i in range(N):
        b=1e9;bi=-1
        for j in range(N):
            if i!=j:
                d=dist(i,j)
                if d<b:b=d;bi=j
        nn.append(b);part.append(bi if b<4 else -1)
    kept=sum(1 for u,v in zip(part,OLDP) if u>=0 and u==v);OLDP=part
    nns=sorted(nn)
    disp=[]
    for i in range(N):
        dx=abs(X[i]-OX[i]);dx=min(dx,M-dx);dy=abs(Y[i]-OY[i]);dy=min(dy,M-dy);disp.append(math.sqrt(dx*dx+dy*dy))
    disp.sort()
    hr=math.sqrt(sum(h*h for h in H)/MM)
    par=list(range(N))
    def fd(a):
        while par[a]!=a: par[a]=par[par[a]];a=par[a]
        return a
    for i in range(N):
        for j in range(i+1,N):
            if dist(i,j)<3: par[fd(i)]=fd(j)
    cs={}
    for i in range(N): cs[fd(i)]=cs.get(fd(i),0)+1
    sz=sorted(cs.values(),reverse=True)
    mvx=sum(VX)/N;mvy=sum(VY)/N
    print('cl %d top %s'%(len(sz),sz[:4]),'pol %.2f'%(math.sqrt(mvx*mvx+mvy*mvy)/(sum(math.sqrt(VX[i]**2+VY[i]**2) for i in range(N))/N+1e-12)),end=' | ')
    print(t,'sp %.3f/%.3f/%.3f'%(sp[N//10],sp[N//2],sp[-1]),'nn %.1f/%.1f/%.1f'%(nns[0],nns[N//2],nns[-1]),'near<4 %d kept %d'%(sum(1 for d in nn if d<4),kept),'disp %.1f/%.1f'%(disp[N//2],disp[-1]),'hrms %.3f'%hr,flush=True)
    OX=list(X);OY=list(Y)
for t in range(1,T+1):
    for i in range(N):
        if (t+PH[i])%PER==0:
            x=X[i];y=Y[i];ix=fl(x);iy=fl(y);fx=x-ix;fy=y-iy
            i0=ix%M;i1=(ix+1)%M;j0=iy%M;j1=(iy+1)%M
            # slope of H at the four nodes (central differences), bilinear
            def gx(a,b): return 0.5*(H[b*M+(a+1)%M]-H[b*M+(a-1)%M])
            def gy(a,b): return 0.5*(H[((b+1)%M)*M+a]-H[((b-1)%M)*M+a])
            w0=(1-fx)*(1-fy);w1=fx*(1-fy);w2=(1-fx)*fy;w3=fx*fy
            sx=w0*gx(i0,j0)+w1*gx(i1,j0)+w2*gx(i0,j1)+w3*gx(i1,j1)
            sy=w0*gy(i0,j0)+w1*gy(i1,j0)+w2*gy(i0,j1)+w3*gy(i1,j1)
            VX[i]-=S[i]*G*sx;VY[i]-=S[i]*G*sy
            a=-S[i]*A
            Gf[j0*M+i0]+=a*w0;Gf[j0*M+i1]+=a*w1;Gf[j1*M+i0]+=a*w2;Gf[j1*M+i1]+=a*w3
    for i in range(N):
        VX[i]*=MU;VY[i]*=MU
        if CAP>0:
            v2=VX[i]**2+VY[i]**2
            if v2>CAP*CAP:
                s=CAP/math.sqrt(v2);VX[i]*=s;VY[i]*=s
            X[i]=(X[i]+VX[i])%M;Y[i]=(Y[i]+VY[i])%M
        else:
            g=math.sqrt(1+(VX[i]**2+VY[i]**2)/C2)
            X[i]=(X[i]+VX[i]/g)%M;Y[i]=(Y[i]+VY[i]/g)%M
    for j in range(M):
        jm=j*M;jp=((j+1)%M)*M;jn=((j-1)%M)*M
        for i in range(M):
            k=jm+i
            Gf[k]=(Gf[k]+C2*(H[jm+(i+1)%M]+H[jm+(i-1)%M]+H[jp+i]+H[jn+i]-4*H[k])-P['K']*H[k])*(1-GAM)
    for k in range(MM): H[k]+=Gf[k]
    if t%REP==0: report(t)

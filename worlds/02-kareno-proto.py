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
seed=int(sys.argv[1]); T=int(sys.argv[2])
P=dict(GROW=0.05,EPS=0.01,D=0.1,BITE=0.1,MET=0.03,G=0.02,MU=0.9,REP=0.01,M=96)
for a in sys.argv[3:]:
    k,v=a.split('='); P[k]=float(v)
M=int(P['M']); GROW=P['GROW'];EPS=P['EPS'];D=P['D'];BITE=P['BITE'];MET=P['MET'];G=P['G'];MU=P['MU'];REP=P['REP']
rnd=mulberry(seed)
F=[rnd() for _ in range(M*M)]
n0=M*M//100
x=[rnd()*M for _ in range(n0)]; y=[rnd()*M for _ in range(n0)]
vx=[0.0]*n0; vy=[0.0]*n0; E=[1.0]*n0
def coarse():
    c=[0]*64
    for i in range(len(x)): c[int(y[i]*8/M)%8*8+int(x[i]*8/M)%8]+=1
    return c
def corr(a,b):
    n=len(a); ma=sum(a)/n; mb=sum(b)/n
    sa=sum((u-ma)**2 for u in a); sb=sum((u-mb)**2 for u in b)
    if sa==0 or sb==0: return 0
    return sum((a[i]-ma)*(b[i]-mb) for i in range(n))/math.sqrt(sa*sb)
snaps=[]; births=deaths=0
for t in range(T+1):
    # field
    F2=[0.0]*(M*M)
    for cy in range(M):
        up=((cy-1)%M)*M; dn=((cy+1)%M)*M; r=cy*M
        for cx in range(M):
            f=F[r+cx]
            lap=F[r+(cx-1)%M]+F[r+(cx+1)%M]+F[up+cx]+F[dn+cx]-4*f
            f2=f+GROW*(f+EPS)*(1-f)+D*0.25*lap
            F2[r+cx]=f2
    F=F2
    N=len(x)
    cells={}
    for i in range(N):
        cells.setdefault((int(x[i])%M,int(y[i])%M),[]).append(i)
    ax=[0.0]*N; ay=[0.0]*N
    for i in range(N):
        cx=int(x[i])%M; cy=int(y[i])%M
        fx=(F[cy*M+(cx+1)%M]-F[cy*M+(cx-1)%M])*0.5*G
        fy=(F[((cy+1)%M)*M+cx]-F[((cy-1)%M)*M+cx])*0.5*G
        for oy in (-1,0,1):
            for ox in (-1,0,1):
                for j in cells.get(((cx+ox)%M,(cy+oy)%M),()):
                    if j==i: continue
                    dx=x[j]-x[i]; dy=y[j]-y[i]
                    if dx>M/2: dx-=M
                    elif dx<-M/2: dx+=M
                    if dy>M/2: dy-=M
                    elif dy<-M/2: dy+=M
                    d2=dx*dx+dy*dy
                    if d2>=1 or d2==0: continue
                    d=math.sqrt(d2); f=(1-d)*REP
                    fx-=f*dx/d; fy-=f*dy/d
        ax[i]=fx; ay[i]=fy
    nx=[];ny=[];nvx=[];nvy=[];nE=[]
    for i in range(N):
        c=(int(y[i])%M)*M+int(x[i])%M
        e=F[c] if F[c]<BITE else BITE
        F[c]-=e
        en=E[i]+e-MET
        if en<=0: deaths+=1; continue
        vxi=vx[i]*MU+ax[i]; vyi=vy[i]*MU+ay[i]
        xi=(x[i]+vxi)%M; yi=(y[i]+vyi)%M
        if en>=2:
            en*=0.5; births+=1
            s=math.sqrt(vxi*vxi+vyi*vyi)
            if s>0: ox=vyi/s*0.5; oy=-vxi/s*0.5
            else: ox=0.5; oy=0.0
            nx.append((xi+ox)%M); ny.append((yi+oy)%M); nvx.append(vxi); nvy.append(vyi); nE.append(en)
        nx.append(xi); ny.append(yi); nvx.append(vxi); nvy.append(vyi); nE.append(en)
    x,y,vx,vy,E=nx,ny,nvx,nvy,nE
    if t%100==0:
        c=coarse(); snaps.append(c)
        cr=corr(c,snaps[-9]) if len(snaps)>8 else 0
        fb=[0.0]*64
        for cy in range(M):
            for cx in range(M): fb[cy*8//M*8+cx*8//M]+=F[cy*M+cx]
        fb=[v/(M*M/64) for v in fb]; fm=sum(fb)/64; fs=math.sqrt(sum((v-fm)**2 for v in fb)/64)
        occ=sum(1 for v in c if v>0)
        print(t,"pop",len(x),"food %.3f"%(sum(F)/M/M),"corr400 %.2f"%cr,"occ",occ,"foodblk min/max/sd %.2f %.2f %.2f"%(min(fb),max(fb),fs),"b/d",births,deaths,flush=True); births=deaths=0
        if not x: break

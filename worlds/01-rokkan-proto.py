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
seed=int(sys.argv[1]); NC=float(sys.argv[2]); T=int(sys.argv[3])
K=6; W=100.0; N=600; R=10.0; B=0.3; MU=0.9; G=0.03; UP=0.01; DN=0.005
rnd=mulberry(seed)
A=[[rnd()*2-1 for j in range(K)] for i in range(K)]
x=[0]*N;y=[0]*N;k=[0]*N
for i in range(N):
    x[i]=rnd()*W; y[i]=rnd()*W; k[i]=int(rnd()*K)
vx=[0.0]*N; vy=[0.0]*N; h=[0.0]*N
C=int(W/R)
tr=0
for t in range(T+1):
    cells=[[] for _ in range(C*C)]
    for i in range(N):
        cells[min(C-1,int(y[i]/R))*C+min(C-1,int(x[i]/R))].append(i)
    ax=[0.0]*N; ay=[0.0]*N; n=[0]*N
    for i in range(N):
        cx=min(C-1,int(x[i]/R)); cy=min(C-1,int(y[i]/R)); Ai=A[k[i]]
        for oy in (-1,0,1):
            for ox in (-1,0,1):
                for j in cells[((cy+oy)%C)*C+(cx+ox)%C]:
                    if j==i: continue
                    dx=x[j]-x[i]; dy=y[j]-y[i]
                    if dx>W/2: dx-=W
                    elif dx<-W/2: dx+=W
                    if dy>W/2: dy-=W
                    elif dy<-W/2: dy+=W
                    d2=dx*dx+dy*dy
                    if d2>=R*R or d2==0: continue
                    d=math.sqrt(d2); q=d/R; n[i]+=1
                    f = q/B-1 if q<B else Ai[k[j]]*(1-abs(2*q-1-B)/(1-B))
                    ax[i]+=f*dx/d; ay[i]+=f*dy/d
    sp=0
    for i in range(N):
        vx[i]=vx[i]*MU+ax[i]*G; vy[i]=vy[i]*MU+ay[i]*G
        x[i]=(x[i]+vx[i])%W; y[i]=(y[i]+vy[i])%W
        sp+=math.hypot(vx[i],vy[i])
        if n[i]>NC: h[i]+=UP
        else: h[i]=max(0,h[i]-DN)
        if h[i]>=1: h[i]=0; k[i]=(k[i]+1)%K; tr+=1
    if t%250==0:
        pop=[k.count(c) for c in range(K)]
        sn=sorted(n)
        print(t,"spd %.3f"%(sp/N),"pop",pop,"n med/90/max",sn[N//2],sn[N*9//10],sn[-1],"hot",sum(1 for v in n if v>NC),"tr",tr,flush=True); tr=0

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
P=dict(N=400,R0=100.0,MTOT=1000.0,SPIN=1.4,CONC=4,POW=4,DT=0.05,SOFT=0.3,K=0.35)
for a in sys.argv[3:]:
    k,v=a.split('='); P[k]=float(v)
N=int(P['N']);R0=P['R0'];MTOT=P['MTOT'];SPIN=P['SPIN'];DT=P['DT'];S2=P['SOFT']**2;K=P['K']
rnd=mulberry(seed)
x=[];y=[];vx=[];vy=[];m=[]
while len(x)<N:
    a=rnd()*2-1; b=rnd()*2-1
    if a*a+b*b>=1: continue
    q=math.sqrt(a*a+b*b)
    q=q**(P.get('CONC',4)-1)
    x.append(a*q*R0); y.append(b*q*R0); m.append(MTOT/N)
for i in range(N):
    r=math.sqrt(x[i]*x[i]+y[i]*y[i])
    u=r/R0
    w=SPIN*math.sqrt(MTOT*(u**(2/P.get('CONC',4)))/r)/r*(u**P.get('POW',1))
    vx.append(-y[i]*w); vy.append(x[i]*w)
def rad(mm): return K*math.sqrt(math.sqrt(mm))
def classify():
    n=len(x); big=max(range(n),key=lambda i:m[i]); out=[]
    idx=sorted(range(n),key=lambda i:-m[i])[:40]
    moons=0; planets=0
    for i in idx:
        if i==big: continue
        best=None;bd=1e99
        for j in idx:
            if m[j]<=m[i] or j==i: continue
            dx=x[j]-x[i];dy=y[j]-y[i];d=math.sqrt(dx*dx+dy*dy)
            dvx=vx[j]-vx[i];dvy=vy[j]-vy[i]
            if 0.5*(dvx*dvx+dvy*dvy)-(m[i]+m[j])/d<0 and d<bd: bd=d;best=j
        if best==big: planets+=1
        elif best is not None: moons+=1
    return planets,moons
for t in range(T+1):
    n=len(x)
    ax=[0.0]*n; ay=[0.0]*n; mw=[-1]*n; r=[rad(mm) for mm in m]
    for i in range(n):
        xi=x[i];yi=y[i];mi=m[i];ri=r[i];axi=0.0;ayi=0.0
        for j in range(i+1,n):
            dx=x[j]-xi;dy=y[j]-yi;d2=dx*dx+dy*dy
            rr=ri+r[j]
            if d2<rr*rr and mw[i]<0: mw[i]=j
            q=d2+S2; inv=1.0/(q*math.sqrt(q))
            axi+=m[j]*dx*inv; ayi+=m[j]*dy*inv
            ax[j]-=mi*dx*inv; ay[j]-=mi*dy*inv
        ax[i]+=axi; ay[i]+=ayi
    for i in range(n):
        vx[i]+=ax[i]*DT; vy[i]+=ay[i]*DT
        x[i]+=vx[i]*DT; y[i]+=vy[i]*DT
    dead=[False]*n
    for i in range(n):
        j=mw[i]
        if j<0 or dead[i] or dead[j]: continue
        mt=m[i]+m[j]
        x[i]=(x[i]*m[i]+x[j]*m[j])/mt; y[i]=(y[i]*m[i]+y[j]*m[j])/mt
        vx[i]=(vx[i]*m[i]+vx[j]*m[j])/mt; vy[i]=(vy[i]*m[i]+vy[j]*m[j])/mt
        m[i]=mt; dead[j]=True
    if any(dead):
        keep=[i for i in range(n) if not dead[i]]
        x=[x[i] for i in keep];y=[y[i] for i in keep];vx=[vx[i] for i in keep];vy=[vy[i] for i in keep];m=[m[i] for i in keep]
    if t%500==0:
        ms=sorted(m,reverse=True)
        pl,mo=classify()
        far=sum(1 for i in range(len(x)) if x[i]*x[i]+y[i]*y[i]>(3*R0)**2)
        print(t,"n",len(x),"top",[round(v,1) for v in ms[:6]],"planets",pl,"moons",mo,"far",far,flush=True)

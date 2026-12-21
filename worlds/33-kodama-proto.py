# 33 Kodama prototype: 2D Maxwell (Ex, Ey, Bz on a Yee grid) + charged particles (charge-conserving deposit)
# usage: python3 33-kodama-proto.py <seed int> <ticks> [M=48 NP=40 C=0.5 Q=0.2 U0=0.5 MP=1 MN=1 REP=500 GA=1 CORE=0 RC=1]
#   defaults are the quarter-density-matched small version; M=128 NP=280 is the page.
#   GA=0: node-averaged gather (energy grows fast; discarded). CORE: contact repulsion (not used). MP/MN: masses.
# output every REP ticks: kinetic energy, field energy (E, B), total, largest error in Gauss's law,
#   + charges with a - within 1 cell (d<1) and within 1..4, median distance to nearest -,
#   kept = pairs within 1 cell that had the same partner at the previous report, median and max speed.
import sys, math
P=dict(M=48,NP=40,C=0.5,Q=0.2,U0=0.5,MP=1.0,MN=1.0,REP=500,CORE=0.0,RC=1.0,GA=1)
seed=int(sys.argv[1]); T=int(sys.argv[2])
for a in sys.argv[3:]:
    k,v=a.split('='); P[k]=type(P[k])(v)
M=P['M'];NP=P['NP'];C=P['C'];Q=P['Q'];U0=P['U0'];REP=P['REP'];CORE=P['CORE'];RC=P['RC']
GA=P['GA'];C2=C*C; N=2*NP; MM=M*M
def mulberry(a):
    def f():
        nonlocal a
        a=(a+0x6D2B79F5)&0xFFFFFFFF; t=a
        t=((t^(t>>15))*(t|1))&0xFFFFFFFF
        t^=(t+(((t^(t>>7))*(t|61))&0xFFFFFFFF))&0xFFFFFFFF
        return ((t^(t>>14))&0xFFFFFFFF)/4294967296
    return f
rnd=mulberry(seed)
X=[0.0]*N;Y=[0.0]*N;UX=[0.0]*N;UY=[0.0]*N;QQ=[0.0]*N;MS=[0.0]*N
for p in range(NP):
    x=rnd()*M;y=rnd()*M
    while True:
        a=2*rnd()-1;b=2*rnd()-1
        if a*a+b*b<1: break
    X[2*p]=x;Y[2*p]=y;X[2*p+1]=x;Y[2*p+1]=y
    QQ[2*p]=Q;QQ[2*p+1]=-Q;MS[2*p]=P['MP'];MS[2*p+1]=P['MN']
    # equal and opposite momenta
    px=a*U0;py=b*U0
    UX[2*p]=px/MS[2*p];UY[2*p]=py/MS[2*p];UX[2*p+1]=-px/MS[2*p+1];UY[2*p+1]=-py/MS[2*p+1]
Ex=[0.0]*MM;Ey=[0.0]*MM;Bz=[0.0]*MM;Jx=[0.0]*MM;Jy=[0.0]*MM
En=[0.0]*MM;Fn=[0.0]*MM;Bn=[0.0]*MM;CE=[0.0]*MM
fl=math.floor
def dep(q,x0,y0,x1,y1):
    i=fl((x0+x1)*0.5); j=fl((y0+y1)*0.5)
    dx=x1-x0; dy=y1-y0
    fx=(x0+x1)*0.5-i; fy=(y0+y1)*0.5-j
    i0=i%M;i1=(i+1)%M;j0=j%M;j1=(j+1)%M
    Jx[j0*M+i0]+=q*dx*(1-fy); Jx[j1*M+i0]+=q*dx*fy
    Jy[j0*M+i0]+=q*dy*(1-fx); Jy[j0*M+i1]+=q*dy*fx
def depy(q,x0,y0,x1,y1):
    j0=fl(y0);j1=fl(y1)
    if j0!=j1:
        yb=j0 if j0>j1 else j1
        if y0!=yb and y1!=yb:
            xb=x0+(yb-y0)/(y1-y0)*(x1-x0)
            dep(q,x0,y0,xb,yb); dep(q,xb,yb,x1,y1); return
    dep(q,x0,y0,x1,y1)
def depx(q,x0,y0,x1,y1):
    i0=fl(x0);i1=fl(x1)
    if i0!=i1:
        xb=i0 if i0>i1 else i1
        if x0!=xb and x1!=xb:
            yb=y0+(xb-x0)/(x1-x0)*(y1-y0)
            depy(q,x0,y0,xb,yb); depy(q,xb,yb,x1,y1); return
    depy(q,x0,y0,x1,y1)
OLDP=[]
def report(t):
    ke=0.0
    for p in range(N):
        g=math.sqrt(1+(UX[p]**2+UY[p]**2)/C2); ke+=MS[p]*C2*(g-1)
    fe=sum(e*e for e in Ex)+sum(e*e for e in Ey); fb=C2*sum(b*b for b in Bz)
    # gauss error
    rho=[0.0]*MM
    for p in range(N):
        i=fl(X[p]);j=fl(Y[p]);fx=X[p]-i;fy=Y[p]-j;i0=i%M;i1=(i+1)%M;j0=j%M;j1=(j+1)%M
        rho[j0*M+i0]+=QQ[p]*(1-fx)*(1-fy);rho[j0*M+i1]+=QQ[p]*fx*(1-fy);rho[j1*M+i0]+=QQ[p]*(1-fx)*fy;rho[j1*M+i1]+=QQ[p]*fx*fy
    ge=0
    for j in range(M):
        for i in range(M):
            k=j*M+i
            d=Ex[k]-Ex[j*M+(i-1)%M]+Ey[k]-Ey[((j-1)%M)*M+i]-rho[k]
            if abs(d)>ge: ge=abs(d)
    # nearest opposite distances
    ds=[];PART=[]
    for p in range(0,N,2):
        best=1e9;bi=-1
        for r in range(1,N,2):
            dx=abs(X[p]-X[r]);dx=min(dx,M-dx);dy=abs(Y[p]-Y[r]);dy=min(dy,M-dy)
            d=dx*dx+dy*dy
            if d<best:best=d;bi=r
        ds.append(math.sqrt(best)); PART.append(bi if best<1 else -1)
    ds.sort()
    global OLDP
    same=sum(1 for u,v in zip(PART,OLDP) if u>=0 and u==v); OLDP=PART
    near=sum(1 for d in ds if d<1.0); mid=sum(1 for d in ds if 1.0<=d<4)
    vs=sorted(math.sqrt((UX[p]**2+UY[p]**2)/(1+(UX[p]**2+UY[p]**2)/C2)) for p in range(N))
    print(t,'ke %.4f fE %.4f fB %.4f tot %.4f'%(ke,fe/2,fb/2,ke+fe/2+fb/2),'gauss %.1e'%ge,'d<1 %d 1-4 %d medd %.2f'%(near,mid,ds[len(ds)//2]),'kept %d'%same,'vmed %.3f vmax %.3f'%(vs[N//2],vs[-1]),flush=True)
report(0)
for t in range(1,T+1):
    # curl E, half B
    for j in range(M):
        jm=j*M; jp=((j+1)%M)*M
        for i in range(M):
            ip=(i+1)%M
            c=Ey[jm+ip]-Ey[jm+i]-Ex[jp+i]+Ex[jm+i]
            CE[jm+i]=c; Bz[jm+i]-=0.5*c
    for j in range(M):
        jm=j*M; jn=((j-1)%M)*M
        for i in range(M):
            im=(i-1)%M
            En[jm+i]=0.5*(Ex[jm+im]+Ex[jm+i]); Fn[jm+i]=0.5*(Ey[jn+i]+Ey[jm+i])
            Bn[jm+i]=0.25*(Bz[jn+im]+Bz[jn+i]+Bz[jm+im]+Bz[jm+i])
    for k in range(MM): Jx[k]=0.0;Jy[k]=0.0
    FXc=[0.0]*N;FYc=[0.0]*N
    if CORE>0:
        for p in range(N):
            for r in range(p+1,N):
                dx=X[p]-X[r]
                if dx>M/2:dx-=M
                elif dx<-M/2:dx+=M
                if dx>RC or dx<-RC: continue
                dy=Y[p]-Y[r]
                if dy>M/2:dy-=M
                elif dy<-M/2:dy+=M
                d2=dx*dx+dy*dy
                if d2<RC*RC and d2>0:
                    d=math.sqrt(d2); f=CORE*(1-d/RC)/d
                    FXc[p]+=f*dx;FYc[p]+=f*dy;FXc[r]-=f*dx;FYc[r]-=f*dy
    for p in range(N):
        x=X[p];y=Y[p];i=fl(x);j=fl(y);fx=x-i;fy=y-j
        a=(j%M)*M+i%M;b=(j%M)*M+(i+1)%M;c=((j+1)%M)*M+i%M;d=((j+1)%M)*M+(i+1)%M
        w0=(1-fx)*(1-fy);w1=fx*(1-fy);w2=(1-fx)*fy;w3=fx*fy
        if GA:
            ex=(1-fy)*Ex[a]+fy*Ex[c]; ey=(1-fx)*Ey[a]+fx*Ey[b]
        else:
            ex=w0*En[a]+w1*En[b]+w2*En[c]+w3*En[d]
            ey=w0*Fn[a]+w1*Fn[b]+w2*Fn[c]+w3*Fn[d]
        bz=w0*Bn[a]+w1*Bn[b]+w2*Bn[c]+w3*Bn[d]
        qm=QQ[p]/MS[p]
        ux=UX[p]+0.5*(qm*ex+FXc[p]/MS[p]);uy=UY[p]+0.5*(qm*ey+FYc[p]/MS[p])
        g=math.sqrt(1+(ux*ux+uy*uy)/C2)
        tt=0.5*qm*bz/g; cc=(1-tt*tt)/(1+tt*tt); ss=2*tt/(1+tt*tt)
        vx=cc*ux+ss*uy; vy=-ss*ux+cc*uy
        ux=vx+0.5*(qm*ex+FXc[p]/MS[p]);uy=vy+0.5*(qm*ey+FYc[p]/MS[p])
        UX[p]=ux;UY[p]=uy
        g=math.sqrt(1+(ux*ux+uy*uy)/C2)
        x1=x+ux/g;y1=y+uy/g
        depx(QQ[p],x,y,x1,y1)
        X[p]=x1-fl(x1/M)*M;Y[p]=y1-fl(y1/M)*M
    for k in range(MM): Bz[k]-=0.5*CE[k]
    for j in range(M):
        jm=j*M; jn=((j-1)%M)*M
        for i in range(M):
            im=(i-1)%M;k=jm+i
            Ex[k]+=C2*(Bz[k]-Bz[jn+i])-Jx[k]
            Ey[k]+=-C2*(Bz[k]-Bz[jm+im])-Jy[k]
    if t%REP==0: report(t)

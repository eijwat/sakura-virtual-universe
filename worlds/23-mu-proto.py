# Mu (cosmo 23) prototype — same laws as worlds/23-mu.html, at a quarter of the area (M=64; pass M=128 for the page's size)
# python3 worlds/23-mu-proto.py <seed int> <ticks> [M=64 REP=500 DT=0.05 B=2 C=-1.5 EPS=0.001]
# dA/dt = A + (1 + iB) lap A - (1 + iC)|A|^2 A, explicit steps of DT
# output per REP ticks (and at 50, 100, 150, 200, 300): mean and largest brightness; vort = matter and antimatter (points the field winds round, by atan2 here; the page counts quarter-turns);
#   stay = defects found in the same cell as at the last report; corr = correlation of the brightness map with the last report
import sys,math
seed=int(sys.argv[1]);T=int(sys.argv[2])
P=dict(M=64,REP=500);F=dict(DT=0.05,B=2.0,C=-1.5,EPS=1e-3,D=1.0)
for a in sys.argv[3:]:
    k,v=a.split('=')
    if k in P: P[k]=int(v)
    else: F[k]=float(v)
M=P['M'];N=M*M;DT=F['DT'];Bc=F['B'];Cc=F['C'];D=F['D']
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
UP=[(i-M)%N for i in range(N)];DN=[(i+M)%N for i in range(N)]
LF=[i-1 if i%M else i+M-1 for i in range(N)];RT=[i+1 if (i+1)%M else i-M+1 for i in range(N)]
A=[(rnd()*2-1)*F['EPS'] for _ in range(N)];B=[(rnd()*2-1)*F['EPS'] for _ in range(N)]
def wind():
    th=[math.atan2(B[i],A[i]) for i in range(N)]
    def w(x):
        return x-2*math.pi if x>math.pi else (x+2*math.pi if x<-math.pi else x)
    s=[0]*N
    for i in range(N):
        j=RT[i];k=DN[j];l=DN[i]
        v=w(th[j]-th[i])+w(th[k]-th[j])+w(th[l]-th[k])+w(th[i]-th[l])
        if v>3: s[i]=1
        elif v<-3: s[i]=-1
    return s
prev=None;prevr=None
for t in range(1,T+1):
    NA=[0.0]*N;NB=[0.0]*N
    for i in range(N):
        a=A[i];b=B[i];r=a*a+b*b
        la=D*(A[UP[i]]+A[DN[i]]+A[LF[i]]+A[RT[i]]-4*a);lb=D*(B[UP[i]]+B[DN[i]]+B[LF[i]]+B[RT[i]]-4*b)
        NA[i]=a+DT*(a+la-Bc*lb-r*(a-Cc*b))
        NB[i]=b+DT*(b+lb+Bc*la-r*(b+Cc*a))
    A=NA;B=NB
    if t%P['REP']==0 or t in (50,100,150,200,300):
        r2=[A[i]**2+B[i]**2 for i in range(N)]
        s=wind();p=s.count(1);m=s.count(-1)
        # how many defect cells stayed (within same cell) since last report
        stay=sum(1 for i in range(N) if s[i] and prev and prev[i]==s[i])
        cor=''
        if prevr:
            ma=sum(r2)/N;mb=sum(prevr)/N
            cv=sum((r2[i]-ma)*(prevr[i]-mb) for i in range(N));va=sum((x-ma)**2 for x in r2);vb=sum((x-mb)**2 for x in prevr)
            cor='corr %.2f'%(cv/math.sqrt(va*vb+1e-30))
        prev=s;prevr=r2
        print(t,'|A|2 %.3g'%(sum(r2)/N),'max %.2f'%max(r2),'vort',p,m,'stay',stay,cor,flush=True)

# Nokori (cosmo 24) prototype — same laws as worlds/24-nokori.html, at a quarter of the area (M=64; pass M=128 for the page's size)
# python3 worlds/24-nokori-proto.py <seed int> <ticks> [M=64 REP=500 G=2.5 B=2 C=-1.5 DT=0.05 EPS=0.001]
# two fields, each: dA/dt = A + (1 + iB) lap A - (1 + iC)(|A|^2 + G|other|^2) A, explicit steps of DT
# output per REP ticks (and at 100, 200, 300): s1, s2 = mean brightness of matter and antimatter; area1 = share of cells where matter is brighter;
#   wall = neighbouring pairs of cells held by different fields; changed = cells that changed holder since the last report
import sys,math
seed=int(sys.argv[1]);T=int(sys.argv[2])
P=dict(M=64,REP=500);F=dict(DT=0.05,B=2.0,C=-1.5,EPS=1e-3,G=2.5)
for a in sys.argv[3:]:
    k,v=a.split('=')
    if k in P: P[k]=int(v)
    else: F[k]=float(v)
M=P['M'];N=M*M;DT=F['DT'];Bc=F['B'];Cc=F['C'];G=F['G']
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
X=[[(rnd()*2-1)*F['EPS'] for _ in range(N)] for _ in range(4)]  # R1 I1 R2 I2
def stepf(A,B,O):
    NA=[0.0]*N;NB=[0.0]*N
    for i in range(N):
        a=A[i];b=B[i];r=a*a+b*b+G*O[i]
        la=A[UP[i]]+A[DN[i]]+A[LF[i]]+A[RT[i]]-4*a;lb=B[UP[i]]+B[DN[i]]+B[LF[i]]+B[RT[i]]-4*b
        NA[i]=a+DT*(a+la-Bc*lb-r*(a-Cc*b))
        NB[i]=b+DT*(b+lb+Bc*la-r*(b+Cc*a))
    return NA,NB
prev=None
for t in range(1,T+1):
    r1=[X[0][i]**2+X[1][i]**2 for i in range(N)];r2=[X[2][i]**2+X[3][i]**2 for i in range(N)]
    a1,b1=stepf(X[0],X[1],r2);a2,b2=stepf(X[2],X[3],r1)
    X=[a1,b1,a2,b2]
    if t%P['REP']==0 or t in (100,200,300):
        s1=sum(r1)/N;s2=sum(r2)/N
        dom=[1 if r1[i]>r2[i] else 0 for i in range(N)]
        wall=sum(1 for i in range(N) if dom[i]!=dom[RT[i]])+sum(1 for i in range(N) if dom[i]!=dom[DN[i]])
        ch=sum(1 for i in range(N) if prev and prev[i]!=dom[i]);prev=dom
        print(t,'s1 %.3f s2 %.3f'%(s1,s2),'area1 %.3f'%(sum(dom)/N),'wall',wall,'changed',ch,flush=True)

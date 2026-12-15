# 20 Yodomi (淀み) — prototype. One wave of light; each cell's clock runs slower where the light is brighter.
# usage: python3 worlds/20-yodomi-proto.py <seed int> <ticks> [M=64 REP=1000 E0=1 G=0.5 DT=0.2 BL=4 SM=3 FIX=1 SNAP=0]
# (quarter area of the page: M=64 instead of 128)
# every REP ticks: mean brightness, brightest cell, slowest clock, spread (participation ratio),
# lumps (local maxima above 4x the mean), share of light in cells above 2x the mean,
# correlation of the brightness map with the one REP ticks earlier.
# FIX=0 leaves out the rescaling (the total then drifts up about 1% per 1000 ticks). SNAP=n prints a picture.
import sys,random,math
seed=int(sys.argv[1]);T=int(sys.argv[2])
opt=dict(M=64,REP=1000,SNAP=0,E0=1.0,G=0.5,DT=0.2,SM=3,BL=4,FIX=1)
for a in sys.argv[3:]:
    k,v=a.split('=');opt[k]=float(v)
M=int(opt['M']);N=M*M;REP=int(opt['REP']);SNAP=int(opt['SNAP']);E0=opt['E0'];G=opt['G'];DT=opt['DT'];SM=int(opt['SM']);BL=int(opt['BL']);FIX=int(opt['FIX'])
# brightness is measured in units of its mean (mean rho = 1), so G is the slowing at mean brightness
L=[i-1 if i%M else i+M-1 for i in range(N)];Rt=[i+1 if (i+1)%M else i-M+1 for i in range(N)]
U=[(i-M)%N for i in range(N)];Dn=[(i+M)%N for i in range(N)]
rr=random.Random(seed)
R=[rr.uniform(-1,1) for i in range(N)];I=[rr.uniform(-1,1) for i in range(N)]
def smooth(X): return [(X[i]*4+X[L[i]]+X[Rt[i]]+X[U[i]]+X[Dn[i]])/8 for i in range(N)]
for k in range(SM): R=smooth(R);I=smooth(I)
n0=sum(R[i]*R[i]+I[i]*I[i] for i in range(N))/N;f=1/math.sqrt(n0)
R=[x*f for x in R];I=[x*f for x in I]
prev=None
for t in range(1,T+1):
    rb=[R[i]*R[i]+I[i]*I[i] for i in range(N)]
    for k in range(BL): rb=smooth(rb)
    tau=[1/(1+G*x) for x in rb]
    s=[math.sqrt(x) for x in tau]
    A=[s[i]*I[i] for i in range(N)]
    R=[R[i]+DT*s[i]*(2*A[i]-0.5*(A[L[i]]+A[Rt[i]]+A[U[i]]+A[Dn[i]])) for i in range(N)]
    A=[s[i]*R[i] for i in range(N)]
    I=[I[i]-DT*s[i]*(2*A[i]-0.5*(A[L[i]]+A[Rt[i]]+A[U[i]]+A[Dn[i]])) for i in range(N)]
    for i in range(N):
        a=0.5*DT*E0*tau[i];d=1+a*a;c=(1-a*a)/d;z=2*a/d
        x=R[i];y=I[i];R[i]=c*x+z*y;I[i]=c*y-z*x
    if FIX:
        f=math.sqrt(N/sum(R[i]*R[i]+I[i]*I[i] for i in range(N)))
        R=[x*f for x in R];I=[x*f for x in I]
    if t%REP==0:
        rho=[R[i]*R[i]+I[i]*I[i] for i in range(N)]
        nm=sum(rho)/N;mx=max(rho);pr=sum(rho)**2/sum(x*x for x in rho)/N
        # lumps: local maxima above 4x mean
        lm=[i for i in range(N) if rho[i]>4 and all(rho[i]>=rho[j] for j in (L[i],Rt[i],U[i],Dn[i],L[U[i]],Rt[U[i]],L[Dn[i]],Rt[Dn[i]]))]
        inl=sum(x for x in rho if x>2)/sum(rho)
        mv=''
        if prev is not None:
            sa=sum(rho);c=sum(rho[i]*prev[i] for i in range(N))/math.sqrt(sum(x*x for x in rho)*sum(x*x for x in prev));mv='corr %.2f'%c
        prev=rho
        print(t,'norm %.4f'%nm,'max %.1f'%mx,'mintau %.3f'%min(tau),'spread %.3f'%pr,'lumps',len(lm),'bright share %.2f'%inl,mv)
        if SNAP and t%SNAP==0:
            for y in range(0,M,2): print(''.join(' .:-=+*#%@'[min(9,int(max(rho[y*M+x],rho[y*M+x+1])/1.5))] for x in range(0,M,1)))

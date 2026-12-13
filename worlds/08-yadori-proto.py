import math,sys
a=sys.argv
seed=int(a[1]);T=int(a[2])
o=dict(M=64,P=4,Z=0.5,A=2.0,GV=4.0,MN=50.0,DT=0.2,AR=6,BIRTH=1,COOL=0.0,SEE=0.0,EVERY=4,NB=0.5)
for s in a[3:]:
    k,v=s.split('=');o[k]=float(v)
M=int(o['M']);P=int(o['P']);Z=o['Z'];A2=o['A']**2;GV=o['GV'];MN=o['MN'];DT=o['DT'];AR=int(o['AR']);COOL=o['COOL'];SEE=o['SEE'];EVERY=int(o['EVERY'])
MM=M*M;K=P
def mulberry(a):
    def r():
        nonlocal a
        a = (a + 0x6D2B79F5) & 0xFFFFFFFF
        t = a
        t = ((t ^ (t >> 15)) * (t | 1)) & 0xFFFFFFFF
        t ^= (t + (((t ^ (t >> 7)) * (t | 61)) & 0xFFFFFFFF)) & 0xFFFFFFFF
        return ((t ^ (t >> 14)) & 0xFFFFFFFF) / 4294967296
    return r
rnd=mulberry(seed)
st=[]
for dy in range(-AR,AR+1):
    for dx in range(-AR,AR+1):
        r2=dx*dx+dy*dy
        if r2<AR*AR: st.append((dx,dy,(1-r2/(AR*AR))**2))
nm=math.sqrt(sum(v*v for _,_,v in st)); st=[(x,y,v/nm) for x,y,v in st]
R=[None]*K;I=[None]*K
def place(k,c):
    R[k]=[0.0]*MM; I[k]=[0.0]*MM
    cx=c%M; cy=c//M
    for dx,dy,v in st: R[k][((cy+dy)%M)*M+(cx+dx)%M]=v
nx=[];ny=[];nvx=[0.0]*P;nvy=[0.0]*P
for n in range(P):
    nx.append(rnd()*M);ny.append(rnd()*M)
for k in range(K):
    if o['BIRTH']==1: place(k,int(ny[k])*M+int(nx[k]))
    else: place(k,int(rnd()*MM))
HM=M/2
def wrap(d): return d-M if d>HM else (d+M if d<-HM else d)
def applyH(F,V):
    out=[0.0]*MM
    for y in range(M):
        r=y*M;u=((y-1)%M)*M;d=((y+1)%M)*M
        for x in range(M):
            c=r+x
            out[c]=-0.5*(F[r+(x-1)%M]+F[r+(x+1)%M]+F[u+x]+F[d+x]-4*F[c])+V[c]*F[c]
    return out
Acc={};obs=0
HRp=[[0.0]*MM for k in range(K)]
for t in range(1,T+1):
    rho=[[R[k][c]*R[k][c]+I[k][c]*I[k][c] for c in range(MM)] for k in range(K)]
    tot=[sum(rho[k][c] for k in range(K)) for c in range(MM)]
    U=[0.0]*MM;fx=[0.0]*P;fy=[0.0]*P
    for n in range(P):
        X=nx[n];Y=ny[n];sx=0.0;sy=0.0
        for y in range(M):
            dy=wrap(y-Y);r=y*M
            for x in range(M):
                dx=wrap(x-X);inv=1/math.sqrt(dx*dx+dy*dy+A2)
                U[r+x]-=Z*inv
                w=tot[r+x]*inv*inv*inv
                sx+=w*dx;sy+=w*dy
        fx[n]=Z*sx;fy[n]=Z*sy
    for n in range(P):
        for m in range(n+1,P):
            dx=wrap(nx[m]-nx[n]);dy=wrap(ny[m]-ny[n]);inv=1/math.sqrt(dx*dx+dy*dy+o['NB']**2);w=Z*Z*inv**3
            fx[n]-=w*dx;fy[n]-=w*dy;fx[m]+=w*dx;fy[m]+=w*dy
    Ee=0.0
    for k in range(K):
        V=[U[c]+GV*(tot[c]-rho[k][c]) for c in range(MM)]
        HI=applyH(I[k],V)
        Rk=R[k];Ik=I[k]
        if COOL:
            hp=HRp[k]
            for c in range(MM): Rk[c]+=DT*(HI[c]-COOL*hp[c])
        else:
            for c in range(MM): Rk[c]+=DT*HI[c]
        HR=applyH(Rk,V)
        if COOL:
            for c in range(MM): Ik[c]-=DT*(HR[c]+COOL*HI[c])
            s=1/math.sqrt(sum(Rk[c]*Rk[c]+Ik[c]*Ik[c] for c in range(MM)))
            for c in range(MM): Rk[c]*=s;Ik[c]*=s
            HRp[k]=HR
        else:
            for c in range(MM): Ik[c]-=DT*HR[c]
        if t%200==0: Ee+=sum(Rk[c]*HR[c]+Ik[c]*HI[c] for c in range(MM))
    for n in range(P):
        nvx[n]+=DT*fx[n]/MN;nvy[n]+=DT*fy[n]/MN
        nx[n]=(nx[n]+DT*nvx[n])%M;ny[n]=(ny[n]+DT*nvy[n])%M
    if SEE and t%EVERY==0:
        nn=[sum(r) for r in rho]; hit={}
        for k in range(K):
            for j in range(k+1,K):
                O=sum(rho[k][c]*rho[j][c] for c in range(MM))/(nn[k]*nn[j])
                Acc[(k,j)]=Acc.get((k,j),0)+SEE*EVERY*O
                if Acc[(k,j)]>=1:
                    Acc[(k,j)]=0
                    hit.setdefault(k,O*1e9); hit.setdefault(j,O*7.3e8)
        for k,v in hit.items():
            u=(v-math.floor(v))*nn[k]; acc=0; c=0
            for c in range(MM):
                acc+=rho[k][c]
                if acc>u: break
            place(k,c); obs+=1
    if t%200==0:
        # per-nucleus charge within radius 6, per-electron norm, nucleus distances
        q=[0.0]*P;far=0.0
        for c in range(MM):
            x=c%M;y=c//M;b=1e9;bn=0
            for n in range(P):
                dx=wrap(x-nx[n]);dy=wrap(y-ny[n]);d=dx*dx+dy*dy
                if d<b:b=d;bn=n
            if b<49:q[bn]+=tot[c]
            else: far+=tot[c]
        dist=[round(math.sqrt(wrap(nx[m]-nx[n])**2+wrap(ny[m]-ny[n])**2),1) for n in range(P) for m in range(n+1,P)]
        ke=sum(0.5*MN*(nvx[n]**2+nvy[n]**2) for n in range(P))
        nn=[round(sum(R[k][c]**2+I[k][c]**2 for c in range(MM)),3) for k in range(K)]
        pr=[round(sum(r)**2/(MM*sum(v*v for v in r)),2) for r in rho]
        print(t,"q",[round(v,2) for v in q],"fog",round(far,2),"dist",dist,"nucKE",round(ke,4),"Ee",round(Ee,3),"norm",nn,"spread",pr,"obs",obs,flush=True)

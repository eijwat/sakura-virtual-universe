import math,sys
a=sys.argv
seed=int(a[1]);T=int(a[2])
o=dict(W=50,N=250,KR=0.2,KL=0.3,L0=0.8,VT=0.1,DAMP=0.1,KH=0.03,RS=0.7,RX=0.6,PERIOD=2000,DAY=0.25,EVERY=2000,H=0.76,C=0.06,O=0.11,NN=0.05)
for s in a[3:]:
    k,v=s.split('=');o[k]=float(v)
W=o['W'];N=int(o['N']);KR=o['KR'];KL=o['KL'];L0=o['L0'];VT=o['VT'];DAMP=o['DAMP'];KH=o['KH'];RS2=o['RS']**2;RX2=o['RX']**2
PERIOD=o['PERIOD'];DAYW=o['DAY']*W;EVERY=int(o['EVERY'])
CS=2.0;G=int(W/CS);CS=W/G;HW=W/2
SYM="HCNOP";VAL=[1,4,3,2,5]
H_,C_,N_,O_,P_=0,1,2,3,4
E={}
def se(a,b,*v):
    E[(a,b)]=list(v);E[(b,a)]=list(v)
se(H_,H_,4.36);se(C_,H_,4.39);se(N_,H_,4.50);se(O_,H_,4.97);se(P_,H_,3.51)
se(C_,C_,3.48,2.66,2.25);se(C_,N_,3.05,3.10,2.76);se(C_,O_,3.58,4.41);se(C_,P_,2.64)
se(N_,N_,1.63,2.55,5.27);se(N_,O_,2.01,4.06);se(N_,P_,2.90)
se(O_,O_,1.46,3.52);se(O_,P_,3.35,2.09);se(P_,P_,2.01)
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
x=[rnd()*W for i in range(N)];y=[rnd()*W for i in range(N)]
vx=[(rnd()*2-1) for i in range(N)];vy=[(rnd()*2-1) for i in range(N)]
nH=int(o['H']*N);nC=int(o['C']*N);nO=int(o['O']*N);nN=int(o['NN']*N)
kind=[H_ if i<nH else C_ if i<nH+nC else O_ if i<nH+nC+nO else N_ if i<nH+nC+nO+nN else P_ for i in range(N)]
nb=[[] for i in range(N)]  # [partner, order]
def used(i): return sum(b[1] for b in nb[i])
def free(i): return VAL[kind[i]]-used(i)
def order(i,j):
    for b in nb[i]:
        if b[0]==j: return b[1]
    return 0
def raise_(i,j):
    for u,v in ((i,j),(j,i)):
        for b in nb[u]:
            if b[0]==v: b[1]+=1;break
        else: nb[u].append([v,1])
def lower(i,j):
    for u,v in ((i,j),(j,i)):
        for b in nb[u]:
            if b[0]==v:
                b[1]-=1
                if b[1]==0: nb[u].remove(b)
                break
def weakest(i):
    best=None;bj=-1
    for j,od in nb[i]:
        e=E[(kind[i],kind[j])][od-1]
        if best is None or e<best: best=e;bj=j
    return best,bj
def wrap(d): return d-W if d>HW else (d+W if d<-HW else d)
def donor(i):  # H bonded to N or O
    return kind[i]==H_ and len(nb[i])==1 and kind[nb[i][0][0]] in (N_,O_)
cnt=dict(join=0,subst=0,photo=0,up=0)
def formula(m):
    c=[0]*5
    for i in m: c[kind[i]]+=1
    s=''
    for k in (C_,H_,N_,O_,P_):
        if c[k]: s+=SYM[k]+(str(c[k]) if c[k]>1 else '')
    return s
for t in range(1,T+1):
    head=[-1]*(G*G);nxt=[0]*N
    for i in range(N):
        c=int(y[i]/CS)%G*G+int(x[i]/CS)%G
        nxt[i]=head[c];head[c]=i
    fx=[0.0]*N;fy=[0.0]*N;cand=[];don=[donor(i) for i in range(N)];nhb=0
    for cy in range(G):
        for cx in range(G):
            i=head[cy*G+cx]
            while i>=0:
                for oy in (-1,0,1):
                    for ox in (-1,0,1):
                        j=head[((cy+oy)%G)*G+(cx+ox)%G]
                        while j>=0:
                            if j>i:
                                dx=wrap(x[j]-x[i]);dy=wrap(y[j]-y[i]);d2=dx*dx+dy*dy
                                if d2<4 and d2>0 and order(i,j)==0:
                                    if d2<1:
                                        cand.append((i,j,d2))
                                        d=math.sqrt(d2);f=KR*(1-d)/d
                                        fx[i]-=f*dx;fy[i]-=f*dy;fx[j]+=f*dx;fy[j]+=f*dy
                                    elif KH and ((don[i] and kind[j] in (N_,O_)) or (don[j] and kind[i] in (N_,O_))):
                                        d=math.sqrt(d2);f=KH*4*(d-1)*(2-d)/d;nhb+=1
                                        fx[i]+=f*dx;fy[i]+=f*dy;fx[j]-=f*dx;fy[j]-=f*dy
                            j=nxt[j]
                i=nxt[i]
    for i in range(N):
        for j,od in nb[i]:
            if j>i:
                dx=wrap(x[j]-x[i]);dy=wrap(y[j]-y[i]);d=math.sqrt(dx*dx+dy*dy)
                if d>0:
                    f=KL*(d-L0)/d
                    fx[i]+=f*dx;fy[i]+=f*dy;fx[j]-=f*dx;fy[j]-=f*dy
    for i in range(N):
        vx[i]+=fx[i];vy[i]+=fy[i]
    for i in range(N):
        for j,od in nb[i]:
            if j>i:
                ax=DAMP*(vx[j]-vx[i]);ay=DAMP*(vy[j]-vy[i])
                vx[i]+=ax;vy[i]+=ay;vx[j]-=ax;vy[j]-=ay
    mx=sum(vx)/N;my=sum(vy)/N
    s=0.0
    for i in range(N):
        vx[i]-=mx;vy[i]-=my
        s+=vx[i]*vx[i]+vy[i]*vy[i]
    sc=VT*math.sqrt(N/s)
    for i in range(N):
        vx[i]*=sc;vy[i]*=sc
        x[i]=(x[i]+vx[i])%W;y[i]=(y[i]+vy[i])%W
    sun=(t*W/PERIOD)%W
    def inday(i):
        d=x[i]-sun
        if d<0:d+=W
        return d<DAYW
    for i,j,d2 in cand:
        if order(i,j): continue
        light=inday(i) or inday(j)
        if light:
            if d2<RX2:
                for u in (i,j):
                    e,v=weakest(u)
                    if v>=0: lower(u,v);cnt['photo']+=1
            continue
        fi=free(i);fj=free(j)
        if fi>0 and fj>0:
            raise_(i,j);cnt['join']+=1
        elif d2<RS2 and (fi>0 or fj>0):
            A,B=(i,j) if fi>0 else (j,i)
            e,v=weakest(B)
            if v>=0 and e<E[(kind[A],kind[B])][0]:
                lower(B,v);raise_(A,B);cnt['subst']+=1
    for i in range(N):
        if inday(i): continue
        for b in nb[i]:
            j=b[0]
            if j>i and not inday(j):
                while free(i)>0 and free(j)>0 and b[1]<len(E[(kind[i],kind[j])]):
                    raise_(i,j);cnt['up']+=1
    if t%EVERY==0:
        seen=[False]*N;f={};big=0;rad=0
        for i in range(N):
            if free(i)>0: rad+=1
            if seen[i]: continue
            m=[i];seen[i]=True;q=0
            while q<len(m):
                for j,od in nb[m[q]]:
                    if not seen[j]: seen[j]=True;m.append(j)
                q+=1
            k=formula(m);f[k]=f.get(k,0)+1;big=max(big,len(m))
        top=sorted(f.items(),key=lambda kv:(-kv[1],kv[0]))[:14]
        print(t,"kinds",len(f),"big",big,"rad",rad,"hb",nhb,cnt,' '.join(k+'x'+str(v) for k,v in top),flush=True)

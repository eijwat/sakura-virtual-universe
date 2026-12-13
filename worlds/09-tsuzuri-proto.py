import math,sys
a=sys.argv
seed=int(a[1]);T=int(a[2])
o=dict(W=56,N=300,KR=0.2,KL=0.2,KP=0.1,VT=0.1,RP=1.5,RL=1.6,RS=0.4,PERIOD=2000,DAY=0.25,LIFE=8000,EVERY=2000,KB=0.3,WHOLE=1,MINT=3,DAMP=0.1)
for s in a[3:]:
    k,v=s.split('=');o[k]=float(v)
W=o['W'];N=int(o['N']);KR=o['KR'];KL=o['KL'];KP=o['KP'];VT=o['VT'];RP2=o['RP']**2;RL2=o['RL']**2;RS2=o['RS']**2
PERIOD=o['PERIOD'];DAYW=o['DAY']*W;LIFE=int(o['LIFE']);EVERY=int(o['EVERY'])
CS=2.0;G=int(W/CS);CS=W/G;HW=W/2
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
kind=[i%4 for i in range(N)]
l0=[-1]*N;l1=[-1]*N;t0=[0]*N;t1=[0]*N;pr=[-1]*N
def linked(i,j): return l0[i]==j or l1[i]==j
def nl(i): return (l0[i]>=0)+(l1[i]>=0)
def addlink(i,j,t):
    for u,v in ((i,j),(j,i)):
        if l0[u]<0: l0[u]=v;t0[u]=t
        else: l1[u]=v;t1[u]=t
def cut(i,j):
    for u,v in ((i,j),(j,i)):
        if l0[u]==v: l0[u]=-1
        elif l1[u]==v: l1[u]=-1
def wrap(d): return d-W if d>HW else (d+W if d<-HW else d)
nsp=0;ntp=0;npair=0
LET="ATGC"
def strands():
    seen=[False]*N;out=[]
    for i in range(N):
        if seen[i] or nl(i)==2 or nl(i)==0: continue
        s=[i];seen[i]=True;p=-1;c=i
        while True:
            n=l0[c] if (l0[c]>=0 and l0[c]!=p) else (l1[c] if l1[c]!=p else -1)
            if n<0 or seen[n]: break
            s.append(n);seen[n]=True;p=c;c=n
        out.append(s)
    rings=sum(1 for i in range(N) if not seen[i] and nl(i)==2)
    return out,rings
def fam(s):
    q=''.join(LET[kind[i]] for i in s);c=''.join(LET[kind[i]^1] for i in s)
    return min(q,q[::-1],c,c[::-1])
for t in range(1,T+1):
    head=[-1]*(G*G);nxt=[0]*N
    for i in range(N):
        c=int(y[i]/CS)%G*G+int(x[i]/CS)%G
        nxt[i]=head[c];head[c]=i
    fx=[0.0]*N;fy=[0.0]*N;cand=[]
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
                                if d2<RL2:
                                    cand.append((i,j,d2))
                                    if d2<1 and d2>0:
                                        d=math.sqrt(d2);f=KR*(1-d)/d
                                        fx[i]-=f*dx;fy[i]-=f*dy;fx[j]+=f*dx;fy[j]+=f*dy
                            j=nxt[j]
                i=nxt[i]
    for i in range(N):
        for j,k in ((l0[i],KL),(l1[i],KL),(pr[i],KP)):
            if j>i:
                dx=wrap(x[j]-x[i]);dy=wrap(y[j]-y[i]);d=math.sqrt(dx*dx+dy*dy)
                if d>0:
                    f=k*(d-1)/d
                    fx[i]+=f*dx;fy[i]+=f*dy;fx[j]-=f*dx;fy[j]-=f*dy
    if o['KB']:
        for i in range(N):
            j=l0[i];k=l1[i]
            if j>=0 and k>=0:
                dx=wrap(x[k]-x[j]);dy=wrap(y[k]-y[j]);d=math.sqrt(dx*dx+dy*dy)
                if d>0:
                    f=o['KB']*(d-2)/d
                    fx[j]+=f*dx;fy[j]+=f*dy;fx[k]-=f*dx;fy[k]-=f*dy
    for i in range(N):
        vx[i]+=fx[i];vy[i]+=fy[i]
    if o['DAMP']:
        C=o['DAMP']
        for i in range(N):
            for j in (l0[i],l1[i]):
                if j>i:
                    ax=C*(vx[j]-vx[i]);ay=C*(vy[j]-vy[i])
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
    for i in range(N):
        j=pr[i]
        if j>i and (inday(i) or inday(j)): pr[i]=-1;pr[j]=-1
        if (l0[i]>=0 and t-t0[i]>=LIFE) or (l1[i]>=0 and t-t1[i]>=LIFE):
            if o['WHOLE']:
                for st0 in (l0[i],l1[i]):
                    p_=i;c_=st0
                    while c_>=0:
                        n_=l0[c_] if l0[c_]!=p_ else l1[c_]
                        l0[c_]=-1;l1[c_]=-1
                        if pr[c_]>=0: pr[pr[c_]]=-1;pr[c_]=-1
                        p_=c_;c_=n_
                l0[i]=-1;l1[i]=-1
                if pr[i]>=0: pr[pr[i]]=-1;pr[i]=-1
            else:
                if l0[i]>=0 and t-t0[i]>=LIFE: cut(i,l0[i])
                if l1[i]>=0 and t-t1[i]>=LIFE: cut(i,l1[i])
    slen=[1]*N
    if o['MINT']>1:
        st_,_r=strands()
        for q_ in st_:
            for i_ in q_: slen[i_]=len(q_)
    MINT=o['MINT']
    for i,j,d2 in cand:
        if d2<RP2 and kind[i]^1==kind[j] and pr[i]<0 and pr[j]<0 and not linked(i,j) and ((slen[i]>=MINT or slen[j]>=MINT) if MINT>1 else nl(i)+nl(j)>0) and not inday(i) and not inday(j):
            pr[i]=j;pr[j]=i;npair+=1
    for i,j,d2 in cand:
        if nl(i)==2 or nl(j)==2 or linked(i,j): continue
        p=pr[i];q=pr[j]
        tp=p>=0 and q>=0 and p!=j and linked(p,q)
        if not tp and (d2>=RS2 or p>=0 or q>=0): continue
        # a strand has two ends: no rings
        same=False
        for st0 in (l0[i],l1[i]):
            p_=i;c_=st0
            while c_>=0:
                if c_==j: same=True;break
                n_=l0[c_] if l0[c_]!=p_ else l1[c_]
                p_=c_;c_=n_
            if same: break
        if same: continue
        addlink(i,j,t)
        if tp: ntp+=1
        else: nsp+=1
    if t%EVERY==0:
        st,rings=strands()
        hist={}
        for s in st: hist[len(s)]=hist.get(len(s),0)+1
        f={}
        for s in st:
            if len(s)>=max(3,o['MINT']):
                k=fam(s);f[k]=f.get(k,0)+1
        top=sorted(f.items(),key=lambda kv:(-kv[1],kv[0]))[:6]
        free=sum(1 for i in range(N) if nl(i)==0)
        rv=0.0;nr=0;bd=0.0;nb=0
        for i in range(N):
            for j in (l0[i],l1[i]):
                if j>i: rv+=math.sqrt((vx[j]-vx[i])**2+(vy[j]-vy[i])**2);nr+=1
            if l0[i]>=0 and l1[i]>=0:
                bd+=abs(math.sqrt(wrap(x[l0[i]]-x[l1[i]])**2+wrap(y[l0[i]]-y[l1[i]])**2)-2);nb+=1
        print("relv",round(rv/max(nr,1),3),"bend",round(bd/max(nb,1),3),end=" ")
        print(t,"fam2+",sum(1 for v in f.values() if v>1),"of",len(f),"free",free,"pairs",sum(1 for i in range(N) if pr[i]>=0)//2,"len",sorted(hist.items()),"rings",rings,"spont",nsp,"templ",ntp,"top",top,flush=True)

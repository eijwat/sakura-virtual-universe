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
P=dict(W=100.0,N=500,R=8.0,B=0.3,MU=0.9,G=0.06,EAT=0.03,MUT=0.1,EMIN=0.1,EVERY=200)
for a in sys.argv[3:]:
    k,v=a.split('='); P[k]=float(v)
W=P['W'];N=int(P['N']);R=P['R'];B=P['B'];MU=P['MU'];G=P['G'];EAT=P['EAT'];MUT=P['MUT'];EMIN=P['EMIN']
C=int(W/R); CS=W/C
rnd=mulberry(seed)
def unit():
    while True:
        a=rnd()*2-1;b=rnd()*2-1;q=a*a+b*b
        if 0<q<1:
            q=math.sqrt(q); return a/q,b/q
x=[];y=[];vx=[];vy=[];E=[];sx=[];sy=[];wx=[];wy=[]
for i in range(N):
    x.append(rnd()*W);y.append(rnd()*W);vx.append(0.0);vy.append(0.0);E.append(1.0)
    a,b=unit();sx.append(a);sy.append(b);a,b=unit();wx.append(a);wy.append(b)
def frac(a): return a-math.floor(a)
births=deaths=0
for t in range(T+1):
    n=len(x)
    cells=[[] for _ in range(C*C)]
    cid=[0]*n
    for i in range(n):
        cx=int(x[i]/CS); cy=int(y[i]/CS)
        if cx>=C: cx=C-1
        if cy>=C: cy=C-1
        cid[i]=cy*C+cx; cells[cid[i]].append(i)
    ax=[0.0]*n;ay=[0.0]*n;dE=[0.0]*n;eater=[-1]*n;eflow=[0.0]*n
    for i in range(n):
        cx=cid[i]%C;cy=cid[i]//C
        for oy in (-1,0,1):
            for ox in (-1,0,1):
                for j in cells[((cy+oy)%C)*C+(cx+ox)%C]:
                    if j==i: continue
                    dx=x[j]-x[i];dy=y[j]-y[i]
                    if dx>W/2: dx-=W
                    elif dx<-W/2: dx+=W
                    if dy>W/2: dy-=W
                    elif dy<-W/2: dy+=W
                    d2=dx*dx+dy*dy
                    if d2>=R*R or d2==0: continue
                    d=math.sqrt(d2);q=d/R
                    aij=wx[i]*sx[j]+wy[i]*sy[j]
                    if q<B: f=q/B-1
                    else: f=aij*(1-abs(2*q-1-B)/(1-B))
                    ax[i]+=f*dx/d; ay[i]+=f*dy/d
                    aji=wx[j]*sx[i]+wy[j]*sy[i]
                    if aij>aji:  # i eats j
                        fl=EAT*(1-q)*(aij-aji)
                        dE[i]+=fl
                    elif aji>aij:  # j eats i
                        fl=EAT*(1-q)*(aji-aij)
                        dE[i]-=fl
                        if fl>eflow[i]: eflow[i]=fl; eater[i]=j
        
    for i in range(n):
        E[i]+=dE[i]
        vx[i]=vx[i]*MU+ax[i]*G; vy[i]=vy[i]*MU+ay[i]*G
        x[i]=(x[i]+vx[i])%W; y[i]=(y[i]+vy[i])%W
    dead=[False]*n
    for i in range(n):
        if E[i]<EMIN and eater[i]>=0 and not dead[eater[i]]:
            E[eater[i]]+=E[i]; dead[i]=True; deaths+=1
    nx=[];ny=[];nvx=[];nvy=[];nE=[];nsx=[];nsy=[];nwx=[];nwy=[]
    def put(a,b,c,d,e,f,g,h,k):
        nx.append(a);ny.append(b);nvx.append(c);nvy.append(d);nE.append(e);nsx.append(f);nsy.append(g);nwx.append(h);nwy.append(k)
    for i in range(n):
        if dead[i]: continue
        if E[i]>=2:
            E[i]*=0.5; births+=1
            sp=math.sqrt(vx[i]*vx[i]+vy[i]*vy[i])
            if sp>0: ox=vy[i]/sp*0.5; oy=-vx[i]/sp*0.5
            else: ox=0.5;oy=0.0
            a=sx[i]+MUT*(frac(x[i]*1000)*2-1); b=sy[i]+MUT*(frac(y[i]*1000)*2-1); q=math.sqrt(a*a+b*b); a/=q;b/=q
            c=wx[i]+MUT*(frac(vx[i]*100000)*2-1); d=wy[i]+MUT*(frac(vy[i]*100000)*2-1); q=math.sqrt(c*c+d*d); c/=q;d/=q
            put((x[i]+ox)%W,(y[i]+oy)%W,vx[i],vy[i],E[i],a,b,c,d)
        put(x[i],y[i],vx[i],vy[i],E[i],sx[i],sy[i],wx[i],wy[i])
    x,y,vx,vy,E,sx,sy,wx,wy=nx,ny,nvx,nvy,nE,nsx,nsy,nwx,nwy
    if t%int(P['EVERY'])==0:
        n=len(x)
        Sx=sum(sx)/n;Sy=sum(sy)/n;Wx=sum(wx)/n;Wy=sum(wy)/n
        hs=[0]*12
        for i in range(n): hs[int((math.atan2(sy[i],sx[i])+math.pi)/(2*math.pi)*12)%12]+=1
        # block means
        bl={}
        for i in range(n):
            k=(int(x[i]*4/W)%4,int(y[i]*4/W)%4); v=bl.setdefault(k,[0,0,0]); v[0]+=sx[i];v[1]+=sy[i];v[2]+=1
        angs=[round(math.degrees(math.atan2(v[1],v[0]))) for v in bl.values()]
        sp=sum(math.hypot(vx[i],vy[i]) for i in range(n))/n
        print(t,"n",n,"Etot %.1f"%sum(E),"S %4d |%.2f|"%(math.degrees(math.atan2(Sy,Sx)),math.hypot(Sx,Sy)),"W %4d |%.2f|"%(math.degrees(math.atan2(Wy,Wx)),math.hypot(Wx,Wy)),"hist",hs,"b/d",births,deaths,"spd %.3f"%sp,"blk",len(bl),sorted(angs)[::3],flush=True); births=deaths=0

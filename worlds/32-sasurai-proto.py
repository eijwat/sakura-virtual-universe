# Sasurai (cosmo 32) prototype — same laws as worlds/32-sasurai.html, at a quarter of the area (W=125, N=1400, same density)
# python3 worlds/32-sasurai-proto.py <seed int> <ticks> [REP=500 MUS=0.998 KR=1 HOT=25 FLY=100 MUT=0.03 TB=0.15 ...]
# MUS = share of the averaged slide kept each tick; KR = share of one step handed to the neighbours as recoil (0: Meguri)
# KS, TA, FLIP are experiments that did not make cells move (step length by neighbours ahead; a fixed extra turn; no half turn)
# output per REP ticks: slide = median slide of particles with 15+ neighbours; drift = median distance moved since the last report
#   by particles that were in a crowd at both reports / how many; then as the Meguri prototype
import sys,math
seed=int(sys.argv[1]);T=int(sys.argv[2])
P=dict(W=125,N=1400,R=5,REP=500,FLIP=1)
F=dict(V=0.67,TB=0.15,MUT=0.03,SPREAD=0,LO=0.001,HI=0.30)
P['JOIN']=15;F['KS']=0.0;F['MUS']=0.998;F['KR']=1.0;F['TA']=0.0;P['HOT']=25;P['FLY']=100;F['UP']=0.01;F['DOWN']=0.005
for a in sys.argv[3:]:
    k,v=a.split('=')
    if k in P: P[k]=int(v)
    else: F[k]=float(v)
W=P['W'];N=P['N'];R=P['R'];V=F['V'];tb=F['TB']
C=(1-tb*tb)/(1+tb*tb);S=2*tb/(1+tb*tb)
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
X=[rnd()*W for _ in range(N)];Y=[rnd()*W for _ in range(N)]
HX=[0.0]*N;HY=[0.0]*N
for i in range(N):
    while 1:
        a=rnd()*2-1;b=rnd()*2-1;q=a*a+b*b
        if 0.01<q<1: break
    q=math.sqrt(q);HX[i]=a/q;HY[i]=b/q
GC=W//R;NB=[0]*N;TBV=[tb+F['SPREAD']*(rnd()*2-1) for _ in range(N)];joins=0;HEAT=[0.0]*N;FLY=[0]*N;fev=0;UX=X[:];UY=Y[:];PXs=None;STEP=[V]*N;SX=[0.0]*N;SY=[0.0]*N
for t in range(1,T+1):
    cells=[[] for _ in range(GC*GC)]
    for i in range(N): cells[int(Y[i]/R)%GC*GC+int(X[i]/R)%GC].append(i)
    NH=[0.0]*N;NK=[0.0]*N;NT=[0.0]*N;NSX=[0.0]*N;NSY=[0.0]*N;KX=[0.0]*N;KY=[0.0]*N
    for i in range(N):
        cx=int(X[i]/R)%GC;cy=int(Y[i]/R)%GC;xi=X[i];yi=Y[i];hx=HX[i];hy=HY[i];L=0;Rr=0;ts=0.0;tn=0;nl=[];ax=SX[i];ay=SY[i];jl=[]
        for oy in (-1,0,1):
            for ox in (-1,0,1):
                for j in cells[(cy+oy)%GC*GC+(cx+ox)%GC]:
                    if j==i: continue
                    dx=X[j]-xi;dy=Y[j]-yi
                    if dx>W/2: dx-=W
                    elif dx<-W/2: dx+=W
                    if dy>W/2: dy-=W
                    elif dy<-W/2: dy+=W
                    if dx*dx+dy*dy<R*R:
                        ts+=TBV[j];tn+=1;nl.append((dx,dy));ax+=SX[j];ay+=SY[j];jl.append(j)
                        cr=hx*dy-hy*dx
                        if cr>0: L+=1
                        elif cr<0: Rr+=1
        n=L+Rr;was=NB[i];NB[i]=n
        NSX[i]=F['MUS']*ax/(tn+1);NSY[i]=F['MUS']*ay/(tn+1)
        tb=TBV[i];C=(1-tb*tb)/(1+tb*tb);S=2*tb/(1+tb*tb)
        if was<P['JOIN'] and n>=P['JOIN']:
            u=xi*1000;u-=math.floor(u)
            v=ts/tn+F['MUT']*(2*u-1)
            NT[i]=F['LO'] if v<F['LO'] else F['HI'] if v>F['HI'] else v;joins+=1
        else: NT[i]=tb
        fv=0
        if FLY[i]>0:
            FLY[i]-=1;NH[i]=hx;NK[i]=hy;NT[i]=TBV[i];STEP[i]=V;continue
        if n>=P['HOT']: HEAT[i]+=F['UP']
        else: HEAT[i]=max(0.0,HEAT[i]-F['DOWN'])
        if HEAT[i]>=1:
            HEAT[i]=0.0;NT[i]=F['TB'];FLY[i]=P['FLY'];fev+=1
            fv=1
        if P['FLIP']: hx=-hx;hy=-hy
        s=-S if Rr>L else (S if L>Rr else 0)
        if s:
            for _ in range(n): hx,hy=hx*C-hy*s,hx*s+hy*C
        ta=F['TA']
        if ta:
            ca=(1-ta*ta)/(1+ta*ta);sa=2*ta/(1+ta*ta);hx,hy=hx*ca-hy*sa,hx*sa+hy*ca
        q=math.sqrt(hx*hx+hy*hy);hx/=q;hy/=q;NH[i]=hx;NK[i]=hy
        if fv:
            k=F['KR']*V/tn
            for j in jl: KX[j]+=k*hx;KY[j]+=k*hy
        st=V
        if F['KS'] and tn:
            A=0
            for dx,dy in nl:
                if dx*hx+dy*hy>0: A+=1
            st=V*(1+F['KS']*(2*A-tn)/tn)
        STEP[i]=st
    HX=NH;HY=NK;TBV=NT
    for i in range(N): SX[i]=NSX[i]-KX[i];SY[i]=NSY[i]-KY[i]
    for i in range(N):
        mx=HX[i]*STEP[i]+SX[i];my=HY[i]*STEP[i]+SY[i];X[i]=(X[i]+mx)%W;Y[i]=(Y[i]+my)%W;UX[i]+=mx;UY[i]+=my
    if t%P['REP']==0:
        h=[0]*5
        for n in NB: h[0 if n<5 else 1 if n<10 else 2 if n<15 else 3 if n<25 else 4]+=1
        # clusters of particles with n>=15, linked within 3
        idx=[i for i in range(N) if NB[i]>=15];par={i:i for i in idx}
        def f(a):
            while par[a]!=a: par[a]=par[par[a]];a=par[a]
            return a
        for a in idx:
            for b in idx:
                if b<=a: continue
                dx=abs(X[a]-X[b]);dy=abs(Y[a]-Y[b]);dx=min(dx,W-dx);dy=min(dy,W-dy)
                if dx*dx+dy*dy<9: par[f(a)]=f(b)
        sz={}
        for a in idx: sz[f(a)]=sz.get(f(a),0)+1
        big=sorted([v for v in sz.values() if v>=8],reverse=True)
        cr=[TBV[i] for i in idx] or [0]
        m=sum(cr)/len(cr);sd=math.sqrt(sum((x-m)**2 for x in cr)/len(cr))
        cm={}
        for a in idx: cm.setdefault(f(a),[]).append(TBV[a])
        cmv=sorted(round(sum(v)/len(v),3) for v in cm.values() if len(v)>=8)
        ds=[]
        if PXs:
            for a in idx:
                if a in PXs[0]: ds.append(math.sqrt((UX[a]-PXs[1][a])**2+(UY[a]-PXs[2][a])**2))
        ds.sort();PXs=(set(idx),UX[:],UY[:])
        sl=sorted(math.sqrt(SX[a]**2+SY[a]**2) for a in idx) or [0]
        print('slide %.3f'%sl[len(sl)//2],end=' ')
        print('drift %s/%d'%(('%.1f'%ds[len(ds)//2]) if ds else '-',len(ds)),end=' ')
        print(t,'tb %.4f sd %.4f %.3f..%.3f'%(m,sd,min(cr),max(cr)),'joins',joins,'fev',fev,'soup',sum(1 for n in NB if n<10),'crowd',len(idx),'cellTB',cmv[:3],cmv[-3:],'cells',len(big),big[:5],flush=True);joins=0;fev=0

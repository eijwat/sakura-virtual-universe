# Wadachi (cosmo 13) prototype — same laws as worlds/13-wadachi.html, same size
# python3 worlds/13-wadachi-proto.py <seed int> <ticks> [M=48 BLACK=0.25 TH=3 BUD=8 RF=4 FT=100 SLEEP=100 REST=2000 REP=4000]
# experiments (not adopted): HEBB=0 no learning; ECHO=0 learn only at the firing tick; TAKE=1 take from the strongest idle wire;
#   FORGET=0 / LONE=0 spread the strength evenly on falling asleep / on firing alone (otherwise that many units move)
# output per REP ticks: firing mean, sd, min..max; fell asleep; fired alone; firings per 8x8 block min..max;
#   corr = same blocks hot as in the period before; ncorr = same neurons; habit = fired by the same wire as last time;
#   moves = units moved by learning; changed = neurons whose set of heeded corners changed; neurons heeding 0,1,2,.. corners
import sys
seed=int(sys.argv[1]);T=int(sys.argv[2])
P=dict(M=48,BLACK=0.25,RF=4,FT=100,SLEEP=100,REST=2000,REP=4000,TH=3,BUD=8,FORGET=1,ECHO=1,TAKE=0,HEBB=1,LONE=1)
for a in sys.argv[3:]:
    k,v=a.split('=');P[k]=float(v) if '.' in v else int(v)
M=P['M'];RF=P['RF'];FT=P['FT'];SLEEP=P['SLEEP'];REST=P['REST'];REP=P['REP'];TH=P['TH'];BUD=P['BUD'];FORGET=P['FORGET'];ECHO=P['ECHO'];TAKE=P['TAKE']
N=M*M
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
DECK=[5]*4+[10]*4+[3]*2+[6]*2+[12]*2+[9]*2+[15]*4+[0]*4
S=[]
for i in range(N):
    m=DECK[int(rnd()*24)];n=bin(m).count('1')
    S.append([ (BUD//n if m>>k&1 else 0) for k in range(4)] if n else [BUD//4]*4)
black=[1 if rnd()<P['BLACK'] else 0 for _ in range(N)]
quiet=[int(rnd()*REST) for _ in range(N)]
cnt=[int(rnd()*FT) for _ in range(N)]
ref=[0]*N;since=[99]*N;last=[-1]*N
CR=[]
for i in range(N):
    x=i%M;y=i//M;x1=(x+1)%M;y1=(y+1)%M
    CR.append((y*M+x,y*M+x1,y1*M+x1,y1*M+x))
def soften(s,n):
    for _ in range(n):
        hi=0;lo=0
        for k in range(1,4):
            if s[k]>s[hi]: hi=k
            if s[k]<s[lo]: lo=k
        if s[hi]-s[lo]>=2: s[hi]-=1;s[lo]+=1
def even(s):
    q=BUD//4
    s[0]=s[1]=s[2]=s[3]=q
def grow(s,k,idle):
    if not P['HEBB']: return 0
    # move one unit to wire k from an idle wire that still has some
    best=-1
    for j in idle:
        if j==k or s[j]<=0: continue
        if best<0 or (s[j]<s[best] if TAKE==0 else s[j]>s[best]): best=j
    if best>=0: s[best]-=1;s[k]+=1;return 1
    return 0
cA=[0]*N;cB=[0]*N
B=6;bs=M//B
nc=[0]*N;ncp=None
act=[];tired=0;lone=0;prev=None;blk=[0]*36;habit=0;hab_n=0;moves=0
pres_prev=[tuple(1 if v>=TH else 0 for v in s) for s in S]
for t in range(1,T+1):
    cN=[0]*N;nf=0
    for i in range(N):
        s=S[i];c=CR[i]
        if ref[i]>0:
            ref[i]-=1;quiet[i]+=1;since[i]+=1
            if ECHO and since[i]<=RF:
                own=(-1 if black[i] else 1) if since[i]==2 else 0
                idle=[k for k in range(4) if cB[c[k]]-own<=0]
                for k in range(4):
                    if cB[c[k]]-own>0: moves+=grow(s,k,idle)
            continue
        since[i]+=1
        alone=quiet[i]>=REST
        fire=alone
        if not fire:
            inp=s[0]*cB[c[0]]+s[1]*cB[c[1]]+s[2]*cB[c[2]]+s[3]*cB[c[3]]
            fire=inp>=TH
        if not fire:
            quiet[i]+=1;continue
        sg=-1 if black[i] else 1
        for k in range(4):
            cN[c[k]]+=sg
        nf+=1;ref[i]=RF;quiet[i]=0;since[i]=0
        if alone:
            lone+=1
            if P['LONE']==0: even(s)
            else: soften(s,P['LONE'])
        else:
            idle=[k for k in range(4) if cB[c[k]]<=0]
            bk=-1
            for k in range(4):
                if cB[c[k]]>0:
                    if bk<0 or s[k]*cB[c[k]]>s[bk]*cB[c[bk]]: bk=k
                    moves+=grow(s,k,idle)
            hab_n+=1
            if bk==last[i]: habit+=1
            last[i]=bk
        cnt[i]+=1
        if cnt[i]>=FT:
            cnt[i]=0;ref[i]=SLEEP;tired+=1
            if FORGET==0: even(s)
            else:
                for _ in range(FORGET):
                    hi=max(range(4),key=lambda k:s[k]);lo=min(range(4),key=lambda k:s[k])
                    if s[hi]-s[lo]>=2: s[hi]-=1;s[lo]+=1
        blk[(i//M//bs)*B+(i%M)//bs]+=1;nc[i]+=1
    cB=cA;cA=cN;act.append(nf)
    if t%REP==0:
        w=act[-REP:];mean=sum(w)/REP
        sd=(sum((a-mean)**2 for a in w)/REP)**.5
        corr='-'
        if prev:
            ma=sum(blk)/36;mb=sum(prev)/36
            num=sum((a-ma)*(b-mb) for a,b in zip(blk,prev))
            da=sum((a-ma)**2 for a in blk)**.5;db=sum((b-mb)**2 for b in prev)**.5
            corr='%.2f'%(num/(da*db+1e-9))
        nco='-'
        if ncp:
            ma=sum(nc)/N;mb=sum(ncp)/N
            num=sum((a-ma)*(b-mb) for a,b in zip(nc,ncp))
            da=sum((a-ma)**2 for a in nc)**.5;db=sum((b-mb)**2 for b in ncp)**.5
            nco='%.2f'%(num/(da*db+1e-9))
        ncp=nc;nc=[0]*N
        pres=[tuple(1 if v>=TH else 0 for v in s) for s in S]
        ch=sum(1 for a,b in zip(pres,pres_prev) if a!=b)
        nw=[0]*5
        for p in pres: nw[sum(p)]+=1
        print(t,'fire %.1f sd %.1f %d..%d'%(mean,sd,min(w),max(w)),'tired',tired,'alone',lone,'blk %d..%d'%(min(blk),max(blk)),'corr',corr,'ncorr',nco,'habit %.2f'%(habit/max(1,hab_n)),'moves',moves,'changed',ch,'wires0-4',nw,flush=True)
        prev=blk;blk=[0]*36;tired=0;lone=0;habit=0;hab_n=0;moves=0;pres_prev=pres

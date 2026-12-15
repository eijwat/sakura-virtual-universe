# 19 Nagare (流れ) — prototype. Mahjong tiles flowing through a field of hands, with no players.
# usage: python3 worlds/19-nagare-proto.py <seed int> <ticks> [REP=1000 M=8 SETS=7 DEAL=1 TIE=0]
# every REP ticks: wins in the period, hands that won in the period, mean friends per tile,
# fewest/most honour tiles in one hand, REPEAT if the whole field was seen at an earlier report.
# DEAL=0: a complete hand is not dealt again (freezes). TIE=1: among equals discard the newest (freezes).
import sys,random
seed=int(sys.argv[1]);T=int(sys.argv[2])
opt=dict(M=8,REP=1000,SETS=7,DEAL=1,SNAP=0,TIE=0)
for a in sys.argv[3:]:
    k,v=a.split('=');opt[k]=int(v)
M=opt['M'];H=M*M;REP=opt['REP'];DEAL=opt['DEAL'];TIE=opt['TIE']
# kinds 0..33: 0-8 man, 9-17 pin, 18-26 sou, 27-33 honours
rr=random.Random(seed)
deck=[k for k in range(34) for _ in range(4*opt['SETS'])];rr.shuffle(deck)
hand=[[[deck[h*14+j],-(j+1)] for j in range(14)] for h in range(H)]   # [kind, tick received]
DX=[1,0,-1,0];DY=[0,1,0,-1]
def nb(h,d): return ((h//M+DY[d])%M)*M+(h%M+DX[d])%M
def friends(cnt,k):
    f=cnt[k]-1
    if k<27:
        n=k%9
        if n>=1:f+=cnt[k-1]
        if n>=2:f+=cnt[k-2]
        if n<=7:f+=cnt[k+1]
        if n<=6:f+=cnt[k+2]
    return f
def melds(c,i):
    while i<34 and c[i]==0:i+=1
    if i==34:return True
    if c[i]>=3:
        c[i]-=3
        r=melds(c,i);c[i]+=3
        if r:return True
    if i<27 and i%9<=6 and c[i+1] and c[i+2]:
        c[i]-=1;c[i+1]-=1;c[i+2]-=1
        r=melds(c,i);c[i]+=1;c[i+1]+=1;c[i+2]+=1
        if r:return True
    return False
def complete(hd):
    c=[0]*34
    for k,_ in hd:c[k]+=1
    for p in range(34):
        if c[p]>=2:
            c[p]-=2
            r=melds(c,0);c[p]+=2
            if r:return True
    return False
wins=0;wlog=[];seen=set();lastwin=[0]*H;gaps=[]
for t in range(1,T+1):
    d=(t-1)%4
    out=[None]*H
    for h in range(H):
        hd=hand[h];c=[0]*34
        for k,_ in hd:c[k]+=1
        bi=-1;bk=None
        for j,(k,a) in enumerate(hd):
            key=(friends(c,k),a if TIE==0 else -a,k)
            if bi<0 or key<bk:bi=j;bk=key
        out[h]=hd.pop(bi)[0]
    for h in range(H): hand[nb(h,d)].append([out[h],t])
    for h in range(H):
        if complete(hand[h]):
            wins+=1;gaps.append(t-lastwin[h]);lastwin[h]=t
            if DEAL:
                g=[h]+[nb(h,q) for q in range(4)]
                pool=[]
                for x in g: pool+=sorted(hand[x])
                for x in g: hand[x]=[]
                for j,tl in enumerate(pool): hand[g[j%5]].append([tl[0],t])
    if t%REP==0:
        # order measure: mean friends per tile; honours count spread
        fs=0;hon=[]
        for h in range(H):
            c=[0]*34
            for k,_ in hand[h]:c[k]+=1
            fs+=sum(friends(c,k) for k,_ in hand[h]);hon.append(sum(c[27:]))
        key=tuple(tuple(sorted(k for k,_ in hd)) for hd in hand);r=key in seen;seen.add(key)
        nw=sum(1 for h in range(H) if lastwin[h]>t-REP)
        print(t,'wins',wins,'hands that won',nw,'friends/tile %.2f'%(fs/H/14),'honours min/max',min(hon),max(hon),'REPEAT' if r else '')
        wins=0

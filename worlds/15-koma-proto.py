# Koma (cosmo 15) prototype — same laws as worlds/15-koma.html, same size
# python3 worlds/15-koma-proto.py <seed int> <ticks> [REP=20000 BOARDS=8 MAXS=8 SNAP=0]
# output per REP ticks: pieces facing up; captures by each side; plain moves; passes; promoted pieces;
#   col / row = how one-sided each column / row is (0 mixed, 1 all one side); then up/down counts in each of the 16 fields
# SNAP=n prints the board every n ticks (capital = facing up, small = facing down)
import sys
seed=int(sys.argv[1]);T=int(sys.argv[2])
P=dict(M=36,BOARDS=8,REP=20000,SNAP=0,MAXS=8,PROT=0)
for a in sys.argv[3:]:
    k,v=a.split('=');P[k]=int(v)
M=P['M'];REP=P['REP']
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
ST=lambda l:[(x,y,0) for x,y in l]
SL=lambda l:[(x,y,1) for x,y in l]
GOLD=ST([(0,1),(1,1),(1,0),(0,-1),(-1,0),(-1,1)])
MV=[ST([(0,1)]),SL([(0,1)]),ST([(-1,2),(1,2)]),ST([(0,1),(1,1),(1,-1),(-1,-1),(-1,1)]),GOLD,
    SL([(1,1),(1,-1),(-1,-1),(-1,1)]),SL([(0,1),(1,0),(0,-1),(-1,0)]),ST([(0,1),(1,1),(1,0),(1,-1),(0,-1),(-1,-1),(-1,0),(-1,1)])]
PM=[GOLD,GOLD,GOLD,GOLD,GOLD,
    [(0,1,0),(1,1,1),(1,0,0),(1,-1,1),(0,-1,0),(-1,-1,1),(-1,0,0),(-1,1,1)],
    [(0,1,1),(1,1,0),(1,0,1),(1,-1,0),(0,-1,1),(-1,-1,0),(-1,0,1),(-1,1,0)],MV[7]]
CH='PLNSGBRK'
# pieces: kind, side, prom, x, y, habit, last
K=[];SD=[];PR=[];X=[];Y=[];H=[];LAST=[]
grid=[-1]*(M*M)
slots=list(range((M//9)**2))
for i in range(len(slots)-1,0,-1):
    j=int(rnd()*(i+1));slots[i],slots[j]=slots[j],slots[i]
BACK=[1,2,3,4,7,4,3,2,1]
def put(k,s,x,y):
    grid[y*M+x]=len(K);K.append(k);SD.append(s);PR.append(0);X.append(x);Y.append(y);H.append(0);LAST.append(0)
for sl in slots[:P['BOARDS']]:
    ox=(sl%(M//9))*9;oy=(sl//(M//9))*9
    for c in range(9):
        put(BACK[c],1,ox+c,oy);put(0,1,ox+c,oy+2);put(0,0,ox+c,oy+6);put(BACK[c],0,ox+c,oy+8)
    put(6,1,ox+1,oy+1);put(5,1,ox+7,oy+1);put(5,0,ox+1,oy+7);put(6,0,ox+7,oy+7)
NP=len(K)
o=list(range(NP))
for i in range(NP-1,0,-1):
    j=int(rnd()*(i+1));o[i],o[j]=o[j],o[i]
for r,i in enumerate(o): LAST[i]=r-NP
def moves(i):
    return PM[K[i]] if PR[i] else MV[K[i]]
def act(i,t):
    s=SD[i];sg=-1 if s==0 else 1   # side 0 faces up (y decreasing)
    ml=moves(i);x=X[i];y=Y[i]
    best=-1;bv=-1;free=[]
    for n,(dx,dy,sl) in enumerate(ml):
        ddx=-dx*sg;ddy=dy*sg
        cx=x;cy=y;steps=0;lastfree=None
        while True:
            cx=(cx+ddx)%M;cy=(cy+ddy)%M;steps+=1
            g=grid[cy*M+cx]
            if g>=0:
                if SD[g]!=s and K[g]!=7 and K[g]>bv: bv=K[g];best=g
                break
            lastfree=(cx,cy)
            if not sl or steps>=P['MAXS']: break
        free.append(lastfree)
    if best>=0:
        g=best;gx=X[g];gy=Y[g]
        grid[gy*M+gx]=i;grid[y*M+x]=g
        X[i]=gx;Y[i]=gy;X[g]=x;Y[g]=y
        SD[g]=s;PR[g]=0;H[g]=0;LAST[g]=t
        if K[i]!=4 and K[i]!=7: PR[i]=1;H[i]=0
        return 2
    L=len(ml)
    for q in range(L):
        n=(H[i]+q)%L
        if free[n]:
            cx,cy=free[n];grid[y*M+x]=-1;grid[cy*M+cx]=i;X[i]=cx;Y[i]=cy;H[i]=(n+1)%len(moves(i));return 1
    return 0
caps=[0,0];mv=0;passes=0
def snap():
    for y in range(M):
        print(''.join('.' if grid[y*M+x]<0 else (CH[K[grid[y*M+x]]] if SD[grid[y*M+x]]==0 else CH[K[grid[y*M+x]]].lower()) for x in range(M)))
for t in range(1,T+1):
    s=t%2
    cand=sorted((LAST[i],i) for i in range(NP) if SD[i]==s)
    done=False
    for _,i in cand:
        r=act(i,t)
        if r:
            LAST[i]=t
            if r==2: caps[s]+=1
            else: mv+=1
            done=True;break
    if not done: passes+=1
    if P['SNAP'] and t%P['SNAP']==0: print('snap',t);snap()
    if t%REP==0:
        n0=sum(1 for i in range(NP) if SD[i]==0)
        pr=sum(PR)
        # lanes: per column imbalance; rows too
        def imb(axis):
            tot=0;c=0
            for a in range(M):
                u=[0,0]
                for i in range(NP):
                    if (X[i] if axis==0 else Y[i])==a: u[SD[i]]+=1
                if u[0]+u[1]: tot+=abs(u[0]-u[1])/(u[0]+u[1]);c+=1
            return tot/c
        # 9x9 blocks side share
        bl=[]
        for b in range(16):
            u=[0,0]
            for i in range(NP):
                if X[i]//9==b%4 and Y[i]//9==b//4: u[SD[i]]+=1
            bl.append('%d/%d'%(u[0],u[1]))
        print(t,'side0',n0,'of',NP,'caps',caps,'moves',mv,'pass',passes,'prom',pr,'col %.2f row %.2f'%(imb(0),imb(1)),' '.join(bl))
        caps=[0,0];mv=0;passes=0

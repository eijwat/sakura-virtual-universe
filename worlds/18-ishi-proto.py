# 18 Ishi (石) — prototype. Go with no players, on a board with no edge.
# usage: python3 worlds/18-ishi-proto.py <seed int> <ticks> [REP=2000 D=900 LCAP=4 SNAP=0 M=38]
# every REP ticks: black, white, number of groups, four largest groups, stones taken by each colour,
# largest capture, passes, captures by size (1 / 2-7 / 8-63 / 64+), stones lifted so far.
# SNAP=n prints the board every n ticks (X black, O white).
import sys,random
seed=int(sys.argv[1]);T=int(sys.argv[2])
opt=dict(M=38,REP=2000,SNAP=0,D=900,LCAP=4)
for a in sys.argv[3:]:
    k,v=a.split('=');opt[k]=int(v)
M=opt['M'];N=M*M;REP=opt['REP'];SNAP=opt['SNAP'];D=opt['D'];LCAP=opt['LCAP']
NB=[[(i//M)*M+(i%M+1)%M,((i//M+1)%M)*M+i%M,(i//M)*M+(i%M-1)%M,((i//M-1)%M)*M+i%M] for i in range(N)]
rr=random.Random(seed)
o=list(range(N));rr.shuffle(o)
C=[0]*N;ST=[0]*N   # ST: tick a stone was last set on this point (birth: a rank below zero)
for k,i in enumerate(o): ST[i]=k-N
G=[0]*N
def groups():
    for i in range(N): G[i]=-1
    libs=[];mem=[]
    for i in range(N):
        if C[i] and G[i]<0:
            g=len(libs);c=C[i];st=[i];G[i]=g;m=[i];L=set()
            while st:
                p=st.pop()
                for q in NB[p]:
                    if C[q]==0:L.add(q)
                    elif C[q]==c and G[q]<0:G[q]=g;st.append(q);m.append(q)
            libs.append(L);mem.append(m)
    return libs,mem
caps=[0,0,0];big=0;passes=0;hist={};lifted=0;nd=0;seen=set();rep=0
for t in range(1,T+1):
    s=1+t%2;e=3-s
    libs,mem=groups()
    best=-1;bk=None
    for i in range(N):
        if C[i]: continue
        L=set();cg=set();esc=99
        for q in NB[i]:
            c=C[q]
            if c==0: L.add(q)
            elif c==s: L|=libs[G[q]]
            else:
                g=G[q];l=len(libs[g])
                if l<esc: esc=l
                if l==1: cg.add(g)
        L.discard(i)
        if cg:
            own=set([i])
            for q in NB[i]:
                if C[q]==s: own.update(mem[G[q]])
            for g in cg:
                for p in mem[g]:
                    for q in NB[p]:
                        if q in own: L.add(p);break
        nl=len(L)
        if nl==0: continue
        key=(-min(nl,LCAP),esc,ST[i])
        if best<0 or key<bk: best=i;bk=key
    if best<0: passes+=1
    else:
        C[best]=s;ST[best]=t;nd+=1
        done=set();n=0
        for q in NB[best]:
            if C[q]==e and len(libs[G[q]])==1 and G[q] not in done:
                done.add(G[q])
                for p in mem[G[q]]: C[p]=0;n+=1
        nd-=n;caps[s]+=n
        if n>big: big=n
        if n: hist[n]=hist.get(n,0)+1
        if nd>D:
            old=-1
            for p in range(N):
                if C[p] and (old<0 or ST[p]<ST[old]): old=p
            C[old]=0;nd-=1;lifted+=1
    if t%REP==0:
        libs,mem=groups()
        nb=C.count(1);nw=C.count(2)
        sz=sorted((len(m) for m in mem),reverse=True)
        c1=hist.get(1,0);c2=sum(v for k,v in hist.items() if 2<=k<8);c3=sum(v for k,v in hist.items() if 8<=k<64);c4=sum(v for k,v in hist.items() if k>=64)
        k=bytes(C);r=k in seen;seen.add(k)
        print(t,'B',nb,'W',nw,'groups',len(mem),'big',sz[:4],'caps',caps[1:],'maxcap',big,'pass',passes,'ncap',c1,c2,c3,c4,'lift',lifted,'REPEAT' if r else '')
        caps=[0,0,0];big=0;passes=0;hist={}
    if SNAP and t%SNAP==0:
        for y in range(M): print(''.join('.XO'[C[y*M+x]] for x in range(M)))

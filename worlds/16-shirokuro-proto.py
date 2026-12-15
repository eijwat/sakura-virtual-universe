# Shirokuro (cosmo 16) prototype — same laws as worlds/16-shirokuro.html, same size
# python3 worlds/16-shirokuro-proto.py <seed int> <ticks> [REP=2000 D=512 RUN=7 SNAP=0]
# output per REP ticks: discs; black; turned per disc set down (mean, max); zero = discs set down that turned nothing; lifted;
#   rep = earlier tick with the same board (None if never); then black/white counts in each of the 16 fields
# SNAP=n prints the board every n ticks (# black, o white)
import sys
seed=int(sys.argv[1]);T=int(sys.argv[2])
P=dict(M=32,D=512,RUN=7,REP=2000,SNAP=0)
for a in sys.argv[3:]:
    k,v=a.split('=');P[k]=int(v)
M=P['M'];D=P['D'];RUN=P['RUN'];REP=P['REP'];N=M*M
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
C=[0]*N            # 0 empty, 1 black, 2 white
o=list(range(N))
for i in range(N-1,0,-1):
    j=int(rnd()*(i+1));o[i],o[j]=o[j],o[i]
ST=[0]*N           # empty: tick it became empty; disc: tick it was placed or last turned
for r,i in enumerate(o): ST[i]=r-N
for by in range(0,M,8):
    for bx in range(0,M,8):
        C[(by+3)*M+bx+3]=2;C[(by+4)*M+bx+4]=2;C[(by+3)*M+bx+4]=1;C[(by+4)*M+bx+3]=1
nd=sum(1 for c in C if c)
D8=[(1,0),(1,1),(0,1),(-1,1),(-1,0),(-1,-1),(0,-1),(1,-1)]
NB=[[[ ((i//M+dy*k)%M)*M+(i%M+dx*k)%M for k in range(1,RUN+2)] for dx,dy in D8] for i in range(N)]
def flips(i,s):
    e=3-s;out=[]
    for ray in NB[i]:
        n=0
        for q in ray:
            c=C[q]
            if c==e: n+=1
            else:
                if c==s and n: out.extend(ray[:n])
                break
    return out
turned=0;placed0=0;lifted=0;mxf=0;seen={};sh=[]
for t in range(1,T+1):
    s=1+(t%2)
    best=-1;bf=0;bl=None
    for i in range(N):
        if C[i]: continue
        f=flips(i,s)
        if len(f)>bf or (best<0) or (len(f)==bf and ST[i]<ST[best]):
            best=i;bf=len(f);bl=f
    if best>=0:
        C[best]=s;ST[best]=t;nd+=1
        for q in bl: C[q]=s;ST[q]=t
        turned+=bf;mxf=max(mxf,bf)
        if bf==0: placed0+=1
        if nd>D:
            old=-1
            for i in range(N):
                if C[i] and (old<0 or ST[i]<ST[old]): old=i
            C[old]=0;ST[old]=t;nd-=1;lifted+=1
    if t%REP==0:
        nb=sum(1 for c in C if c==1)
        key=hash(tuple(C));rep=seen.get(key);seen[key]=t
        bl_=[]
        for b in range(16):
            u=[0,0,0]
            for y in range(8):
                for x in range(8): u[C[((b//4)*8+y)*M+(b%4)*8+x]]+=1
            bl_.append('%d/%d'%(u[1],u[2]))
        print(t,'discs',nd,'black',nb,'turned %.2f'%(turned/REP),'max',mxf,'zero',placed0,'lift',lifted,'rep',rep,' '.join(bl_))
        turned=placed0=lifted=mxf=0
    if P['SNAP'] and t%P['SNAP']==0:
        for y in range(M): print(''.join('.#o'[C[y*M+x]] for x in range(M)))

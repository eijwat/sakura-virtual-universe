# Omokage (cosmo 14, v2) prototype — same laws as worlds/14-omokage.html, same size
# python3 worlds/14-omokage-proto.py <seed int> <ticks> [REP=4000 CALM=200 CVAR=400 LONEX=300 LOW=4 FT=100 SHOW=8 LEN=60 TH=7 ...]
# the visitor is played by the seed: EXTRA=n more strokes, one every EVERY ticks; RING=1 makes the first stroke a closed diamond;
#   CUE=n touches the first neuron of the first stroke every n ticks and prints how far the answer ran
#   SNAP=n prints a picture of the ocean at the first busy tick after every n ticks (# firing, + fired in the last 6 ticks, o stroke)
# output per REP ticks: firing mean, min, max; fired alone; ripple = fired as rested water; strong = fired by a strong wire;
#   held = neurons with a wire of 4 or more; wipes = units given back in sleep; n = strokes; then for the first three strokes:
#   lk = links still answering, best = longest run of neurons firing in the order drawn, long = runs of half the stroke or more, f = firings on it
import sys
seed=int(sys.argv[1]);T=int(sys.argv[2])
P=dict(M=48,RF=4,NIGHT=40000,CUE=0,SLEEP=100,RMIN=1000,RVAR=2000,REP=4000,TH=7,BUD=8,SHOW=8,LEN=60,EXTRA=0,EVERY=3000,RING=0,CALM=200,CVAR=400,LONEX=300,LOW=4,FT=100,SNAP=0)
for a in sys.argv[3:]:
    k,v=a.split('=');P[k]=int(v)
M=P['M'];RF=P['RF'];NIGHT=P['NIGHT'];SLEEP=P['SLEEP'];REP=P['REP'];TH=P['TH'];BUD=P['BUD']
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
S=[[BUD//4]*4 for _ in range(N)]
calm=[P['CALM']+int(rnd()*P['CVAR']) for _ in range(N)]
rest=[c_*P['LONEX'] for c_ in calm]
own=[int(rnd()*rest[i]) for i in range(N)]
CALM=P['CALM'];LOW=P['LOW'];FT=P['FT']
quiet=[int(rnd()*2*calm[i]) for i in range(N)]
cnt=[int(rnd()*FT) for i in range(N)]
ref=[0]*N
CR=[]
for i in range(N):
    x=i%M;y=i//M;x1=(x+1)%M;y1=(y+1)%M
    CR.append((y*M+x,y*M+x1,y1*M+x1,y1*M+x))
D8=[(1,0),(1,1),(0,1),(-1,1),(-1,0),(-1,-1),(0,-1),(1,-1)]
def stroke(L):
    x=int(rnd()*M);y=int(rnd()*M);d=int(rnd()*8);p=[y*M+x];used={y*M+x}
    while len(p)<L:
        u=rnd();d=(d+(1 if u<0.15 else 7 if u<0.3 else 0))%8
        ok=False
        for tr in (0,1,7,2,6):
            dd=(d+tr)%8;nx=(x+D8[dd][0])%M;ny=(y+D8[dd][1])%M
            if ny*M+nx in used: continue
            near=0
            for q in p[:-2]:
                ddx=abs(q%M-nx);ddy=abs(q//M-ny)
                if min(ddx,M-ddx)<=1 and min(ddy,M-ddy)<=1: near=1;break
            if not near: ok=True;break
        if not ok: break
        x,y,d=nx,ny,dd;p.append(y*M+x);used.add(y*M+x)
    return p
def ring():
    p=[];x,y=24,10
    for dx,dy in ((1,1),(-1,1),(-1,-1),(1,-1)):
        for _ in range(14):
            p.append(y*M+x);x+=dx;y+=dy
    return p
def links(p):
    n=0
    for a in range(len(p)-1):
        i=p[a];j=p[a+1]
        if sum(S[j][k] for k in range(4) if CR[j][k] in CR[i])>=TH: n+=1
    return n
strokes=[ring() if P['RING'] else stroke(P['LEN'])]
shows=[[strokes[0],1]]
lastfire=[-9]*N
best=[0];longs=[0];fires=[0]
cA=[0]*N;cB=[0]*N
act=0;alone_n=0;off=0;wipes=0;moved=0
onpath=set(strokes[0])

want=P['SNAP'];ripple=0;strong=0;mn=10**9;mx=0;hist=[]
def soften(i):
    global wipes
    s=S[i];hi=0;lo=0
    for k in range(1,4):
        if s[k]>s[hi]: hi=k
        if s[k]<s[lo]: lo=k
    if s[hi]-s[lo]>=2: s[hi]-=1;s[lo]+=1;wipes+=1
for t in range(1,T+1):
    if P['EXTRA'] and t%P['EVERY']==0 and len(strokes)<=P['EXTRA']:
        s_=stroke(P['LEN']);strokes.append(s_);shows.append([s_,t]);best.append(0);longs.append(0);fires.append(0);onpath|=set(s_)
    lit=set()
    for sh in shows:
        k=(t-sh[1])//2
        if 0<=k<len(sh[0])*P['SHOW'] and (t-sh[1])%2==0: lit.add(sh[0][k%len(sh[0])])
    if P['CUE'] and t%P['CUE']==0: lit.add(strokes[0][0]);best[0]=0
    if P['CUE'] and t%P['CUE']==2*len(strokes[0])+2 and t>P['CUE']: print('   cue',t,'run',best[0],'links',links(strokes[0]))
    cN=[0]*N;fired=[]
    for i in range(N):
        own[i]+=1
        if ref[i]>0:
            ref[i]-=1;quiet[i]+=1;continue
        s=S[i];c=CR[i]
        sm=s[0]*cB[c[0]]+s[1]*cB[c[1]]+s[2]*cB[c[2]]+s[3]*cB[c[3]]
        heard=sm>=TH or (sm>=LOW and quiet[i]>=calm[i])
        touched=i in lit
        alone=own[i]>=rest[i]
        if alone: own[i]=0
        if not (heard or touched or alone):
            quiet[i]+=1;continue
        for k in range(4): cN[c[k]]=1
        ref[i]=RF;quiet[i]=0
        if touched:
            for k in range(4):
                if cB[c[k]]>0:
                    b=-1
                    for j in range(4):
                        if cB[c[j]]==0 and s[j]>0 and (b<0 or s[j]<s[b]): b=j
                    if b>=0: s[b]-=1;s[k]+=1;moved+=1
        elif heard:
            if sm>=TH: strong+=1
            else: ripple+=1
        else: alone_n+=1
        cnt[i]+=1
        if cnt[i]>=FT: cnt[i]=0;ref[i]=SLEEP;soften(i)
        act+=1;fired.append(i)
    nf=len(fired);mn=min(mn,nf);mx=max(mx,nf)
    for i in fired: lastfire[i]=t
    for n_,p in enumerate(strokes):
        for a in range(len(p)-1,-1,-1):
            if lastfire[p[a]]==t:
                fires[n_]+=1
                r=1;b=a
                while b>0 and lastfire[p[b-1]]==t-2*(a-b+1): b-=1;r+=1
                if r>best[n_]: best[n_]=r
                if r==len(p)//2: longs[n_]+=1
    cB=cA;cA=cN
    if P['SNAP'] and t>=want and nf>=25:
        want=t+P['SNAP'];print('snap',t,nf)
        for y in range(M): print(''.join('#' if lastfire[y*M+x]==t else ('+' if t-lastfire[y*M+x]<=6 else ('o' if (y*M+x) in onpath else '.')) for x in range(M)))
    if t%REP==0:
        held=sum(1 for s in S if max(s)>=4)
        print(t,'fire %.2f'%(act/REP),'min',mn,'max',mx,'alone',alone_n,'ripple',ripple,'strong',strong,'held',held,'wipes',wipes,'n',len(strokes),' | '.join('lk %d best %d long %d f %d'%(links(p),best[n_],longs[n_],fires[n_]) for n_,p in enumerate(strokes[:3])))
        act=alone_n=wipes=moved=ripple=strong=0;mn=10**9;mx=0;best=[0]*len(strokes);longs=[0]*len(strokes);fires=[0]*len(strokes)

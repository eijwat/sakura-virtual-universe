import math,sys
M=40;MM=M*M;DT=0.2;GV=4.0;SEE=1.3;A_R=6;K=3;EVERY=4
def mulberry(a):
    def r():
        nonlocal a
        a = (a + 0x6D2B79F5) & 0xFFFFFFFF
        t = a
        t = ((t ^ (t >> 15)) * (t | 1)) & 0xFFFFFFFF
        t ^= (t + (((t ^ (t >> 7)) * (t | 61)) & 0xFFFFFFFF)) & 0xFFFFFFFF
        return ((t ^ (t >> 14)) & 0xFFFFFFFF) / 4294967296
    return r
rnd=mulberry(int(sys.argv[1]))
st=[]
for dy in range(-A_R,A_R+1):
    for dx in range(-A_R,A_R+1):
        r2=dx*dx+dy*dy
        if r2<A_R*A_R: st.append((dx,dy,(1-r2/(A_R*A_R))**2))
nm=math.sqrt(sum(v*v for _,_,v in st)); st=[(a,b,v/nm) for a,b,v in st]
def place(k,c):
    R[k]=[0.0]*MM; I[k]=[0.0]*MM
    cx=c%M; cy=c//M
    for dx,dy,v in st: R[k][((cy+dy)%M)*M+(cx+dx)%M]=v
R=[None]*K;I=[None]*K
for k in range(K): place(k,int(rnd()*MM))
A={}
def lapH(F,V,out_sign,T,dt):
    for y in range(M):
        r=y*M;u=((y-1)%M)*M;d=((y+1)%M)*M
        for x in range(M):
            c=r+x
            lap=F[r+(x-1)%M]+F[r+(x+1)%M]+F[u+x]+F[d+x]-4*F[c]
            T[c]+=out_sign*dt*(-0.5*lap+V[c]*F[c])
obs=0
for t in range(1,int(sys.argv[2])+1):
    rho=[[R[k][c]*R[k][c]+I[k][c]*I[k][c] for c in range(MM)] for k in range(K)]
    tot=[sum(rho[k][c] for k in range(K)) for c in range(MM)]
    for k in range(K):
        V=[GV*(tot[c]-rho[k][c]) for c in range(MM)]
        lapH(I[k],V,1,R[k],DT); lapH(R[k],V,-1,I[k],DT)
    if t%EVERY==0:
        n=[sum(r) for r in rho]; hit={}
        for k in range(K):
            for j in range(k+1,K):
                O=sum(rho[k][c]*rho[j][c] for c in range(MM))/(n[k]*n[j])
                A[(k,j)]=A.get((k,j),0)+SEE*EVERY*O
                if A[(k,j)]>=1:
                    A[(k,j)]=0
                    hit.setdefault(k,O*1e9); hit.setdefault(j,O*7.3e8)
        for k,v in hit.items():
            u=(v-math.floor(v))*n[k]; acc=0; c=0
            for c in range(MM):
                acc+=rho[k][c]
                if acc>u: break
            place(k,c); obs+=1
    if t%100==0:
        n=[sum(R[k][c]**2+I[k][c]**2 for c in range(MM)) for k in range(K)]
        pr=[n[k]**2/(MM*sum((R[k][c]**2+I[k][c]**2)**2 for c in range(MM))) for k in range(K)]
        print(t,"norm",[round(v,4) for v in n],"spread",[round(v,2) for v in pr],"obs",obs,flush=True)

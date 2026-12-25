
import sys,zlib,struct,math
src,out,L=sys.argv[1],sys.argv[2],int(sys.argv[3]);SC=float(sys.argv[4]) if len(sys.argv)>4 else 0
rows=[l.split() for l in open(src)]
Z=10;Wd=L*Z;Hd=int(L*Z*0.866)+1
img=bytearray(b'\x06\x07\x0f'*(Wd*Hd))
def px(x,y,c):
    x=int(x)%Wd;y=int(y)
    if 0<=y<Hd:
        o=(y*Wd+x)*3;img[o:o+3]=bytes(c)
def line(x0,y0,x1,y1,c):
    n=int(max(abs(x1-x0),abs(y1-y0)))+1
    for k in range(n+1):
        t=k/n;px(x0+(x1-x0)*t,y0+(y1-y0)*t,c)
E=[(1,0),(0.5,0.866),(-0.5,0.866)]
def pos(i,j): return ((i+0.5*j)*Z,j*0.866*Z)
for j in range(L):
    for i in range(L):
        p=j*L+i;r=rows[p];x,y=pos(i,j)
        x+=float(r[0])*SC;y+=float(r[1])*SC
        nb=[((i+1)%L,j,1,0),(i,(j+1)%L,0,1),((i-1)%L,(j+1)%L,-1,1)]
        for k in range(3):
            if j==L-1 and k>0: continue
            q=rows[nb[k][1]*L+nb[k][0]]
            x2,y2=pos(i+nb[k][2],j+nb[k][3]);x2+=float(q[0])*SC;y2+=float(q[1])*SC
            if r[2+k]=='1': continue
            line(x,y,x2,y2,(120,130,160))
raw=b''.join(b'\x00'+bytes(img[y*Wd*3:(y+1)*Wd*3]) for y in range(Hd))
def ch(t,d): return struct.pack('>I',len(d))+t+d+struct.pack('>I',zlib.crc32(t+d)&0xffffffff)
open(out,'wb').write(b'\x89PNG\r\n\x1a\n'+ch(b'IHDR',struct.pack('>IIBBBBB',Wd,Hd,8,2,0,0,0))+ch(b'IDAT',zlib.compress(raw))+ch(b'IEND',b''))

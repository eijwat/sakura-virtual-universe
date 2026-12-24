/* 45 Inazuma -- prototype. Same size and same laws as the page.

   gcc -O2 -o inazuma worlds/45-inazuma-proto.c -lm
   ./inazuma <seed integer> <ticks> [W=96 H=64 KD=4e9 TAU=3500 GCL=0.2 DROP=50 FL=200
                                     TMIN=0.05 DT=100000 NSN=0 S0=0]

   Every DT ticks one line:
     strokes   discharges that began in the interval (contacts more than 300 ticks apart)
     gap       shortest..longest wait between them, in ticks
     trunk     cells that were part of a stroke; glow = cells of the afterglow
     born      air cells that broke down
     maxhot    most cells hot or discharging at once
     V         mean cloud voltage, lowest..highest over the interval, then now [min..max of cells]
     hits      columns where the strokes touched the ground
   NSN=n prints a picture at the first n ground contacts after tick S0:
     top row = cloud voltage in thousands (* = 10 or more), + hot, o hot at 0 volts,
     # stroke, : afterglow, = ground.

   State of a cell: 0 cold air, 1 hot, 2 stroke, 3 afterglow. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static unsigned int st;
static double rnd(void){unsigned int t;st+=0x6D2B79F5u;t=st;t=(t^(t>>15))*(t|1u);t^=t+(t^(t>>7))*(t|61u);return (t^(t>>14))/4294967296.0;}
static int W=96,H=64,FL=200,NSN=0;
static double KD=4e9,TAU=3500,GCL=0.2,DROP=50,TMIN=0.05;
static long DT=100000,S0=0;
static double arg(int c,char**v,const char*k,double d){int i;size_t n=strlen(k);for(i=3;i<c;i++)if(!strncmp(v[i],k,n)&&v[i][n]=='=')return atof(v[i]+n+1);return d;}
/* strength of a cell, remade from the digits of the voltage it held and the tick */
static double remake(double p,long t){
  double x=p+(double)(t%65536);
  x-=65536.0*floor(x/65536.0);
  x=x*x/8192.0; x-=floor(x);
  return TMIN+(1-TMIN)*x*x;
}
int main(int c,char**v){
  long seed,T,t;int x,y,i,k;
  if(c<3){fprintf(stderr,"usage: %s seed ticks [KEY=value ...]\n",v[0]);return 1;}
  seed=atol(v[1]);T=atol(v[2]);
  W=arg(c,v,"W",W);H=arg(c,v,"H",H);KD=arg(c,v,"KD",KD);TAU=arg(c,v,"TAU",TAU);GCL=arg(c,v,"GCL",GCL);
  DROP=arg(c,v,"DROP",DROP);FL=arg(c,v,"FL",FL);TMIN=arg(c,v,"TMIN",TMIN);DT=arg(c,v,"DT",DT);
  NSN=arg(c,v,"NSN",0);S0=arg(c,v,"S0",0);
  {
  int N=W*H;
  double*P=calloc(N,8),*NP=calloc(N,8),*D=calloc(N,8),*TH=calloc(N,8),*FV=calloc(N,8);
  char*S=calloc(N,1),*NS=calloc(N,1);int*A=calloc(N,4);
  long born=0,trunk=0,glow=0,strokes=0,last=-1000,gmin=1L<<60,gmax=0;long hits[12];int nh=0,maxhot=0,snap=0;
  double vlo=1e300,vhi=0;
  st=(unsigned)seed;
  for(i=W;i<N-W;i++){double u=rnd();TH[i]=TMIN+(1-TMIN)*u*u;}
  for(t=1;t<=T;t++){
    int nhot=0;double vs=0;
    /* cloud */
    for(x=0;x<W;x++){int l=(x+W-1)%W,r=(x+1)%W;
      NP[x]=(S[W+x]==2)?0:P[x]+1+GCL*(P[l]+P[r]-2*P[x]);}
    for(y=1;y<H-1;y++)for(x=0;x<W;x++){
      int nb[4];double p;
      i=y*W+x;nb[0]=y*W+(x+W-1)%W;nb[1]=y*W+(x+1)%W;nb[2]=i-W;nb[3]=i+W;p=P[i];
      NS[i]=S[i];
      if(S[i]==0){                       /* cold air: field and ionization */
        double q=0;
        NP[i]=(P[nb[0]]+P[nb[1]]+P[nb[2]]+P[nb[3]])*0.25;
        for(k=0;k<4;k++){int j=nb[k];if(S[j]==1||j<W||j>=N-W){double a=P[j]-p;q+=a*a;}}
        D[i]+=q/KD;D[i]-=D[i]/TAU;
        if(D[i]>=TH[i]){NS[i]=1;NP[i]=0;born++;}
      }else if(S[i]==1){                 /* hot: leader voltage, or discharge */
        int up=(p>0&&y==H-2),dn=0;double m=0;
        if(up){if(t-last>300){strokes++;if(last>0){long g=t-last;if(g<gmin)gmin=g;if(g>gmax)gmax=g;}
                 if(nh<12)hits[nh++]=x;}
               last=t;if(t>=S0&&NSN>0){NSN--;snap=1;}}
        for(k=0;k<4;k++){int j=nb[k];
          if(S[j]==2&&FV[j]<p)up=1;
          if(S[j]>=2&&FV[j]>p)dn=1;
          if((S[j]==1||j<W)&&P[j]>m)m=P[j];}
        if(up||dn){NS[i]=up?2:3;A[i]=FL;NP[i]=0;FV[i]=p;TH[i]=remake(p,t);if(up)trunk++;else glow++;}
        else{m-=DROP;NP[i]=m>0?m:0;}
      }else{                             /* stroke or afterglow */
        NP[i]=0;if(--A[i]<=0){NS[i]=0;D[i]=0;}
      }
    }
    for(i=0;i<N-W;i++){P[i]=NP[i];if(i>=W){S[i]=NS[i];nhot+=S[i]!=0;}}
    if(nhot>maxhot)maxhot=nhot;
    for(x=0;x<W;x++)vs+=P[x];vs/=W;if(vs<vlo)vlo=vs;if(vs>vhi)vhi=vs;
    if(snap){snap=0;printf("--- t=%ld hot=%d\n",t,nhot);
      for(y=0;y<H;y++){for(x=0;x<W;x++){i=y*W+x;
        putchar(y==0?(P[i]>=10000?'*':'0'+(int)(P[i]/1000)):y==H-1?'=':S[i]==2?'#':S[i]==3?':':S[i]==1?(P[i]>0?'+':'o'):'.');}
        putchar('\n');}}
    if(t%DT==0){double mn=1e300,mx=-1e300;
      for(x=0;x<W;x++){if(P[x]<mn)mn=P[x];if(P[x]>mx)mx=P[x];}
      printf("t=%ld strokes=%ld gap=%ld..%ld trunk=%ld glow=%ld born=%ld maxhot=%d V=%.0f..%.0f now %.0f [%.0f..%.0f] hits:",
             t,strokes,strokes>1?gmin:0,gmax,trunk,glow,born,maxhot,vlo,vhi,vs,mn,mx);
      for(i=0;i<nh;i++)printf(" %ld",hits[i]);printf("\n");
      born=trunk=glow=strokes=0;nh=0;maxhot=0;vlo=1e300;vhi=0;gmin=1L<<60;gmax=0;}
  }
  }
  return 0;
}

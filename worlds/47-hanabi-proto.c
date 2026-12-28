/* 47 Hanabi -- prototype. Same size and same laws as the page.

   gcc -O2 -o hanabi worlds/47-hanabi-proto.c -lm
   ./hanabi <seed integer> <ticks> [W=160 N=3600 R=6 RC=3 NC=18 FUEL=200000 LEFT=200 RB=12 KB=0.05
                                     HK=400 HOT=400 G=0.01 MU=0.97 BETA=0.15 DT=10000 DUMP=file AT=tick]

   Every DT ticks one line:
     lights   grains that lit in the interval        bursts  grains that burst
     calm / lit / hot   grains in each state now
     per100   the interval cut into windows of 100 ticks, counted by bursts in the window:
              0, 1-49, 50-199, 200-799, 800+ ; max = the busiest window
     reg      bursts in each of the 16 squares of a 4 x 4 division, least..most
   DUMP=file writes at tick AT (default: the end) one line per grain: x y state heat
   (state 0 calm, 1 lit, 2 hot). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static unsigned int st_;
static double rnd(void){unsigned int t;st_+=0x6D2B79F5u;t=st_;t=(t^(t>>15))*(t|1u);t^=t+(t^(t>>7))*(t|61u);return (t^(t>>14))/4294967296.0;}
static const char*sarg(int c,char**v,const char*k){int i;size_t n=strlen(k);for(i=3;i<c;i++)if(!strncmp(v[i],k,n)&&v[i][n]=='=')return v[i]+n+1;return 0;}
static double arg(int c,char**v,const char*k,double d){const char*s=sarg(c,v,k);return s?atof(s):d;}
int main(int c,char**v){
  long seed,T,t;
  if(c<3){fprintf(stderr,"usage: %s seed ticks [KEY=value ...]\n",v[0]);return 1;}
  seed=atol(v[1]);T=atol(v[2]);
  {
  int W=arg(c,v,"W",160),N=arg(c,v,"N",3600),NC=arg(c,v,"NC",18),FUEL=arg(c,v,"FUEL",200000),LEFT=arg(c,v,"LEFT",200);
  double R=arg(c,v,"R",6),RC=arg(c,v,"RC",3),RB=arg(c,v,"RB",12),BETA=arg(c,v,"BETA",0.15),G=arg(c,v,"G",0.01),
         MU=arg(c,v,"MU",0.97),KB=arg(c,v,"KB",0.05),HK=arg(c,v,"HK",400),HOT=arg(c,v,"HOT",400);
  long DT=arg(c,v,"DT",10000),AT=arg(c,v,"AT",T);
  int CS=8,GC=W/CS,i,j,k;
  double*X=malloc(N*8),*Y=malloc(N*8),*VX=calloc(N,8),*VY=calloc(N,8),*FX=malloc(N*8),*FY=malloc(N*8),
        *BX=malloc(N*8),*BY=malloc(N*8),*BH=malloc(N*8),*HE=calloc(N,8);
  int*S=calloc(N,4),*FU=calloc(N,4),*CN=malloc(N*4),*head=malloc(GC*GC*4),*nxt=malloc(N*4),*BL=malloc(N*4);
  long lights=0,bursts=0,reg[16],w100=0,wb[5]={0,0,0,0,0},wmax=0;
  memset(reg,0,sizeof reg);
  st_=(unsigned)seed;for(i=0;i<N;i++)X[i]=rnd()*W;for(i=0;i<N;i++)Y[i]=rnd()*W;      /* birth */
  for(t=1;t<=T;t++){
    int nb=0;
    for(i=0;i<GC*GC;i++)head[i]=-1;
    for(i=0;i<N;i++){int cx=(int)(X[i]/CS)%GC,cy=(int)(Y[i]/CS)%GC;k=cy*GC+cx;nxt[i]=head[k];head[k]=i;}
    for(i=0;i<N;i++){double fx=0,fy=0;int cn=0;BX[i]=BY[i]=0;BH[i]=0;               /* gathering, counting */
      if(S[i]!=2){int cx=(int)(X[i]/CS)%GC,cy=(int)(Y[i]/CS)%GC,dx,dy;
        for(dy=-1;dy<=1;dy++)for(dx=-1;dx<=1;dx++){int cc=((cy+dy+GC)%GC)*GC+(cx+dx+GC)%GC;
          for(j=head[cc];j>=0;j=nxt[j]){double ex,ey,d2,d,q,f;if(j==i||S[j]==2)continue;
            ex=X[j]-X[i];ey=Y[j]-Y[i];if(ex>W/2)ex-=W;else if(ex<-W/2)ex+=W;if(ey>W/2)ey-=W;else if(ey<-W/2)ey+=W;
            d2=ex*ex+ey*ey;if(d2>=R*R||d2==0)continue;d=sqrt(d2);q=d/R;if(d<RC)cn++;
            if(q<BETA)f=q/BETA-1;else{double z=2*q-1-BETA;if(z<0)z=-z;f=1-z/(1-BETA);}
            fx+=f*ex/d;fy+=f*ey/d;}}}
      FX[i]=fx;FY[i]=fy;CN[i]=cn;}
    for(i=0;i<N;i++)if(S[i]==1&&FU[i]<=0)BL[nb++]=i;                                 /* bursts */
    for(k=0;k<nb;k++){int b=BL[k],cx=(int)(X[b]/CS)%GC,cy=(int)(Y[b]/CS)%GC,dx,dy;
      for(dy=-2;dy<=2;dy++)for(dx=-2;dx<=2;dx++){int cc=((cy+dy+GC)%GC)*GC+(cx+dx+GC)%GC;
        for(j=head[cc];j>=0;j=nxt[j]){double ex,ey,d2,d,f;if(j==b)continue;
          ex=X[j]-X[b];ey=Y[j]-Y[b];if(ex>W/2)ex-=W;else if(ex<-W/2)ex+=W;if(ey>W/2)ey-=W;else if(ey<-W/2)ey+=W;
          d2=ex*ex+ey*ey;if(d2>=RB*RB||d2==0)continue;d=sqrt(d2);f=KB*(1-d/RB);BX[j]+=f*ex/d;BY[j]+=f*ey/d;BH[j]+=HK*f;}}
      reg[((int)(Y[b]*4/W)%4)*4+(int)(X[b]*4/W)%4]++;}
    bursts+=nb;w100+=nb;
    if(t%100==0){if(w100>wmax)wmax=w100;wb[w100==0?0:w100<50?1:w100<200?2:w100<800?3:4]++;w100=0;}
    for(i=0;i<N;i++){                                                                /* everyone at once */
      if(S[i]==2){VX[i]=VX[i]*MU+BX[i];VY[i]=VY[i]*MU+BY[i];HE[i]+=BH[i]-1;if(HE[i]<=0){HE[i]=0;S[i]=0;}}
      else{VX[i]=VX[i]*MU+G*FX[i]+BX[i];VY[i]=VY[i]*MU+G*FY[i]+BY[i];
        if(S[i]==1){if(FU[i]<=0){S[i]=2;HE[i]=HOT+BH[i];}else{FU[i]-=CN[i]+1;if(BH[i]>0&&FU[i]>LEFT)FU[i]=LEFT;}}
        else if(BH[i]>0){S[i]=2;HE[i]=BH[i];}
        else if(CN[i]>=NC){S[i]=1;FU[i]=FUEL;lights++;}}
      X[i]+=VX[i];Y[i]+=VY[i];X[i]-=W*floor(X[i]/W);Y[i]-=W*floor(Y[i]/W);if(X[i]>=W)X[i]=0;if(Y[i]>=W)Y[i]=0;}
    if(t%DT==0){int n0=0,n1=0,n2=0;long rmin=1000000000,rmax=0;
      for(i=0;i<N;i++){if(S[i]==0)n0++;else if(S[i]==1)n1++;else n2++;}
      for(i=0;i<16;i++){if(reg[i]<rmin)rmin=reg[i];if(reg[i]>rmax)rmax=reg[i];}
      printf("t=%ld lights=%ld bursts=%ld calm=%d lit=%d hot=%d per100=[%ld %ld %ld %ld %ld] max=%ld reg=%ld..%ld\n",
             t,lights,bursts,n0,n1,n2,wb[0],wb[1],wb[2],wb[3],wb[4],wmax,rmin,rmax);
      lights=bursts=0;memset(reg,0,sizeof reg);memset(wb,0,sizeof wb);wmax=0;}
    {const char*f=sarg(c,v,"DUMP");if(f&&t==AT){FILE*o=fopen(f,"w");if(o){for(i=0;i<N;i++)fprintf(o,"%g %g %d %d\n",X[i],Y[i],S[i],(int)HE[i]);fclose(o);}}}
  }
  }
  return 0;
}

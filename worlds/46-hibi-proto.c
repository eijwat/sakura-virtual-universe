/* 46 Hibi -- prototype. Same size and same laws as the page.

   gcc -O2 -o hibi worlds/46-hibi-proto.c -lm
   ./hibi <seed integer> <ticks> [L=64 TH=8000 KS=0.02 A=0.2 HEAL=5000 NOISE=500 DT=100000 GAP=3 DUMP=file]

   Every DT ticks one line:
     tears     links torn in the interval
     bursts    runs of ticks with a tear in them (a run ends after GAP quiet ticks),
               counted by size: 1, 2-9, 10-99, 100-999, 1000+ ; max = the largest
     torn      links torn now (of 3 L L)
     tension   mean and highest tension of the whole links now
     wmax      largest displacement of a point now
   DUMP=file writes, at the end, one line per point: its displacement (two numbers)
   and whether each of its three links (east, north-east, north-west) is torn.

   A point (i, j) sits at x = i + j/2, y = j * sqrt(3)/2. Its three links go to
   (i+1, j), (i, j+1) and (i-1, j+1); the other three belong to its neighbours. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static unsigned int st;
static double rnd(void){unsigned int t;st+=0x6D2B79F5u;t=st;t=(t^(t>>15))*(t|1u);t^=t+(t^(t>>7))*(t|61u);return (t^(t>>14))/4294967296.0;}
static int L=64,GAP=3;static double TH=8000,KS=0.02,A=0.2,NOISE=500;static long HEAL=5000,DT=100000;
static const char*sarg(int c,char**v,const char*k){int i;size_t n=strlen(k);for(i=3;i<c;i++)if(!strncmp(v[i],k,n)&&v[i][n]=='=')return v[i]+n+1;return 0;}
static double arg(int c,char**v,const char*k,double d){const char*s=sarg(c,v,k);return s?atof(s):d;}
int main(int c,char**v){
  long seed,T,t;int i,j,k,N;
  static const double EX[3]={1,0.5,-0.5},EY[3]={0,0.8660254037844386,0.8660254037844386};
  if(c<3){fprintf(stderr,"usage: %s seed ticks [KEY=value ...]\n",v[0]);return 1;}
  seed=atol(v[1]);T=atol(v[2]);
  L=arg(c,v,"L",L);TH=arg(c,v,"TH",TH);KS=arg(c,v,"KS",KS);A=arg(c,v,"A",A);HEAL=arg(c,v,"HEAL",HEAL);
  NOISE=arg(c,v,"NOISE",NOISE);DT=arg(c,v,"DT",DT);GAP=arg(c,v,"GAP",GAP);
  N=L*L;
  {
  double*S=calloc(3*N,8),*WX=calloc(N,8),*WY=calloc(N,8),*FX=calloc(N,8),*FY=calloc(N,8);
  long*BR=calloc(3*N,8);int*NB=calloc(3*N,4);
  long bursts=0,bins[5]={0,0,0,0,0},bs=0,bmax=0,quiet=1000,tears=0;
  for(j=0;j<L;j++)for(i=0;i<L;i++){int p=j*L+i;
    NB[3*p]=j*L+(i+1)%L;NB[3*p+1]=((j+1)%L)*L+i;NB[3*p+2]=((j+1)%L)*L+(i+L-1)%L;}
  st=(unsigned)seed;for(i=0;i<3*N;i++)S[i]=floor(rnd()*NOISE);
  for(t=1;t<=T;t++){
    int nb=0;
    memset(FX,0,N*8);memset(FY,0,N*8);
    for(i=0;i<N;i++)for(k=0;k<3;k++){int b=3*i+k,q=NB[b];double d,ten;
      d=EX[k]*(WX[q]-WX[i])+EY[k]*(WY[q]-WY[i]);
      if(BR[b]){ if(t>=BR[b]){BR[b]=0;S[b]=-d;} else continue; }   /* healing */
      S[b]+=1;                                                      /* stretching */
      ten=S[b]+d;                                                   /* tension */
      if(ten>=TH){BR[b]=t+HEAL;nb++;continue;}                      /* tearing */
      FX[i]+=ten*EX[k];FY[i]+=ten*EY[k];FX[q]-=ten*EX[k];FY[q]-=ten*EY[k];
    }
    for(i=0;i<N;i++){WX[i]+=A*(FX[i]-KS*WX[i]);WY[i]+=A*(FY[i]-KS*WY[i]);}   /* moving */
    tears+=nb;
    if(nb){ if(quiet>GAP){bursts++;bs=0;} bs+=nb;quiet=0; }
    else { if(quiet==GAP&&bs>0){ if(bs>bmax)bmax=bs;bins[bs<2?0:bs<10?1:bs<100?2:bs<1000?3:4]++;bs=0;} quiet++; }
    if(t%DT==0){long torn=0,nw=0;double wm=0,ts=0,tm=0;
      for(i=0;i<N;i++){double a=sqrt(WX[i]*WX[i]+WY[i]*WY[i]);if(a>wm)wm=a;
        for(k=0;k<3;k++){int b=3*i+k,q=NB[b];if(BR[b]){torn++;continue;}
          {double ten=S[b]+EX[k]*(WX[q]-WX[i])+EY[k]*(WY[q]-WY[i]);ts+=ten;nw++;if(ten>tm)tm=ten;}}}
      printf("t=%ld tears=%ld bursts=%ld [%ld %ld %ld %ld %ld] max=%ld torn=%ld tension=%.0f/%.0f wmax=%.0f\n",
             t,tears,bursts,bins[0],bins[1],bins[2],bins[3],bins[4],bmax,torn,ts/nw,tm,wm);
      bursts=0;memset(bins,0,sizeof bins);bmax=0;tears=0;}
  }
  {const char*f=sarg(c,v,"DUMP");if(f){FILE*o=fopen(f,"w");if(o){for(i=0;i<N;i++)
     fprintf(o,"%g %g %d %d %d\n",WX[i],WY[i],BR[3*i]!=0,BR[3*i+1]!=0,BR[3*i+2]!=0);fclose(o);}}}
  }
  return 0;
}

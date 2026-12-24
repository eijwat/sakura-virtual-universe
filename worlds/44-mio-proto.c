// 44 Mio の試作（本体と同じ法則・同じ大きさ）。Python では遅すぎるので C。
// 使い方: gcc -O2 -o mio 44-mio-proto.c && ./mio <種子の整数> <刻数> [M=96 TH=8000 LIFT=500 C=16384 K=3 PLAT=0 NOISE=64 DT=100000 SNAP=0]
//   LIFT  すべった升の地面が上がる量      C  削れる量 = 水 × 落差 ÷ C
//   K     河口の数                        PLAT, NOISE  誕生時の高さ = PLAT + 0〜NOISE−1
//   SNAP=1 で最後に川の絵（@ 河口、# + : 流れの多い升、o 水が止まっている升）
// 出力（DT 刻ごと）: 刻、地震の回数と最大、高さの平均と最大、陸にある水、水が止まっている升の数、
//   chan = 流れ 64 以上の升の数、new = そのうち前の報告では chan でなかった数、moved = 流域が変わった升の数、
//   basins = どの河口にも（いまは）つながらない升の数と、河口ごとの流域の升の数、in = 河口ごとに 1 刻に届く水（平均）
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static uint32_t ra;
static double rnd(void){ ra += 0x6D2B79F5u; uint32_t t = ra; t = (t ^ (t >> 15)) * (t | 1u); t ^= t + (t ^ (t >> 7)) * (t | 61u); return (double)(t ^ (t >> 14)) / 4294967296.0; }
int M=96, TH=8000, LIFT=500, C=16384, SNAP=0, K=3, PLAT=0, NOISE=64; long NTICK, DT=100000;
int main(int argc, char **argv){
  ra = (uint32_t)atoi(argv[1]); NTICK = atol(argv[2]);
  for (int i = 3; i < argc; i++){ char *e = strchr(argv[i], '='); *e = 0; long v = atol(e+1);
    if(!strcmp(argv[i],"M"))M=v; else if(!strcmp(argv[i],"TH"))TH=v; else if(!strcmp(argv[i],"LIFT"))LIFT=v; else if(!strcmp(argv[i],"C"))C=v;
    else if(!strcmp(argv[i],"SNAP"))SNAP=v; else if(!strcmp(argv[i],"DT"))DT=v; else if(!strcmp(argv[i],"K"))K=v;
    else if(!strcmp(argv[i],"PLAT"))PLAT=v; else if(!strcmp(argv[i],"NOISE"))NOISE=v; }
  int N = M*M;
  int *F = malloc(sizeof(int)*N); long long *H = calloc(N+1, sizeof(long long)), *dH = malloc(sizeof(long long)*N);
  long long *W = calloc(N+1, sizeof(long long)), *nW = malloc(sizeof(long long)*(N+1)), *FL = calloc(N, sizeof(long long));
  int *act = malloc(sizeof(int)*N), *nxt = malloc(sizeof(int)*N), *sh = malloc(sizeof(int)*N), *st = calloc(N, sizeof(int)), *DIR = malloc(sizeof(int)*N), *BAS = malloc(sizeof(int)*N);
  int (*NB)[4] = malloc(sizeof(int[4])*N); char *ch = calloc(N,1), *pch = calloc(N,1), *isM = calloc(N,1); int *pb = calloc(N, sizeof(int));
  int mouth[16]; long long got[16] = {0};
  for (int i = 0; i < N; i++) F[i] = (int)(rnd()*TH);
  for (int i = 0; i < N; i++) H[i] = PLAT + (int)(rnd()*NOISE);
  for (int k = 0; k < K; k++){ int c; do c = (int)(rnd()*N); while (isM[c]); isM[c] = k+1; mouth[k] = c; H[c] = 0; }
  H[N] = (long long)1 << 60;
  for (int c = 0; c < N; c++){ int x = c % M, y = c / M;
    NB[c][0] = x+1<M ? c+1 : N; NB[c][1] = y+1<M ? c+M : N; NB[c][2] = x>0 ? c-1 : N; NB[c][3] = y>0 ? c-M : N; }
  int na = 0, stamp = 0; long qsz = 0, qmax = 0, nq = 0;
  for (long tick = 1; tick <= NTICK; tick++){
    if (na > 0){
      for (int k = 0; k < na; k++) sh[k] = F[act[k]] / 5;
      for (int k = 0; k < na; k++){ F[act[k]] = 0; H[act[k]] += LIFT; }
      stamp++; int n = 0;
      for (int k = 0; k < na; k++){ int c = act[k]; for (int d = 0; d < 4; d++){ int j = NB[c][d]; if (j < N){ F[j] += sh[k]; if (st[j] != stamp){ st[j] = stamp; nxt[n++] = j; } } } }
      int m = 0; for (int k = 0; k < n; k++){ int j = nxt[k]; if (F[j] >= TH) nxt[m++] = j; }
      qsz += na; int *t = act; act = nxt; nxt = t; na = m;
      if (na == 0){ nq++; if (qsz > qmax) qmax = qsz; qsz = 0; }
    } else {
      for (int i = 0; i < N; i++){ F[i]++; if (F[i] >= TH) act[na++] = i; }
    }
    for (int k = 0; k < K; k++) H[mouth[k]] = 0;
    memset(nW, 0, sizeof(long long)*(N+1));
    for (int c = 0; c < N; c++){
      if (isM[c]){ got[isM[c]-1] += W[c] + 1; dH[c] = 0; FL[c] = W[c] + 1; DIR[c] = -1 - isM[c]; continue; }
      long long h = H[c], w = W[c] + 1, m = H[NB[c][0]]; int k = 1, first = 0;
      for (int d = 1; d < 4; d++){ long long v = H[NB[c][d]]; if (v < m){ m = v; k = 1; first = d; } else if (v == m) k++; }
      dH[c] = 0;
      if (m < h){ long long d = h - m, g = w / k, e = w * d / C; if (e > d - 1) e = d - 1;
        for (int q = 0; q < 4; q++) if (H[NB[c][q]] == m) nW[NB[c][q]] += g;
        nW[c] += w - g*k; FL[c] = w; dH[c] -= e; DIR[c] = NB[c][first];
      } else { nW[c] += w; long long r = m - h + 1; dH[c] += w < r ? w : r; FL[c] = 0; DIR[c] = -1; }
    }
    for (int c = 0; c < N; c++) H[c] += dH[c];
    long long *t2 = W; W = nW; nW = t2; W[N] = 0;
    if (tick % DT == 0){
      long long sum = 0, mx = 0, wat = 0; int pits = 0, nch = 0, nnew = 0, bc[17] = {0}, moved = 0;
      for (int c = 0; c < N; c++) BAS[c] = -1;
      for (int c = 0; c < N; c++){ int j = c, steps = 0; while (BAS[j] < 0 && DIR[j] >= 0 && steps < N){ j = DIR[j]; steps++; }
        int b = BAS[j] >= 0 ? BAS[j] : DIR[j] <= -2 ? -2 - DIR[j] + 1 : 0; j = c; steps = 0; while (BAS[j] < 0 && DIR[j] >= 0 && steps < N){ BAS[j] = b; j = DIR[j]; steps++; } if (BAS[j] < 0) BAS[j] = b; }
      for (int c = 0; c < N; c++){ bc[BAS[c]]++; if (BAS[c] != pb[c]) moved++; pb[c] = BAS[c]; sum += H[c]; if (H[c] > mx) mx = H[c]; wat += W[c]; if (FL[c] == 0) pits++; ch[c] = FL[c] >= 64; if (ch[c]){ nch++; if (!pch[c]) nnew++; } }
      memcpy(pch, ch, N);
      printf("t %ld q %ld qmax %ld meanH %lld maxH %lld water %lld pits %d chan %d new %d moved %d basins", tick, nq, qmax, sum/N, mx, wat, pits, nch, nnew, moved);
      for (int k = 0; k <= K; k++) printf(" %d", bc[k]);
      printf(" in"); for (int k = 0; k < K; k++){ printf(" %lld", got[k] / DT); got[k] = 0; }
      printf("\n"); fflush(stdout); nq = 0; qmax = 0;
    }
  }
  if (SNAP){ for (int y = 0; y < M; y += 1){ for (int x = 0; x < M; x++){ int c = y*M+x; long long f = FL[c]; putchar(isM[c] ? '@' : f >= 1024 ? '#' : f >= 256 ? '+' : f >= 64 ? ':' : f == 0 ? 'o' : '.'); } putchar('\n'); } }
  return 0;
}

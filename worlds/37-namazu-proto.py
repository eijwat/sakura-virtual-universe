# 37 Namazu の試作（本体と同じ法則。静かな刻はまとめて飛ばす）
# 使い方: python3 37-namazu-proto.py <種子の整数> <地震の回数> [M=96 TH=8000 DIV=5 REP=20000 EDGE=1]
#   M    一辺の升の数
#   TH   すべるしきい値（1 刻に 1 ずつたまる）
#   DIV  すべった升は、ひずみ ÷ DIV（切り捨て）を四方の隣へ渡す
#   EDGE 1 = 縁がある（縁の外へ渡した分は消える）、0 = トーラス
# 出力（REP 回の地震ごと）: 刻、たまる刻の割合、地震の大きさ（すべりの回数）の平均・最大、
#   大きさ別の回数 [1, 2-9, 10-99, 100-999, 1000-]、いちばん長い地震の刻数、
#   ひずみの平均/TH、隣どうしのひずみの差の平均/TH（小さいほど、そろった地域ができている）
import sys

def mulberry32(a):
    def r():
        nonlocal a
        a = (a + 0x6D2B79F5) & 0xFFFFFFFF
        t = a
        t = ((t ^ (t >> 15)) * (t | 1)) & 0xFFFFFFFF
        t ^= (t + (((t ^ (t >> 7)) * (t | 61)) & 0xFFFFFFFF)) & 0xFFFFFFFF
        return ((t ^ (t >> 14)) & 0xFFFFFFFF) / 4294967296
    return r

seed = int(sys.argv[1]); NQ = int(sys.argv[2])
P = dict(M=96, TH=8000, DIV=5, REP=20000, EDGE=1)
for a in sys.argv[3:]:
    k, v = a.split('='); P[k] = int(v)
M = P['M']; TH = P['TH']; DIV = P['DIV']; REP = P['REP']; EDGE = P['EDGE']
N = M * M
rnd = mulberry32(seed)
F = [int(rnd() * TH) for _ in range(N)]
NB = []
for i in range(N):
    x = i % M; y = i // M; l = []
    for dx, dy in ((1, 0), (0, 1), (-1, 0), (0, -1)):
        xx = x + dx; yy = y + dy
        if EDGE:
            if 0 <= xx < M and 0 <= yy < M: l.append(yy * M + xx)
        else:
            l.append((yy % M) * M + xx % M)
    NB.append(l)

base = 0          # 全員に足した量（F[i] + base が本当のひずみ）
tick = 0; loadt = 0
bins = [0] * 5; tot = 0; mx = 0; mxd = 0; lt0 = 0; t0 = 0
for q in range(1, NQ + 1):
    thr = TH - base
    m = max(F)
    if m < thr:
        k = thr - m; base += k; tick += k; loadt += k; thr = TH - base
    act = [i for i in range(N) if F[i] >= thr]
    size = 0; dur = 0
    while act:
        dur += 1; tick += 1; size += len(act)
        sh = [(F[i] + base) // DIV for i in act]
        for i in act: F[i] = -base
        cand = set()
        for i, s in zip(act, sh):
            for j in NB[i]:
                F[j] += s; cand.add(j)
        act = sorted(j for j in cand if F[j] >= thr)
    tot += size
    if size > mx: mx = size
    if dur > mxd: mxd = dur
    bins[0 if size < 2 else 1 if size < 10 else 2 if size < 100 else 3 if size < 1000 else 4] += 1
    if q % REP == 0:
        s = sum(F) / N + base
        d = 0; c = 0
        for y in range(M):
            for x in range(M - 1):
                d += abs(F[y * M + x] - F[y * M + x + 1]); c += 1
        print('q', q, 'tick', tick, 'load', round((loadt - lt0) / (tick - t0), 3), 'mean', round(tot / REP, 2),
              'max', mx, 'bins', bins, 'dur', mxd, 'F', round(s / TH, 3), 'dF', round(d / c / TH, 3))
        sys.stdout.flush()
        bins = [0] * 5; tot = 0; mx = 0; mxd = 0; lt0 = loadt; t0 = tick

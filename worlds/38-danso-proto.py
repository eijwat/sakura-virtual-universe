# 38 Danso の試作（本体と同じ法則・同じ大きさ。静かな刻はまとめて飛ばす）
# 使い方: python3 38-danso-proto.py <種子の整数> <地震の回数> [M=96 TH=8000 BASE=5 WMIN=2 REP=50000 SNAP=0]
#   BASE 線の強さの初めの値（升は ひずみ × 強さ ÷ (5×BASE) を各隣へ渡す）
#   WMIN 線の強さの下限（上限は 2×BASE − WMIN）。WMIN=BASE なら学習なし（= Namazu）
#   SNAP 1 = 最後に、升ごとのいちばん強い線の向きを文字で出す（. は強い線なし。同じ強さなら東・南・西・北の順）
# 出力（REP 回の地震ごと）: 刻、地震の大きさの平均・最大、大きさ別の回数 [1, 2-9, 10-99, 100-999, 1000-]、
#   いちばん長い地震の刻数、学習の回数、向き別の強い線（強さ BASE+3 以上）の数 [東, 南, 西, 北]、
#   そろい（強い線の先の升も、同じ向きに強い線を持つ割合）、
#   入れ替わり（前の報告から、強い・強くないが変わった線の数）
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
P = dict(M=96, TH=8000, BASE=5, WMIN=2, REP=50000, SNAP=0)
for a in sys.argv[3:]:
    k, v = a.split('='); P[k] = int(v)
M = P['M']; TH = P['TH']; BASE = P['BASE']; WMIN = P['WMIN']; REP = P['REP']
N = M * M; DEN = 5 * BASE; STRONG = BASE + 3
rnd = mulberry32(seed)
F = [int(rnd() * TH) for _ in range(N)]
NB = []
for i in range(N):
    x = i % M; y = i // M; l = []
    for dx, dy in ((1, 0), (0, 1), (-1, 0), (0, -1)):     # 東、南、西、北
        xx = x + dx; yy = y + dy
        l.append(yy * M + xx if 0 <= xx < M and 0 <= yy < M else -1)
    NB.append(l)
W = [[BASE] * 4 for _ in range(N)]

base = 0; tick = 0
bins = [0] * 5; tot = 0; mx = 0; mxd = 0; learn = 0
prev = [0] * (4 * N)
for q in range(1, NQ + 1):
    thr = TH - base
    m = max(F)
    if m < thr:
        k = thr - m; base += k; tick += k; thr = TH - base
    act = [i for i in range(N) if F[i] >= thr]
    size = 0; dur = 0
    while act:
        dur += 1; tick += 1; size += len(act)
        sh = [F[i] + base for i in act]
        for i in act: F[i] = -base
        cand = set()
        for i, s in zip(act, sh):
            w = W[i]; nb = NB[i]
            for d in range(4):
                j = nb[d]
                if j >= 0:
                    F[j] += s * w[d] // DEN; cand.add(j)
        nxt = set(j for j in cand if F[j] >= thr)
        for i in act:
            w = W[i]; nb = NB[i]
            for d in range(4):
                e = (d + 2) % 4
                if nb[d] >= 0 and nb[e] >= 0 and nb[d] in nxt and nb[e] not in nxt and w[e] > WMIN:
                    w[d] += 1; w[e] -= 1; learn += 1
        act = sorted(nxt)
    tot += size
    if size > mx: mx = size
    if dur > mxd: mxd = dur
    bins[0 if size < 2 else 1 if size < 10 else 2 if size < 100 else 3 if size < 1000 else 4] += 1
    if q % REP == 0:
        cur = [1 if v >= STRONG else 0 for w in W for v in w]
        st = [0] * 4; al = 0; n = 0
        for i in range(N):
            for d in range(4):
                if cur[4 * i + d]:
                    st[d] += 1; j = NB[i][d]
                    if j >= 0:
                        n += 1
                        if cur[4 * j + d]: al += 1
        ch = sum(1 for a, b in zip(cur, prev) if a != b)
        prev = cur
        print('q', q, 'tick', tick, 'mean', round(tot / REP, 1), 'max', mx, 'bins', bins, 'dur', mxd,
              'learn', learn, 'lean', st, 'align', round(al / max(1, n), 3), 'changed', ch)
        sys.stdout.flush()
        bins = [0] * 5; tot = 0; mx = 0; mxd = 0; learn = 0
if P['SNAP']:
    for y in range(M):
        r = ''
        for x in range(M):
            w = W[y * M + x]; b = max(range(4), key=lambda e: w[e])
            r += '>v<^'[b] if w[b] >= STRONG else '.'
        print(r)

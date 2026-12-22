# 39 Fukami の試作（本体と同じ法則・同じ大きさ。静かな刻はまとめて飛ばす）
# 使い方: python3 39-fukami-proto.py <種子の整数> <地震の回数> [M=128 L=8 TH=8000 TM=4 A=1 B=2 C=1 DEN=10 REP=20000]
#   L   層の数（0 = 地表。層 k は一辺 M/2^k 升。L=1 なら Namazu と同じ形だが、落ちる 1/5 が消える）
#   TM  一段深くなるごとのしきい値の倍率
#   深い升がすべると: 隣それぞれに A/DEN、真下の升に B/DEN、真上の四升それぞれに C/DEN
# 出力（REP 回の地震ごと）: 刻、地震の大きさ（地表のすべりの回数）の平均・最大、
#   大きさ別の回数 [1, 2-9, 10-99, 100-999, 1000-9999, 10000-]、いちばん長い地震の刻数、
#   層ごとのすべりの回数、地表の升ごとのすべりの回数の 10%・50%・90% 点
# 最後に、深い層（下から三つ）がすべった刻の間隔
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
P = dict(M=128, L=8, TH=8000, TM=4, A=1, B=2, C=1, DEN=10, REP=20000)
for a in sys.argv[3:]:
    k, v = a.split('='); P[k] = int(v)
M = P['M']; L = P['L']; TH = P['TH']; TM = P['TM']; A = P['A']; B = P['B']; C = P['C']; DEN = P['DEN']; REP = P['REP']
rnd = mulberry32(seed)
size = [M >> k for k in range(L)]
off = [0]
for k in range(L): off.append(off[-1] + size[k] * size[k])
NT = off[-1]; N0 = off[1]
lev = [0] * NT; NB = [None] * NT; PAR = [-1] * NT; CH = [None] * NT; THR = [0] * NT
for k in range(L):
    S = size[k]
    for y in range(S):
        for x in range(S):
            i = off[k] + y * S + x; lev[i] = k; THR[i] = TH * TM ** k
            NB[i] = [off[k] + yy * S + xx for xx, yy in ((x + 1, y), (x, y + 1), (x - 1, y), (x, y - 1))
                     if 0 <= xx < S and 0 <= yy < S]
            if k + 1 < L: PAR[i] = off[k + 1] + (y // 2) * size[k + 1] + x // 2
            if k > 0:
                S2 = size[k - 1]
                CH[i] = [off[k - 1] + (2 * y + dy) * S2 + 2 * x + dx for dy in (0, 1) for dx in (0, 1)]
F = [int(rnd() * TH) for _ in range(N0)] + [0] * (NT - N0)   # 地表は base を引いた値で持つ

base = 0; tick = 0
bins = [0] * 6; tot = 0; mx = 0; mxd = 0; lc = [0] * L; cnt = [0] * N0
last = [0] * L; gaps = [[] for _ in range(L)]
for q in range(1, NQ + 1):
    thr = TH - base
    m = max(F[:N0])
    if m < thr:
        k = thr - m; base += k; tick += k; thr = TH - base
    act = [i for i in range(N0) if F[i] >= thr]
    sz = 0; dur = 0
    while act:
        dur += 1; tick += 1
        sh = []
        for i in act:
            if i < N0: sh.append(F[i] + base); F[i] = -base; sz += 1; cnt[i] += 1
            else: sh.append(F[i]); F[i] = 0
            lc[lev[i]] += 1
        cand = set()
        for i, s in zip(act, sh):
            p = PAR[i]
            if i < N0:
                g = s // 5
                for j in NB[i]: F[j] += g; cand.add(j)
                if p >= 0: F[p] += g; cand.add(p)
            else:
                k = lev[i]
                if k >= L - 3: gaps[k].append(tick - last[k]); last[k] = tick
                g = s * A // DEN
                for j in NB[i]: F[j] += g; cand.add(j)
                if p >= 0: F[p] += s * B // DEN; cand.add(p)
                g = s * C // DEN
                for j in CH[i]: F[j] += g; cand.add(j)
        act = sorted(j for j in cand if (F[j] >= thr if j < N0 else F[j] >= THR[j]))
    tot += sz
    if sz > mx: mx = sz
    if dur > mxd: mxd = dur
    bins[0 if sz < 2 else 1 if sz < 10 else 2 if sz < 100 else 3 if sz < 1000 else 4 if sz < 10000 else 5] += 1
    if q % REP == 0:
        cs = sorted(cnt)
        print('q', q, 'tick', tick, 'mean', round(tot / REP, 1), 'max', mx, 'bins', bins, 'dur', mxd,
              'levels', lc, 'cell', cs[N0 // 10], cs[N0 // 2], cs[9 * N0 // 10])
        sys.stdout.flush()
        bins = [0] * 6; tot = 0; mx = 0; mxd = 0; lc = [0] * L; cnt = [0] * N0
for k in range(max(1, L - 3), L):
    print('gaps level', k, gaps[k][-40:])

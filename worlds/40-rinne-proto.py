# 40 Rinne の試作（本体と同じ法則。静かな刻はまとめて飛ばす）
# 使い方: python3 40-rinne-proto.py <種子の整数> <地震の回数> [M=96 K=4 TH=8000 LOAD=1 REP=20000]
#   K    層の数（層 k の升は、層 k+1 の同じ場所の升に渡す。最後の層は最初の層へ）
#   LOAD 1 = 全部の層にひずみがたまる、0 = 層 0 だけにたまる
# 出力（REP 回の地震ごと）: 刻、地震の大きさ（すべりの回数）の平均・最大、
#   大きさ別の回数 [1, 2-9, 10-99, 100-999, 1000-9999, 10000-]、いちばん長い地震の刻数、
#   層ごとのすべりの回数、層ごとの平均ひずみ、
#   corr = 層 k と層 k+1 の同じ場所のひずみの相関（K 個）、
#   fwd/bwd = ある刻の層 k のすべりの数 × 次の刻の層 k+1 のすべりの数の和 ÷ 同じく層 k−1 との和
#             （1 より大きいと、すべりが輪の向きに層を移っている）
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
P = dict(M=96, K=4, TH=8000, LOAD=1, REP=20000)
for a in sys.argv[3:]:
    k, v = a.split('='); P[k] = int(v)
M = P['M']; K = P['K']; TH = P['TH']; LOAD = P['LOAD']; REP = P['REP']
N = M * M; NT = N * K
rnd = mulberry32(seed)
F = [int(rnd() * TH) for _ in range(NT)]          # たまる層は base を引いた値で持つ
NL = NT if LOAD else N                             # たまる升の数（番号の若い側）
NB = []
for i in range(NT):
    l = i // N; c = i % N; x = c % M; y = c // M
    nb = [l * N + yy * M + xx for xx, yy in ((x + 1, y), (x, y + 1), (x - 1, y), (x, y - 1)) if 0 <= xx < M and 0 <= yy < M]
    nb.append(((l + 1) % K) * N + c)
    NB.append(nb)

def corr(a, b):
    n = len(a); ma = sum(a) / n; mb = sum(b) / n
    sa = sum((u - ma) ** 2 for u in a); sb = sum((u - mb) ** 2 for u in b)
    return sum((u - ma) * (v - mb) for u, v in zip(a, b)) / ((sa * sb) ** 0.5 or 1)

base = 0; tick = 0
bins = [0] * 6; tot = 0; mx = 0; mxd = 0; lc = [0] * K; fw = 0; bw = 0
for q in range(1, NQ + 1):
    thr = TH - base
    m = max(F[:NL])
    if m < thr:
        k = thr - m; base += k; tick += k; thr = TH - base
    act = [i for i in range(NL) if F[i] >= thr]
    sz = 0; dur = 0; pp = None
    while act:
        dur += 1; tick += 1; sz += len(act)
        per = [0] * K
        sh = []
        for i in act:
            if i < NL: sh.append(F[i] + base); F[i] = -base
            else: sh.append(F[i]); F[i] = 0
            per[i // N] += 1
        for l in range(K): lc[l] += per[l]
        if pp:
            for l in range(K): fw += pp[l] * per[(l + 1) % K]; bw += pp[l] * per[(l - 1) % K]
        pp = per
        cand = set()
        for i, s in zip(act, sh):
            g = s // 5
            for j in NB[i]: F[j] += g; cand.add(j)
        act = sorted(j for j in cand if F[j] >= (thr if j < NL else TH))
    tot += sz
    if sz > mx: mx = sz
    if dur > mxd: mxd = dur
    bins[0 if sz < 2 else 1 if sz < 10 else 2 if sz < 100 else 3 if sz < 1000 else 4 if sz < 10000 else 5] += 1
    if q % REP == 0:
        T = [[F[l * N + c] + (base if l * N < NL else 0) for c in range(N)] for l in range(K)]
        print('q', q, 'tick', tick, 'mean', round(tot / REP, 1), 'max', mx, 'bins', bins, 'dur', mxd, 'layers', lc,
              'strain', [round(sum(t) / N) for t in T], 'corr', [round(corr(T[l], T[(l + 1) % K]), 2) for l in range(K)],
              'fwd/bwd', round(fw / max(1, bw), 3))
        sys.stdout.flush()
        bins = [0] * 6; tot = 0; mx = 0; mxd = 0; lc = [0] * K; fw = 0; bw = 0

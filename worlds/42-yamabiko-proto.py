# 42 Yamabiko の試作（本体と同じ法則・同じ大きさ。静かな刻はまとめて飛ばす）
# 使い方: python3 42-yamabiko-proto.py <種子の整数> <刻数> [M=96 K=4 TH=8000 D=120 DT=100000]
#   D   次の板へ渡したひずみが届くまでの刻数（1 = 次の刻に届く = Rinne）
#   DT  報告の間隔（刻）
# 出力（DT 刻ごと）: 刻、地震の回数、地震の大きさ（すべりの回数）の平均・最大、
#   大きさ別の回数 [1, 2-9, 10-99, 100-999, 1000-9999, 10000-]、いちばん長い地震の刻数、
#   板ごとのすべりの回数、飛んでいる途中のひずみの量、
#   echo = ある刻の板 k のすべりの数 × D 刻後の板 k+1 のすべりの数の和 ÷ 同じく板 k−1 との和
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

seed = int(sys.argv[1]); NTICK = int(sys.argv[2])
P = dict(M=96, K=4, TH=8000, D=120, DT=100000)
for a in sys.argv[3:]:
    k, v = a.split('='); P[k] = int(v)
M = P['M']; K = P['K']; TH = P['TH']; D = P['D']; DT = P['DT']
N = M * M; NT = N * K
rnd = mulberry32(seed)
F = [int(rnd() * TH) for _ in range(NT)]          # base を引いた値
NB = []; NX = []
for i in range(NT):
    l = i // N; c = i % N; x = c % M; y = c // M
    NB.append([l * N + yy * M + xx for xx, yy in ((x + 1, y), (x, y + 1), (x - 1, y), (x, y - 1)) if 0 <= xx < M and 0 <= yy < M])
    NX.append(((l + 1) % K) * N + c)

base = 0; tick = 0; q = 0; nextt = DT
fly = {}            # 届く刻 → [(升, 量)]
rec = {}            # すべりのあった刻 → 板ごとのすべりの数
bins = [0] * 6; tot = 0; mx = 0; mxd = 0; lc = [0] * K; fw = 0; bw = 0; nq = 0
act = []; sz = 0; dur = 0
while tick < NTICK:
    if not act:
        if sz:
            q += 1; nq += 1; tot += sz
            if sz > mx: mx = sz
            if dur > mxd: mxd = dur
            bins[0 if sz < 2 else 1 if sz < 10 else 2 if sz < 100 else 3 if sz < 1000 else 4 if sz < 10000 else 5] += 1
            sz = 0; dur = 0
        # 静かな刻を飛ばす: 次に誰かがしきい値に達する刻か、次に何かが届く刻の手前まで
        k = TH - base - max(F) - 1
        if fly: k = min(k, min(fly) - tick - 1)
        if k > 0: base += k; tick += k
    tick += 1
    cand = set()
    arr = fly.pop(tick, None)
    if arr:
        for j, g in arr: F[j] += g; cand.add(j)
    if act:
        dur += 1; sz += len(act)
        per = [0] * K
        sh = []
        for i in act: sh.append(F[i] + base); F[i] = -base; per[i // N] += 1
        for l in range(K): lc[l] += per[l]
        rec[tick] = per
        old = rec.pop(tick - D, None)
        if old:
            for l in range(K): fw += old[l] * per[(l + 1) % K]; bw += old[l] * per[(l - 1) % K]
        out = fly.setdefault(tick + D, [])
        for i, s in zip(act, sh):
            g = s // 5
            for j in NB[i]: F[j] += g; cand.add(j)
            out.append((NX[i], g))
        thr = TH - base
        act = sorted(j for j in cand if F[j] >= thr)
    else:
        base += 1                                   # たまる
        thr = TH - base
        act = [i for i in range(NT) if F[i] >= thr]
    if len(rec) > 4 * D:
        for t in [t for t in rec if t < tick - D]: del rec[t]
    if tick >= nextt:
        print('t', tick, 'q', q, 'mean', round(tot / max(1, nq), 1), 'max', mx, 'bins', bins, 'dur', mxd, 'plates', lc,
              'flying', sum(g for a in fly.values() for _, g in a), 'echo', round(fw / max(1, bw), 2))
        sys.stdout.flush()
        nextt += DT; bins = [0] * 6; tot = 0; mx = 0; mxd = 0; lc = [0] * K; fw = 0; bw = 0; nq = 0

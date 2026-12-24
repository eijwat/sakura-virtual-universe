# 43 Hikyaku の試作（本体と同じ法則・同じ大きさ。静かな刻はまとめて飛ばす）
# 使い方: python3 43-hikyaku-proto.py <種子の整数> <刻数> [M=96 K=4 TH=8000 D=120 U=100 TMIN=2000 CAP=24000 WD=1 DT=100000]
#   D    次の板へ送ったもの（ひずみと重さ）が届くまでの刻数
#   U    すべるたびに次の板の同じ場所の升へ送る「重さ」（しきい値）
#   TMIN 重さの下限
#   CAP  重さがこれ以上の升は、すべるとき下限を残して全部送る
#   WD   1 = 重さも D 刻かけて届く（本体）、0 = 重さだけはすぐ届く（実験用）
#   DT   報告の間隔（刻）
# 出力（DT 刻ごと）: 刻、地震の回数、地震の大きさ（すべりの回数）の平均・最大、1 万以上の地震の数、
#   いちばん長い地震の刻数、まるごと送った回数、heavy = 重さ 2×TH 以上の升の数（板ごと）と、どの板にもない場所の数、
#   same = 隣り合う場所で「重い板」が同じである割合、道の途中のひずみと重さ、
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
P = dict(M=96, K=4, TH=8000, D=120, U=100, TMIN=2000, CAP=24000, WD=1, DT=100000)
for a in sys.argv[3:]:
    k, v = a.split('='); P[k] = int(v)
M = P['M']; K = P['K']; TH = P['TH']; D = P['D']; U = P['U']; TMIN = P['TMIN']; CAP = P['CAP']; WD = P['WD']; DT = P['DT']
N = M * M; NT = N * K
rnd = mulberry32(seed)
T = [TH] * NT                                      # 重さ（しきい値）
X = [int(rnd() * TH) - TH for _ in range(NT)]      # ひずみ − 重さ − base。X >= −base ですべる
NB = []; NX = []
for i in range(NT):
    l = i // N; c = i % N; x = c % M; y = c // M
    NB.append([l * N + yy * M + xx for xx, yy in ((x + 1, y), (x, y + 1), (x - 1, y), (x, y - 1)) if 0 <= xx < M and 0 <= yy < M])
    NX.append(((l + 1) % K) * N + c)

def report():
    h = []
    for c in range(N):
        b = max(range(K), key=lambda l: T[l * N + c])
        h.append(b if T[b * N + c] >= 2 * TH else K)
    same = 0; n = 0
    for c in range(N):
        if c % M + 1 < M: n += 1; same += h[c] == h[c + 1]
        if c + M < N: n += 1; same += h[c] == h[c + M]
    print('t', tick, 'q', nq, 'mean', round(tot / max(1, nq), 1), 'max', mx, 'big', big, 'dur', mxd, 'handed', brk,
          'heavy', [h.count(l) for l in range(K + 1)], 'same', round(same / n, 2),
          'fly', sum(g for a in fly.values() for _, g, _ in a), sum(u for a in fly.values() for _, _, u in a),
          'echo', round(fw / max(1, bw), 2))
    sys.stdout.flush()

base = 0; tick = 0; nextt = DT
fly = {}            # 届く刻 → [(升, ひずみ, 重さ)]
rec = {}
tot = 0; mx = 0; mxd = 0; big = 0; brk = 0; fw = 0; bw = 0; nq = 0
act = []; sz = 0; dur = 0
while tick < NTICK:
    if not act:
        if sz:
            nq += 1; tot += sz
            if sz > mx: mx = sz
            if dur > mxd: mxd = dur
            if sz >= 10000: big += 1
            sz = 0; dur = 0
        k = -base - max(X) - 1
        if fly: k = min(k, min(fly) - tick - 1)
        if k > 0: base += k; tick += k
    tick += 1
    cand = set()
    arr = fly.pop(tick, None)
    if arr:
        for j, g, u in arr: X[j] += g - u; T[j] += u; cand.add(j)
    if act:
        dur += 1; sz += len(act)
        per = [0] * K
        sh = []; give = []
        for i in act:
            t = T[i]; sh.append(X[i] + t + base); per[i // N] += 1
            if t >= CAP: give.append(t - TMIN); brk += 1
            elif t - U >= TMIN: give.append(U)
            else: give.append(0)
        rec[tick] = per
        old = rec.pop(tick - D, None)
        if old:
            for l in range(K): fw += old[l] * per[(l + 1) % K]; bw += old[l] * per[(l - 1) % K]
        out = fly.setdefault(tick + D, [])
        for i, s, u in zip(act, sh, give):
            T[i] -= u
            X[i] = -base - T[i]                      # ひずみ 0
            cand.add(i)
        for i, s, u in zip(act, sh, give):
            g = s // 5
            for j in NB[i]: X[j] += g; cand.add(j)
            if WD: out.append((NX[i], g, u))
            else:
                j = NX[i]; out.append((j, g, 0)); T[j] += u; X[j] -= u
        lim = -base
        act = sorted(j for j in cand if X[j] >= lim)
    else:
        base += 1                                   # たまる
        lim = -base
        act = [i for i in range(NT) if X[i] >= lim]
    if len(rec) > 4 * D:
        for t in [t for t in rec if t < tick - D]: del rec[t]
    if tick >= nextt:
        report(); nextt += DT; tot = 0; mx = 0; mxd = 0; big = 0; brk = 0; fw = 0; bw = 0; nq = 0

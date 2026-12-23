# 41 Tasuki の試作（本体と同じ法則・同じ大きさ。静かな刻はまとめて飛ばす）
# 使い方: python3 41-tasuki-proto.py <種子の整数> <刻数> [M=96 K=4 TH=8000 U=100 TMIN=2000 CAP=24000 DT=20000]
#   U    すべるたびに次の板の同じ場所の升へ渡す「重さ」（しきい値）
#   TMIN 重さの下限
#   CAP  重さがこれ以上の升は、すべるとき下限を残して全部渡す（0 = この規則なし）
#   DT   報告の間隔（刻）
# 出力（DT 刻ごと）: 刻、地震の回数、その間の最大の地震（すべりの回数）と 1 万以上の地震の数、
#   まるごと渡した回数、heavy = 重さ 2×TH 以上の升の数（板ごと）と、どの板にもない場所の数、
#   same = 隣り合う場所で「重い板」が同じである割合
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
P = dict(M=96, K=4, TH=8000, U=100, TMIN=2000, CAP=24000, DT=20000)
for a in sys.argv[3:]:
    k, v = a.split('='); P[k] = int(v)
M = P['M']; K = P['K']; TH = P['TH']; U = P['U']; TMIN = P['TMIN']; CAP = P['CAP']; DT = P['DT']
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
    print('t', tick, 'q', q, 'max', mx, 'big', big, 'handed', brk, 'heavy', [h.count(l) for l in range(K + 1)], 'same', round(same / n, 2))
    sys.stdout.flush()

base = 0; tick = 0; q = 0; mx = 0; big = 0; brk = 0; nextt = DT
while tick < NTICK:
    m = max(X)
    if m < -base:
        k = -base - m; base += k; tick += k
    lim = -base
    act = [i for i in range(NT) if X[i] >= lim]
    sz = 0; q += 1
    while act:
        tick += 1; sz += len(act)
        sh = [X[i] + T[i] + base for i in act]
        give = []
        for i in act:
            t = T[i]
            if CAP and t >= CAP: give.append(t - TMIN); brk += 1
            elif t - U >= TMIN: give.append(U)
            else: give.append(0)
        for i in act: X[i] = -base - T[i]            # ひずみ 0
        cand = set(act)
        for i, s in zip(act, sh):
            g = s // 5
            for j in NB[i]: X[j] += g; cand.add(j)
            j = NX[i]; X[j] += g; cand.add(j)
        for i, u in zip(act, give):
            if u:
                j = NX[i]
                T[i] -= u; X[i] += u; T[j] += u; X[j] -= u
        act = sorted(j for j in cand if X[j] >= lim)
    if sz > mx: mx = sz
    if sz >= 10000: big += 1
    if tick >= nextt:
        report(); nextt += DT; mx = 0; big = 0; brk = 0

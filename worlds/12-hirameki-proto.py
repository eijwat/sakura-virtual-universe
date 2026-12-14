# Hirameki (cosmo 12) prototype — same laws as worlds/12-hirameki.html
# python3 worlds/12-hirameki-proto.py <seed int> <ticks> [M=48 BLACK=0.25 RF=4 FT=100 SLEEP=100 REST=2000 REP=4000]
import sys
seed = int(sys.argv[1]); T = int(sys.argv[2])
P = dict(M=48, BLACK=0.25, RF=4, FT=100, SLEEP=100, REST=2000, REP=4000)
for a in sys.argv[3:]:
    k, v = a.split('='); P[k] = float(v) if '.' in v else int(v)
M = P['M']; RF = P['RF']; FT = P['FT']; SLEEP = P['SLEEP']; REST = P['REST']; REP = P['REP']
N = M * M

def mulberry(a):
    a &= 0xffffffff
    def r():
        nonlocal a
        a = (a + 0x6D2B79F5) & 0xffffffff
        t = a
        t = ((t ^ (t >> 15)) * (t | 1)) & 0xffffffff
        t ^= (t + (((t ^ (t >> 7)) * (t | 61)) & 0xffffffff)) & 0xffffffff
        return ((t ^ (t >> 14)) & 0xffffffff) / 4294967296.0
    return r

rnd = mulberry(seed)
# a card is four bits: 1 top left, 2 top right, 4 bottom right, 8 bottom left
DECK = [5] * 4 + [10] * 4 + [3] * 2 + [6] * 2 + [12] * 2 + [9] * 2 + [15] * 4 + [0] * 4
ORD = [5, 10, 3, 6, 12, 9, 15, 0]
NX = [0] * 16
for k in range(8): NX[ORD[k]] = ORD[(k + 1) % 8]
mask = [DECK[int(rnd() * 24)] for _ in range(N)]
black = [1 if rnd() < P['BLACK'] else 0 for _ in range(N)]
quiet = [int(rnd() * REST) for _ in range(N)]
cnt = [int(rnd() * FT) for _ in range(N)]
ref = [0] * N
CR = []
for i in range(N):
    x = i % M; y = i // M; x1 = (x + 1) % M; y1 = (y + 1) % M
    CR.append((y * M + x, y * M + x1, y1 * M + x1, y1 * M + x))
cA = [0] * N; cB = [0] * N      # white minus black spikes: on the way to a corner, on the way from it
B = 6; bs = M // B
act = []; tired = 0; lone = 0; prev = None; blk = [0] * (B * B)
for t in range(1, T + 1):
    cN = [0] * N; nf = 0
    for i in range(N):
        if ref[i] > 0:
            ref[i] -= 1; quiet[i] += 1; continue
        m = mask[i]; c = CR[i]
        alone = quiet[i] >= REST
        fire = alone
        if not fire and m:
            s = 0
            if m & 1: s += cB[c[0]]
            if m & 2: s += cB[c[1]]
            if m & 4: s += cB[c[2]]
            if m & 8: s += cB[c[3]]
            fire = s >= 1
        if not fire:
            quiet[i] += 1; continue
        sg = -1 if black[i] else 1
        if m & 1: cN[c[0]] += sg
        if m & 2: cN[c[1]] += sg
        if m & 4: cN[c[2]] += sg
        if m & 8: cN[c[3]] += sg
        nf += 1; ref[i] = RF; quiet[i] = 0
        change = alone
        if alone: lone += 1
        cnt[i] += 1
        if cnt[i] >= FT:
            cnt[i] = 0; ref[i] = SLEEP; tired += 1; change = True
        if change: mask[i] = NX[m]
        blk[(i // M // bs) * B + (i % M) // bs] += 1
    cB = cA; cA = cN; act.append(nf)
    if t % REP == 0:
        w = act[-REP:]; mean = sum(w) / REP
        sd = (sum((a - mean) ** 2 for a in w) / REP) ** .5
        corr = '-'
        if prev:
            ma = sum(blk) / 36; mb = sum(prev) / 36
            num = sum((a - ma) * (b - mb) for a, b in zip(blk, prev))
            da = sum((a - ma) ** 2 for a in blk) ** .5; db = sum((b - mb) ** 2 for b in prev) ** .5
            corr = '%.2f' % (num / (da * db + 1e-9))
        print(t, 'firing mean %.1f sd %.1f min %d max %d' % (mean, sd, min(w), max(w)),
              'tired', tired, 'alone', lone, 'block %d..%d' % (min(blk), max(blk)), 'corr', corr,
              'diag %d vee %d cross %d dot %d' % (mask.count(5) + mask.count(10), N - mask.count(5) - mask.count(10) - mask.count(15) - mask.count(0), mask.count(15), mask.count(0)), flush=True)
        prev = blk; blk = [0] * 36; tired = 0; lone = 0

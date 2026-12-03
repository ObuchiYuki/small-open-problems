#!/usr/bin/env python3
"""Verifier for: the best agreement of 2x2 matrix multiplication over F_2
with affine maps is 58/256, and with one-AND circuits is 63/256.

Standard library only, integer arithmetic only.  Exit code 0 iff every check
passes.  Runtime about 1.5 minutes.

Variables: X = [[x0,x1],[x2,x3]], Y = [[x4,x5],[x6,x7]]  (x0 = x11, x4 = y11).
Outputs (XY)_11, (XY)_12, (XY)_21, (XY)_22; output t is bit t of c or U.
"""
import random
import sys
import time

N = 8
FAIL = []


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg, flush=True)
    if not cond:
        FAIL.append(msg)


PAIRS = [(i, j) for i in range(N) for j in range(i + 1, N)]
IDX = {p: k for k, p in enumerate(PAIRS)}


def mono(i, j):
    return 1 << IDX[(min(i, j), max(i, j))]


XV = [[0, 1], [2, 3]]
YV = [[4, 5], [6, 7]]
OUT = [mono(XV[i][0], YV[0][j]) ^ mono(XV[i][1], YV[1][j])
       for i in range(2) for j in range(2)]          # quadratic parts of the outputs


def rank_alt(q):
    rows = [0] * N
    for k, (i, j) in enumerate(PAIRS):
        if q >> k & 1:
            rows[i] |= 1 << j
            rows[j] |= 1 << i
    r = 0
    for c in range(N):
        piv = next((i for i in range(r, N) if rows[i] >> c & 1), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(N):
            if i != r and rows[i] >> c & 1:
                rows[i] ^= rows[r]
        r += 1
    return r


def wedge(a, b):
    q = 0
    for (i, j) in PAIRS:
        if ((a >> i & 1) & (b >> j & 1)) ^ ((a >> j & 1) & (b >> i & 1)):
            q |= mono(i, j)
    return q


def comb(c):
    q = 0
    for t in range(4):
        if c >> t & 1:
            q ^= OUT[t]
    return q


BASE = [comb(c) for c in range(16)]
PTS = [[(m >> i) & 1 for i in range(N)] for m in range(256)]


def MM(x):
    X = [[x[0], x[1]], [x[2], x[3]]]
    Y = [[x[4], x[5]], [x[6], x[7]]]
    return tuple((X[i][0] & Y[0][j]) ^ (X[i][1] & Y[1][j]) for i in range(2) for j in range(2))


def walsh_max(f):
    """max over linear l of |sum_x (-1)^(f(x)+l(x))|, f a 256-entry 0/1 list."""
    a = [1 - 2 * v for v in f]
    h = 1
    while h < 256:
        for i in range(0, 256, 2 * h):
            for j in range(i, i + h):
                u, v = a[j], a[j + h]
                a[j], a[j + h] = u + v, u - v
        h *= 2
    return max(abs(v) for v in a)


def qform_tt(q):
    return [sum(((q >> k) & 1) & x[i] & x[j] for k, (i, j) in enumerate(PAIRS)) & 1 for x in PTS]


def main():
    t0 = time.time()
    # ---- direct counts ----
    n0 = sum(MM(x) == (0, 0, 0, 0) for x in PTS)
    n1 = sum(MM(x) == (x[0] & x[4], 0, 0, 0) for x in PTS)
    check(n0 == 58, "#{XY = 0} = %d (expected 58)" % n0)
    check(n1 == 63, "#{XY = (x11*y11, 0, 0, 0)} = %d (expected 63)" % n1)
    # quadratic parts of outputs match the truth table
    ok = all(tuple(qform_tt(OUT[t])[m] for t in range(4)) == MM(PTS[m]) for m in range(256))
    check(ok, "output polynomials equal the matrix product on all 256 inputs")

    # ---- Claim 1: the bound for affine maps ----
    ranks = [rank_alt(BASE[c]) for c in range(16)]
    hist = {}
    for c in range(1, 16):
        hist[ranks[c]] = hist.get(ranks[c], 0) + 1
    check(hist == {4: 9, 8: 6}, "polar ranks of c.MM, c != 0: %s (expected {4: 9, 8: 6})" % hist)
    for c in range(16):
        wm = walsh_max(qform_tt(BASE[c]))
        if wm != 2 ** (N - ranks[c] // 2):
            check(False, "Walsh maximum of c.MM equals 2^(8 - rank/2) for c = %d" % c)
            break
    else:
        check(True, "Walsh maximum of every c.MM equals 2^(8 - rank/2)")
    cap0 = sum(2 ** (N - ranks[c] // 2) for c in range(16)) // 16
    check(cap0 == 58, "Fourier cap for affine maps = %d/256 (expected 58)" % cap0)

    # ---- Claim 2: every one-AND circuit ----
    ws = sorted({wedge(a, b) for a in range(1, 256) for b in range(a + 1, 256)} - {0})
    check(len(ws) == 10795, "distinct product classes (2-planes of linear forms) = %d (expected 10795)" % len(ws))
    check(all(rank_alt(w) == 2 for w in ws[:200]), "sampled product classes have polar rank 2")
    rcache = {}
    best, arg, hist2 = 0, None, {}
    for w in ws:
        for U in range(1, 16):
            s = 0
            for c in range(16):
                q = BASE[c] ^ (w if bin(c & U).count("1") & 1 else 0)
                r = rcache.get(q)
                if r is None:
                    r = rank_alt(q)
                    rcache[q] = r
                s += 2 ** (N - r // 2)
            assert s % 16 == 0
            v = s // 16
            hist2[v] = hist2.get(v, 0) + 1
            if v > best:
                best, arg = v, (w, U)
    top = sorted(hist2.items(), reverse=True)[:4]
    check(best == 63, "max of the Fourier cap over all %d (plane, U != 0) = %d/256 at %s" % (sum(hist2.values()), best, arg))
    check(arg == (mono(0, 4), 1), "the maximum is attained by the plane span{x11, y11} on output (XY)_11")
    check(top == [(63, 216), (61, 432), (59, 1368), (58, 198)], "top cap values (value: #pairs) %s" % top)
    # the bias bound is sharp on a sample of the forms used
    rng = random.Random(1)
    sample = rng.sample(sorted(rcache), 300)
    check(all(walsh_max(qform_tt(q)) == 2 ** (N - rcache[q] // 2) for q in sample),
          "bias bound 2^(8 - rank/2) equals the Walsh maximum on 300 sampled forms of the search")

    # ---- random one-AND circuits never beat 63 ----
    worst = 0
    for _ in range(300):
        a, b = rng.randrange(512), rng.randrange(512)   # bit 8 = constant
        U = rng.randrange(16)
        A = [(rng.randrange(256), rng.randrange(2)) for _ in range(4)]
        cnt = 0
        for m, x in enumerate(PTS):
            av = (bin(a & 255 & m).count("1") + (a >> 8)) & 1
            bv = (bin(b & 255 & m).count("1") + (b >> 8)) & 1
            g = tuple(((U >> t & 1) & av & bv) ^ ((bin(A[t][0] & m).count("1") + A[t][1]) & 1) for t in range(4))
            cnt += g == MM(x)
        worst = max(worst, cnt)
    check(worst <= 63, "300 random one-AND circuits: best agreement %d <= 63" % worst)

    # ---- peeling ----
    ok = True
    for e1 in (0, 1):
        for e2 in (0, 1):
            for al in (0, 1):
                for be in (0, 1):
                    z = ((e2 ^ 1) & al) ^ ((e1 ^ 1) & be) ^ ((e1 ^ 1) & (e2 ^ 1))
                    ok &= ((al & be) == z) == ((al, be) != (e1, e2))
    check(ok, "zeta equals alpha*beta exactly off the excluded cell (alpha, beta) = (e1, e2)")
    from fractions import Fraction as Fr
    check(Fr(3, 4) ** 4 > Fr(63, 256), "(3/4)^4 = 81/256 > 63/256, so no exact circuit has <= 5 ANDs")
    check(Fr(3, 4) ** 5 > Fr(58, 256), "(3/4)^5 = 243/1024 > 58/256: the affine value alone already gives >= 6")
    check(Fr(3, 4) ** 5 < Fr(63, 256) and Fr(3, 4) ** 6 < Fr(58, 256),
          "neither value excludes 6 ANDs")
    print("total %.1f s" % (time.time() - t0))
    print("ALL CHECKS PASSED" if not FAIL else "%d CHECKS FAILED" % len(FAIL))
    return 0 if not FAIL else 1


if __name__ == "__main__":
    sys.exit(main())

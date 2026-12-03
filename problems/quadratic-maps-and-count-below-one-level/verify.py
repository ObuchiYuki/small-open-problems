#!/usr/bin/env python3
"""Verifier for: an 8-variable quadratic map F' with no nonzero element of
rank <= 2 in its span and MC(F') = 7 < 8 = qMC(F'); and qMC(F5 + F5) = 14
while MC(F5 + F5) <= 12.

Standard library only.  Exit code 0 iff every check passes.
Runtime about 1.5 minutes (most of it is the exhaustive 4+4-variable run of
the key-lemma shadow over every pair of products).
"""
import collections
import random
import sys
import time

FAIL = []


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg, flush=True)
    if not cond:
        FAIL.append(msg)


# ---------------------------------------------------------------- helpers
def tt(n, f):
    return [f([(m >> i) & 1 for i in range(n)]) & 1 for m in range(1 << n)]


def anf(t):
    a = t[:]
    n = len(a).bit_length() - 1
    for i in range(n):
        for m in range(len(a)):
            if m >> i & 1:
                a[m] ^= a[m ^ (1 << i)]
    return a


def degree(t):
    a = anf(t)
    return max([bin(m).count("1") for m in range(len(a)) if a[m]] or [-1])


_PAIRS = {}


def pairs(n):
    if n not in _PAIRS:
        _PAIRS[n] = [(i, j) for i in range(n) for j in range(i + 1, n)]
    return _PAIRS[n]


def qform(t, n):
    a = anf(t)
    return sum(1 << k for k, (i, j) in enumerate(pairs(n)) if a[(1 << i) | (1 << j)])


def rank_alt(q, n):
    rows = [0] * n
    for k, (i, j) in enumerate(pairs(n)):
        if q >> k & 1:
            rows[i] |= 1 << j
            rows[j] |= 1 << i
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, n) if rows[i] >> c & 1), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(n):
            if i != r and rows[i] >> c & 1:
                rows[i] ^= rows[r]
        r += 1
    return r


def wedge(a, b, n):
    return sum(1 << k for k, (i, j) in enumerate(pairs(n))
               if ((a >> i & 1) & (b >> j & 1)) ^ ((a >> j & 1) & (b >> i & 1)))


def products(n):
    s = set()
    for a in range(1, 1 << n):
        for b in range(a + 1, 1 << n):
            w = wedge(a, b, n)
            if w:
                s.add(w)
    return sorted(s)


def echelon(vecs):
    basis = {}
    for v in vecs:
        for p in sorted(basis, reverse=True):
            if v >> p & 1:
                v ^= basis[p]
        if v:
            p = v.bit_length() - 1
            for q in list(basis):
                if basis[q] >> p & 1:
                    basis[q] ^= v
            basis[p] = v
    return basis


def reduce(v, basis):
    for p in sorted(basis, reverse=True):
        if v >> p & 1:
            v ^= basis[p]
    return v


def rank(vecs):
    return len(echelon(vecs))


def qmc_at_most(Wvecs, prods, budget):
    """Is there U >= W, dim U <= budget, spanned by the product classes in U?
    Exhaustive for dim U - dim W in {0, 1, 2} (enough for both instances)."""
    WB = echelon(Wvecs)
    D = len(WB)
    cos = collections.defaultdict(list)
    for p in prods:
        cos[reduce(p, WB)].append(p)
    P0 = cos.pop(0, [])
    r0 = rank(P0)
    for k in range(0, budget - D + 1):
        assert k <= 2
        if k == 0:
            if r0 == D:
                return True, P0
        elif k == 1:
            for c, L in cos.items():
                if rank(P0 + L) == D + 1:
                    return True, P0 + L
        else:
            # dim U/W = 2: three nonzero cosets carry >= need products, so one
            # of them carries at least need/3 ("heavy").
            need = D + 2 - r0
            heavy = [c for c, L in cos.items() if 3 * len(L) >= need]
            for c1 in heavy:
                for c2, L2 in cos.items():
                    if c2 == c1:
                        continue
                    S = P0 + cos[c1] + L2 + cos.get(c1 ^ c2, [])
                    if len(S) >= need and rank(S) == D + 2:
                        return True, S
    return False, None


def basis_subset(S):
    out = []
    for v in S:
        if rank(out + [v]) > len(out):
            out.append(v)
    return out


def span_ranks(forms, n):
    c = collections.Counter()
    for m in range(1, 1 << len(forms)):
        v = 0
        for i in range(len(forms)):
            if m >> i & 1:
                v ^= forms[i]
        c[rank_alt(v, n)] += 1
    return dict(sorted(c.items()))


def embed(q, n_from, n_to, shift=0):
    """Move a form on variables 0..n_from-1 to variables shift.. in n_to variables."""
    P = pairs(n_to)
    idx = {p: k for k, p in enumerate(P)}
    return sum(((q >> k) & 1) << idx[(i + shift, j + shift)] for k, (i, j) in enumerate(pairs(n_from)))


# ---------------------------------------------------------------- the maps
def F5_gates(x):
    x1, x2, x3, x4, x5, x6 = x[:6]
    g1 = (x2 ^ x3 ^ x4) & (x1 ^ x2 ^ x3 ^ x4)
    g2 = (x1 ^ x4) & (x3 ^ x4)
    g3 = (x1 ^ x2 ^ x4) & (x1 ^ x3 ^ x4)
    a = g1 ^ g2 ^ x2 ^ x3 ^ x5
    b = g3 ^ 1 ^ x1 ^ x2 ^ x6
    g4 = a & b
    g5 = (a ^ 1 ^ x2 ^ x4) & (b ^ x1 ^ x3 ^ x4)
    g6 = (a ^ 1 ^ x4) & (b ^ 1 ^ x1 ^ x2 ^ x4)
    return [g1, g2, g3, g4, g5, g6]


def F5_out(x):
    g = F5_gates(x)
    return [g[0], g[1], g[2], g[3] ^ g[4], g[3] ^ g[5]]


def Fp_out(x):  # 8 variables: x1..x6, y1 = x[6], y2 = x[7]; 7 AND gates
    g = F5_gates(x)
    g7 = x[6] & x[7]
    return [g[0] ^ g7, g[1] ^ g7, g[2] ^ g7, g[3] ^ g[4], g[3] ^ g[5]]


def f4_closed(x):
    x1, x2, x3, x4, x5, x6 = x[:6]
    return (1 ^ x1 ^ x2 ^ x3 ^ (x1 & x3) ^ (x2 & x3) ^ x4 ^ (x1 & x4) ^ (x3 & x4) ^ (x1 & x5)
            ^ (x3 & x5) ^ (x4 & x5) ^ x6 ^ (x2 & x6) ^ (x4 & x6))


def f5_closed(x):
    x1, x2, x3, x4, x5, x6 = x[:6]
    return (x1 ^ (x1 & x3) ^ (x2 & x3) ^ (x1 & x4) ^ x5 ^ (x1 & x5) ^ (x2 & x5) ^ (x4 & x5)
            ^ x6 ^ (x4 & x6))


# ---------------------------------------------------------------- tools of the proof
def min_weight_by_rank(n):
    """Minimum Hamming weight of degree-<=2 functions, by rank of the quadratic part."""
    P = pairs(n)
    pts = range(1 << n)
    best = {}
    for q in range(1 << len(P)):
        f = [sum(((q >> k) & 1) & (x >> i) & (x >> j) for k, (i, j) in enumerate(P)) & 1 for x in pts]
        a = [1 - 2 * v for v in f]
        h = 1
        while h < (1 << n):
            for i in range(0, 1 << n, 2 * h):
                for j in range(i, i + h):
                    u, v = a[j], a[j + h]
                    a[j], a[j + h] = u + v, u - v
            h *= 2
        w = ((1 << n) - max(abs(v) for v in a)) // 2   # min over affine completions
        r = rank_alt(q, n)
        best[r] = min(best.get(r, 1 << n), w)
    return dict(sorted(best.items()))


def product_lemma_exhaustive(n):
    """All pairs a, b of degree-<=2 functions with deg(ab) <= 2: the class of ab lies in
    span(a, b) + (rank <= 2) mod affine functions."""
    P = pairs(n)
    N = 1 << n
    funcs = []
    for q in range(1 << len(P)):
        for l in range(1 << (n + 1)):
            t = 0
            for x in range(N):
                v = sum(((q >> k) & 1) & (x >> i) & (x >> j) for k, (i, j) in enumerate(P))
                v += bin(l & (N - 1) & x).count("1") + (l >> n)
                t |= (v & 1) << x
            funcs.append((t, q))
    deg2 = {t: q for t, q in funcs}
    checked = bad = 0
    for i, (ta, qa) in enumerate(funcs):
        for tb, qb in funcs[i:]:
            tc = ta & tb
            qc = deg2.get(tc)
            if qc is None:
                continue
            checked += 1 if tb == ta else 2   # count ordered pairs
            if not any(rank_alt(qc ^ s, n) <= 2 for s in (0, qa, qb, qa ^ qb)):
                bad += 1
    return checked, bad


def sublemma_exhaustive(n):
    """Three forms of rank <= 2 summing to rank >= 4: two of them are nonzero with
    supports meeting only in 0 (support = row space of the alternating matrix)."""
    prods = [0] + products(n)
    P = pairs(n)

    def support(q):
        rows = [0] * n
        for k, (i, j) in enumerate(P):
            if q >> k & 1:
                rows[i] |= 1 << j
                rows[j] |= 1 << i
        return rows

    def dim_span(vs):
        return rank(vs)

    sup = {q: support(q) for q in prods}
    sdim = {q: dim_span(sup[q]) for q in prods}
    bad = cnt = 0
    for i, a in enumerate(prods):
        for j in range(i, len(prods)):
            b = prods[j]
            for c in prods[j:]:
                if rank_alt(a ^ b ^ c, n) < 4:
                    continue
                cnt += 1
                ok = False
                for x, y in ((a, b), (a, c), (b, c)):
                    if x and y and dim_span(sup[x] + sup[y]) == sdim[x] + sdim[y]:
                        ok = True
                if not ok:
                    bad += 1
    return cnt, bad


# 4+4 split of 8 variables: x-side 0..3, y-side 4..7
P8 = pairs(8)
AIDX = [k for k, (i, j) in enumerate(P8) if j < 4]
BIDX = [k for k, (i, j) in enumerate(P8) if i >= 4]
MIDX = [k for k, (i, j) in enumerate(P8) if i < 4 <= j]
MASK_A = sum(1 << k for k in AIDX)
MASK_B = sum(1 << k for k in BIDX)
MASK_M = sum(1 << k for k in MIDX)


def mixed_matrix(q):
    """Rows x0..x3, columns y0..y3, as 4 row bitmasks."""
    rows = [0] * 4
    for k, (i, j) in enumerate(P8):
        if q >> k & 1 and i < 4 <= j:
            rows[i] |= 1 << (j - 4)
    return rows


def lemma1_exhaustive_4_4(prods8):
    byM = collections.defaultdict(list)
    for p in prods8:
        byM[p & MASK_M].append(p)
    ok = True
    zero = byM.get(0, [])
    ok &= len(zero) == 70 and all((p & MASK_A) == 0 or (p & MASK_B) == 0 for p in zero)
    r1 = r2 = 0
    for M, L in byM.items():
        if M == 0:
            continue
        rows = mixed_matrix(M)
        rk = rank(rows)
        cols = [sum(((rows[i] >> c) & 1) << i for i in range(4)) for c in range(4)]
        for p in L:
            A, B = p & MASK_A, p & MASK_B
            if rk == 1 and A and B:
                ok = False
            if rk == 2 and not (A and B):
                ok = False
            # (d): column space of M inside supp A, row space inside supp B
            if A:
                suppA = [r & 0xF for r in support8(A)]
                ok &= rank(suppA + cols) == rank(suppA)
            if B:
                suppB = [(r >> 4) & 0xF for r in support8(B)]
                ok &= rank(suppB + rows) == rank(suppB)
        if rk == 1:
            r1 += 1
            ok &= len(L) == 15
        elif rk == 2:
            r2 += 1
            ok &= len(L) == 1
        else:
            ok = False
    return ok, r1, r2


def support8(q):
    rows = [0] * 8
    for k, (i, j) in enumerate(P8):
        if q >> k & 1:
            rows[i] |= 1 << j
            rows[j] |= 1 << i
    return rows


def key_shadow(prods8, pairs_iter):
    byM = collections.defaultdict(list)
    for p in prods8:
        byM[p & MASK_M].append(p)
    rc = {}

    def rk(q):
        r = rc.get(q)
        if r is None:
            r = rank_alt(q, 8)
            rc[q] = r
        return r

    triples = one1 = one2 = both = 0
    for p, q in pairs_iter:
        for r in byM.get((p ^ q) & MASK_M, []):
            if r == p or r == q:
                continue
            s = p ^ q ^ r
            a, b = rk(s & MASK_A), rk(s & MASK_B)
            triples += 1
            one1 += a == 4
            one2 += b == 4
            both += a == 4 and b == 4
    return triples, one1, one2, both


# ---------------------------------------------------------------- main
def main():
    t0 = time.time()
    print("== F5 (6 variables, 5 outputs) ==")
    check(tt(6, lambda x: F5_out(x)[3]) == tt(6, f4_closed) and tt(6, lambda x: F5_out(x)[4]) == tt(6, f5_closed),
          "closed forms of f4, f5 match the circuit")
    T = [tt(6, lambda x, i=i: F5_out(x)[i]) for i in range(5)]
    check([degree(t) for t in T] == [2] * 5, "all five outputs have degree 2")
    check([degree(tt(6, lambda x, i=i: F5_gates(x)[i])) for i in range(6)] == [2, 2, 2, 3, 3, 3],
          "gate degrees (2, 2, 2, 3, 3, 3)")
    W = [qform(t, 6) for t in T]
    check(rank(W) == 5, "dim W(F5) = 5")
    sr = span_ranks(W, 6)
    check(sr == {2: 3, 4: 16, 6: 12}, "ranks of the 31 nonzero elements of W(F5): %s" % sr)
    r2 = [m for m in range(1, 32) if rank_alt(_xor([W[i] for i in range(5) if m >> i & 1]), 6) == 2]
    check(r2 == [1, 2, 4], "the rank-2 elements of W(F5) are exactly g1, g2, g3 (T has dimension 3, codimension 2)")
    P6 = products(6)
    check(len(P6) == 651, "651 product classes in 6 variables")
    check(not qmc_at_most(W, P6, 6)[0], "qMC(F5) > 6")
    ok, S = qmc_at_most(W, P6, 7)
    B = basis_subset(S)
    check(ok and len(B) == 7 and rank(B + W) == 7, "qMC(F5) <= 7 (explicit 7-product cover)")

    print("== F' (8 variables) ==")
    Tp = [tt(8, lambda x, i=i: Fp_out(x)[i]) for i in range(5)]
    check([degree(t) for t in Tp] == [2] * 5, "F' outputs have degree 2 (7-AND circuit: MC(F') <= 7)")
    Wp = [qform(t, 8) for t in Tp]
    check(rank(Wp) == 5, "dim W(F') = 5")
    sr = span_ranks(Wp, 8)
    check(sr == {4: 12, 6: 13, 8: 6}, "ranks of the 31 nonzero elements of W(F'): %s (no rank <= 2)" % sr)
    P8_ = products(8)
    check(len(P8_) == 10795, "10795 product classes in 8 variables")
    WB = echelon(Wp)
    cnt = collections.Counter(reduce(p, WB) for p in P8_)
    h = dict(sorted(collections.Counter(v for k, v in cnt.items() if k).items()))
    check(cnt.get(0, 0) == 0 and h == {1: 10590, 2: 87, 3: 9, 4: 1},
          "no product in W(F'); products per coset %s" % h)
    check(not qmc_at_most(Wp, P8_, 7)[0], "qMC(F') > 7")
    lift = [embed(q, 6, 8) for q in B]
    yy = wedge(1 << 6, 1 << 7, 8)
    check(rank(lift + [yy] + Wp) == rank(lift + [yy]) == 8, "qMC(F') <= 8 (lifted 7-cover plus y1*y2)")
    Wl = [embed(q, 6, 8) for q in W]
    check(not qmc_at_most(Wl, P8_, 6)[0] and qmc_at_most(Wl, P8_, 7)[0],
          "control: the same search gives qMC = 7 for F5 placed in 8 variables")

    print("== tools of the proofs ==")
    for n, exp in ((4, {0: 0, 2: 4, 4: 6}), (5, {0: 0, 2: 8, 4: 12}), (6, {0: 0, 2: 16, 4: 24, 6: 28})):
        mw = min_weight_by_rank(n)
        check(mw == exp and all(mw[r] >= 3 * 2 ** (n - 3) for r in mw if r >= 4),
              "n = %d: minimum weight by rank %s (rank >= 4 gives >= 3*2^(n-3))" % (n, mw))
    for n, exp in ((3, 8320), (4, 194560)):
        c, bad = product_lemma_exhaustive(n)
        check(c == exp and bad == 0, "product lemma, n = %d: %d ordered pairs with deg(ab) <= 2, %d failures" % (n, c, bad))
    for n in (4, 5):
        c, bad = sublemma_exhaustive(n)
        check(bad == 0, "sublemma (three rank-<=2 forms summing to rank >= 4), n = %d: %d triples, %d failures" % (n, c, bad))
    ok, r1, r2 = lemma1_exhaustive_4_4(P8_)
    check(ok and r1 == 225 and r2 == 7350,
          "Lemma 1 on 4+4 variables: 70 pure products for M = 0, 15 per rank-1 M (225), 1 per rank-2 M (7350), supports as stated")
    rng = random.Random(1)
    sample = [tuple(rng.sample(P8_, 2)) for _ in range(100000)]
    tr, a1, a2, bo = key_shadow(P8_, sample)
    check(bo == 0, "key-lemma shadow, 4+4, 100000 random pairs: %d triples, rank(sigma1)=4: %d, rank(sigma2)=4: %d, both: %d"
          % (tr, a1, a2, bo))
    if True:
        it = ((P8_[i], P8_[j]) for i in range(len(P8_)) for j in range(i + 1, len(P8_)))
        tr, a1, a2, bo = key_shadow(P8_, it)
        check(bo == 0 and tr == 48254745, "key-lemma shadow, 4+4, all pairs: %d triples, %d, %d, both %d" % (tr, a1, a2, bo))

    print("== direct sums ==")
    W2 = [embed(q, 6, 12) for q in W] + [embed(q, 6, 12, 6) for q in W]
    cov2 = [embed(q, 6, 12) for q in B] + [embed(q, 6, 12, 6) for q in B]
    check(rank(W2) == 10 and rank(cov2) == 14 and rank(cov2 + W2) == 14, "qMC(F5 + F5) <= 14 (two disjoint 7-covers)")
    low = [m for m in range(1, 1 << 10) if rank_alt(_xor([W2[i] for i in range(10) if m >> i & 1]), 12) <= 2]
    check(len(low) == 6 and rank([_xor([W2[i] for i in range(10) if m >> i & 1]) for m in low]) == 6,
          "W(F5 + F5): 6 nonzero elements of rank <= 2, spanning dimension 6 (codimension 4)")
    print("total %.1f s" % (time.time() - t0))
    print("ALL CHECKS PASSED" if not FAIL else "%d CHECKS FAILED" % len(FAIL))
    return 0 if not FAIL else 1


def _xor(vs):
    v = 0
    for x in vs:
        v ^= x
    return v


if __name__ == "__main__":
    sys.exit(main())

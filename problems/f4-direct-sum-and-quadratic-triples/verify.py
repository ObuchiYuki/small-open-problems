#!/usr/bin/env python3
"""Verifier for:
  (D)  L(F_4 + F_4) = 6 = L_1(F_4 + F_4)  (two disjoint copies of F_4 multiplication);
  (E1) L_1 <= 6 for every triple of quadratic forms in at most 6 variables.

Standard library only.  Exit code 0 iff every check passes.
Runtime about 3 minutes (most of it is part 4, the all-nondegenerate case).

Forms in 6 variables are 15-bit masks over the pairs (i, j), i < j, in
lexicographic order; bit k is the coefficient of z_i z_j.
"""
import collections
import sys
import time
from itertools import combinations

FAIL = []


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg, flush=True)
    if not cond:
        FAIL.append(msg)


_P = {}


def pairs(n):
    if n not in _P:
        _P[n] = list(combinations(range(n), 2))
    return _P[n]


def rank_alt(q, n):
    rows = [0] * n
    for k, (i, j) in enumerate(pairs(n)):
        if q >> k & 1:
            rows[i] |= 1 << j
            rows[j] |= 1 << i
    return rank(rows)


def rank(vecs):
    piv = {}
    for v in vecs:
        while v:
            h = v.bit_length()
            if h not in piv:
                piv[h] = v
                break
            v ^= piv[h]
    return len(piv)


def wedge(a, b, n):
    return sum(1 << k for k, (i, j) in enumerate(pairs(n))
               if ((a >> i & 1) & (b >> j & 1)) ^ ((a >> j & 1) & (b >> i & 1)))


def products(n):
    return sorted({wedge(a, b, n) for a in range(1, 1 << n) for b in range(a + 1, 1 << n)} - {0})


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
    piv = tuple(sorted(basis, reverse=True))
    return piv, tuple(basis[p] for p in piv)


def reduce_by(v, piv, rows):
    for p, r in zip(piv, rows):
        if v >> p & 1:
            v ^= r
    return v


def span(vs):
    out = [0]
    for v in vs:
        if v not in out:
            out += [x ^ v for x in out]
    return out


# ------------------------------------------------------------------ part 1: L(F_4 + F_4) = 6
def part1():
    print("== 1. F_4 + F_4: L = L_1 = 6 ==")
    n = 8   # copy 1: a0,a1,b0,b1 = x0..x3 ; copy 2: x4..x7
    # Karatsuba on all 16 inputs of one copy
    ok = True
    for m in range(16):
        a0, a1, b0, b1 = [(m >> i) & 1 for i in range(4)]
        p, q, r = a0 & b0, a1 & b1, (a0 ^ a1) & (b0 ^ b1)
        ok &= (p ^ q) == ((a0 & b0) ^ (a1 & b1))
        ok &= (r ^ p) == ((a0 & b1) ^ (a1 & b0) ^ (a1 & b1))
    check(ok, "Karatsuba: 3 ANDs compute F_4 multiplication on all 16 inputs (so L, L_1 <= 6)")
    idx = {p: k for k, p in enumerate(pairs(n))}

    def m2(i, j):
        return 1 << idx[(min(i, j), max(i, j))]

    W = []
    for s in (0, 4):
        a0, a1, b0, b1 = s, s + 1, s + 2, s + 3
        W.append(m2(a0, b0) ^ m2(a1, b1))
        W.append(m2(a0, b1) ^ m2(a1, b0) ^ m2(a1, b1))
    elems = [(c, _x([W[i] for i in range(4) if c >> i & 1])) for c in range(1, 16)]
    rk = {c: rank_alt(w, n) for c, w in elems}
    hist = dict(sorted(collections.Counter(rk.values()).items()))
    check(hist == {4: 6, 8: 9}, "ranks of the 15 nonzero elements of the output span: %s" % hist)
    # Step 2: restriction to a hyperplane {l = const} restricts the polar form to ker(l)
    drops = collections.Counter()
    worst_sum = None
    for l in range(1, 256):
        basis = [v for v in range(256) if bin(v & l).count("1") % 2 == 0]
        kb = []
        for v in basis:
            if rank(kb + [v]) > len(kb):
                kb.append(v)
        assert len(kb) == 7
        tot = 0
        for c, w in elems:
            # Gram matrix of the polar form on kb
            rows = []
            for u in kb:
                row = 0
                for t, v in enumerate(kb):
                    s = 0
                    for k, (i, j) in enumerate(pairs(n)):
                        if w >> k & 1:
                            s ^= ((u >> i) & (v >> j) ^ (u >> j) & (v >> i)) & 1
                    row |= s << t
                rows.append(row)
            r = rank(rows)
            drops[rk[c] - r] += 1
            tot += r
        worst_sum = tot if worst_sum is None else min(worst_sum, tot)
    check(dict(drops) == {0: 1440, 2: 2385},
          "over all 255 hyperplane directions and 15 forms, rank drops are %s (only 0 or 2)" % dict(sorted(drops.items())))
    check(6 * 2 + 9 * 6 > 8 * 4 * 2,
          "step 3: rank sum after restriction >= 6*2 + 9*6 = 66 > 64 = 8 * (4 products of rank 2)")
    check(worst_sum == 72, "(the smallest rank sum actually realized after restriction is %d)" % worst_sum)
    # direct check that L_1 > 5: no 5-dimensional product-spanned space contains W
    P8 = products(8)
    piv, rows = echelon(W)
    cos = collections.defaultdict(list)
    for p in P8:
        cos[reduce_by(p, piv, rows)].append(p)
    inW = cos.pop(0, [])
    five = rank(inW) == 4 or any(rank(inW + L) == 5 for L in cos.values())
    check(not five, "no space of dimension <= 5 spanned by product classes contains the span: L_1(F_4 + F_4) = 6")


def _x(vs):
    v = 0
    for x in vs:
        v ^= x
    return v


# ------------------------------------------------------------------ 6-variable tools
R6 = None
PRODS6 = None


def rank_table6():
    R = [0] * (1 << 15)
    for q in range(1 << 15):
        R[q] = rank_alt(q, 6)
    return R


def part2():
    print("== 2. pairs in 6 variables: L_1 <= 5 ==")
    hist = dict(sorted(collections.Counter(R6).items()))
    check(hist == {0: 1, 2: 651, 4: 18228, 6: 13888}, "ranks of all 2^15 forms in 6 variables: %s" % hist)
    f1 = wedge(1, 2, 6) ^ wedge(4, 8, 6) ^ wedge(16, 32, 6)
    S = span([wedge(1, 2, 6), wedge(4, 8, 6), wedge(16, 32, 6)])
    ok = all(min(R6[x ^ s] for s in S) <= 4 for x in range(1 << 15))
    check(ok, "every coset of span(z1z2, z3z4, z5z6) contains a form of rank <= 4 "
              "(so a pair with a rank-6 element costs <= 3 + 2)")
    nd = sum(1 for x in range(1 << 15) if R6[x] == 6 and R6[x ^ f1] == 6 and x != f1)
    check(nd == 5760, "(%d second forms make an all-rank-6 pair with z1z2 + z3z4 + z5z6)" % nd)
    # Mirwald-Schnorr's 6-variable pair: L_1 = 5 > floor(18/4) = 4
    idx = {p: k for k, p in enumerate(pairs(6))}

    def m(i, j):
        return 1 << idx[(i - 1, j - 1)]

    f = m(1, 4) ^ m(2, 5) ^ m(3, 6)
    g = m(1, 6) ^ m(2, 4) ^ m(2, 6) ^ m(3, 5)
    cov = [wedge(1, 8, 6), wedge(2, 16, 6), wedge(4, 32, 6), wedge(3, 24, 6), wedge(7, 48, 6)]
    check([R6[f], R6[g], R6[f ^ g]] == [6, 6, 6] and rank(cov) == 5 and rank(cov + [f, g]) == 5,
          "the pair z1z4+z2z5+z3z6, z1z6+z2z4+z2z6+z3z5 has ranks (6,6,6) and a 5-product cover")


def part3():
    print("== 3. triples with an element of rank 4 ==")
    PSET = set(PRODS6)
    F = 1 | (1 << 9)  # z1z2 + z3z4
    check(R6[F] == 4, "F = z1z2 + z3z4 has rank 4")
    reps = range(0, 1 << 15, 2)  # forms with bit 0 clear: a linear section of V -> V/<F>

    def table(p, q):
        S = (0, p, q, p ^ q)
        X = {min(x ^ u for u in S) for x in PRODS6} | {0}
        Y = {a ^ b for a in X for b in X}
        return bytearray(min(x ^ u for u in S) in Y for x in reps)

    decomps = [(p, p ^ F) for p in PRODS6 if p < (p ^ F) and (p ^ F) in PSET]
    check(len(decomps) == 10, "F has 10 decompositions F = p + q into two product classes")
    tabs = [table(*d) for d in decomps]
    bad = [i for i in range(1, len(tabs[0])) if not tabs[0][i]]
    missing = 0
    for a, b in combinations(bad, 2):
        c = a ^ b
        if not any(t[a] + t[b] + t[c] >= 2 for t in tabs[1:]):
            missing += 1
    check(len(bad) == 864 and missing == 0,
          "every 3-space containing F has, for some decomposition F = p + q, two independent elements "
          "in span(p, q) + (<= 2 products): %d bad vectors for the first decomposition, %d uncovered spaces"
          % (len(bad), missing))


def part4():
    print("== 4. triples with all seven nonzero elements of rank 6 ==")
    t0 = time.time()
    PSET = set(PRODS6)
    f1 = wedge(1, 2, 6) ^ wedge(4, 8, 6) ^ wedge(16, 32, 6)
    decomps = []
    for i, a in enumerate(PRODS6):
        for b in PRODS6[i + 1:]:
            c = f1 ^ a ^ b
            if c in PSET and b < c and c != a:
                decomps.append((a, b, c))
    check(len(decomps) == 1120, "f = z1z2 + z3z4 + z5z6 has 1120 decompositions into three product classes")
    # complement of <f1> spanned by unit vectors; 3-spaces through f1 <-> 2-dim subspaces
    # of the complement, enumerated once each through their reduced echelon form
    comp = []
    cur = [f1]
    for k in range(15):
        if rank(cur + [1 << k]) > len(cur):
            comp.append(1 << k)
            cur.append(1 << k)
    assert len(comp) == 14

    def form_of(mask):
        return _x([comp[i] for i in range(14) if mask >> i & 1])

    R = R6
    triples = []
    total = 0
    Nc = 14
    for c1 in range(Nc):
        for c2 in range(c1 + 1, Nc):
            free1 = [c for c in range(c1 + 1, Nc) if c != c2]
            free2 = list(range(c2 + 1, Nc))
            rows2 = []
            for m2 in range(1 << len(free2)):
                row = 1 << c2
                for bit, col in enumerate(free2):
                    if m2 >> bit & 1:
                        row |= 1 << col
                rows2.append(form_of(row))
            for m1 in range(1 << len(free1)):
                row = 1 << c1
                for bit, col in enumerate(free1):
                    if m1 >> bit & 1:
                        row |= 1 << col
                r1 = form_of(row)
                if R[r1] != 6 or R[f1 ^ r1] != 6:
                    total += len(rows2)
                    continue
                for r2 in rows2:
                    total += 1
                    if R[r2] == 6 and R[r1 ^ r2] == 6 and R[f1 ^ r2] == 6 and R[f1 ^ r1 ^ r2] == 6:
                        triples.append((r1, r2))
    check(total == 44731051, "3-spaces through f enumerated: %d (Gaussian binomial [14 choose 2]_2 = 44731051)" % total)
    check(len(triples) == 222720, "all-rank-6 3-spaces through f: %d (expected 222720)  [%.0f s]" % (len(triples), time.time() - t0))

    alive = triples
    used = 0
    for (pa, pb, pc) in decomps:
        piv, rows = echelon([pa, pb, pc])
        if len(piv) != 3:
            continue
        images = [reduce_by(p, piv, rows) for p in PRODS6]
        is_prod = set(x for x in images if x)
        reps = collections.defaultdict(list)
        for im in is_prod:
            reps[im].append((im, 0))
        ims = sorted(is_prod)
        for i, qi in enumerate(ims):
            for qj in ims[i + 1:]:
                reps[qi ^ qj].append((qi, qj))
        # every nonzero vector of the 12-dimensional quotient is a sum of <= 2 product images
        assert len(reps) == 4095
        nxt = []
        for r1, r2 in alive:
            a = reduce_by(r1, piv, rows)
            b = reduce_by(r2, piv, rows)
            if a == 0 or b == 0 or a == b or covered(a, b, reps, is_prod):
                continue
            nxt.append((r1, r2))
        used += 1
        print("     decomposition %d: %d spaces left" % (used, len(nxt)), flush=True)
        alive = nxt
        if not alive:
            break
    check(not alive, "every all-rank-6 3-space through f lies in pa, pb, pc + 3 more product classes "
                     "for one of the first %d decompositions  [%.0f s]" % (used, time.time() - t0))


def covered(a, b, reps, is_prod):
    """Is span(a, b) inside the span of three product images?  Sufficient test: some
    generator g in {a, b, a+b} is q1 (+ q2), and the other generator lies in
    span(q1, q2) or in span(q1, q2) + one product image."""
    for g, other in ((a, b), (b, a), (a ^ b, a)):
        for q1, q2 in reps[g]:
            for s in (0, q1, q2, q1 ^ q2):
                if other ^ s == 0 or (other ^ s) in is_prod:
                    return True
    return False


def main():
    global R6, PRODS6
    t0 = time.time()
    part1()
    R6 = rank_table6()
    PRODS6 = [q for q in range(1 << 15) if R6[q] == 2]
    part2()
    part3()
    part4()
    print("total %.1f s" % (time.time() - t0))
    print("ALL CHECKS PASSED" if not FAIL else "%d CHECKS FAILED" % len(FAIL))
    return 0 if not FAIL else 1


if __name__ == "__main__":
    sys.exit(main())

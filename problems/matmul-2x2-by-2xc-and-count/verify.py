#!/usr/bin/env python3
"""Checks for: L(<2,2,c>) = 3c + 1 over F_2 (XOR-AND circuits). Standard library only.

 1. Upper bound: the division-free commutative algorithm (Rosowski, arXiv:1904.07683,
    Theorem 2, inner dimension 2) read over F_2 uses 3c+1 AND gates and computes
    the 2x2 by 2xc product on all inputs, c = 1..6 (bit-sliced truth tables).
 2. Structural facts used in the lower-bound proof (Theorem G), checked over ALL
    clean subspaces W of F_2^{2 x c} of dimension t <= c-1, c = 1..4:
      case (a): e = dim Psi satisfies 1 <= e, 2e <= t+1, and t+1-2e <= c-e-1;
      case (b): W + <D> is clean for every D not in W;
      case (c): either F_2^2 (x) a lies in K = W^perp for one a != 0, or K contains
                u2 a1^T + u1 v^T with v != 0, v not in <a1>.
 3. The resulting bound (c+1)n + c - 1 at n = 2 equals 3c + 1.
Exit code 0 on success.  Runtime: about a minute (c = 4 enumerates ~10^5 subspaces).
"""
import itertools, sys, time

# ---------- 1. upper bound ----------

def check_upper(c):
    nv = 4 + 2 * c
    N = 1 << nv
    def var(i):
        return sum(1 << z for z in range(N) if (z >> i) & 1)
    a = [[var(0), var(1)], [var(2), var(3)]]            # A is 2x2
    b = [[var(4 + k) for k in range(c)], [var(4 + c + k) for k in range(c)]]  # B is 2xc
    ands = 0
    def AND(p, q):
        nonlocal ands
        ands += 1
        return p & q
    P1 = [AND(a[i][0], b[0][0] ^ a[i][1]) for i in range(2)]      # a_i1 (b_11 + a_i2)
    P2 = [AND(a[i][1], b[1][0] ^ a[i][0]) for i in range(2)]      # a_i2 (b_21 + a_i1)
    Q = [None] + [AND(b[1][j], b[0][0] ^ b[0][j]) for j in range(1, c)]  # b_2j (b_11 + b_1j)
    out = [[None] * c for _ in range(2)]
    for i in range(2):
        out[i][0] = P1[i] ^ P2[i]
        for j in range(1, c):
            R = AND(a[i][0] ^ b[1][j], a[i][1] ^ b[0][0] ^ b[0][j])
            out[i][j] = R ^ P1[i] ^ Q[j]
    assert ands == 3 * c + 1, ands
    for i in range(2):
        for j in range(c):
            assert out[i][j] == (a[i][0] & b[0][j]) ^ (a[i][1] & b[1][j]), (c, i, j)

# ---------- 2. structure of Theorem G ----------
# a 2 x c matrix is an int with bit (r*c + k) = entry (r, k)

def span(basis):
    S = {0}
    for v in basis:
        S |= {s ^ v for s in S}
    return S

def rank1_parts(M, c):
    r0, r1 = M & ((1 << c) - 1), M >> c
    if M == 0: return None
    if r0 == 0: return (2, r1)
    if r1 == 0: return (1, r0)
    if r0 == r1: return (3, r0)
    return None  # rank 2

def outer(u, psi, c):  # u in {1,2,3} (bits: row0,row1), psi column-pattern int
    return (psi if u & 1 else 0) | ((psi << c) if u & 2 else 0)

def clean(S, c):
    return not any(outer(1, p, c) in S and outer(2, p, c) in S for p in range(1, 1 << c))

def ip(A, B):
    return bin(A & B).count("1") & 1

def subspaces(dim_total, t):
    """all t-dim subspaces of F_2^dim_total, as frozensets (via reduced echelon bases)."""
    seen = set()
    vecs = range(1, 1 << dim_total)
    for basis in itertools.combinations(vecs, t):
        S = span(basis)
        if len(S) != 1 << t: continue
        key = frozenset(S)
        if key in seen: continue
        seen.add(key)
        yield key

def check_structure(c):
    tot = 2 * c
    allM = range(1 << tot)
    counts = {"a": 0, "b": 0, "c1": 0, "c2": 0}
    for t in range(0, c):
        for W in subspaces_fast(tot, t):
            if not clean(W, c): continue
            if c == 1:
                continue  # c = 1: t = 0 only; bound 2n is direct (inner products)
            K = [C for C in allM if all(ip(C, D) == 0 for D in W)]
            Kset = set(K)
            r1 = [M for M in W if rank1_parts(M, c)]
            if r1:  # case (a)
                counts["a"] += 1
                psi = rank1_parts(r1[0], c)[1]
                Wp = span(list(W) + [outer(1, psi, c), outer(2, psi, c)])
                assert len(Wp) == 2 * len(W)
                Psi = [p for p in range(1, 1 << c) if outer(1, p, c) in Wp and outer(2, p, c) in Wp]
                e = (len(Psi) + 1).bit_length() - 1
                assert len(Psi) == (1 << e) - 1 and e >= 1 and 2 * e <= t + 1 and t + 1 - 2 * e <= c - e - 1
                assert e in (1, 2)
            elif t <= c - 2:  # case (b)
                counts["b"] += 1
                for D in allM:
                    if D not in W:
                        assert clean(span(list(W) + [D]), c)
            else:  # case (c), t = c-1, c >= 2
                assert c >= 2
                # a_u spans (u^T W)^perp in F_2^c, u in {1,2,3}
                a_u = {}
                for u in (1, 2, 3):
                    cand = [p for p in range(1, 1 << c) if outer(u, p, c) in Kset]
                    assert len(cand) == 1
                    a_u[u] = cand[0]
                if len(set(a_u.values())) == 1:
                    counts["c1"] += 1
                    a = a_u[1]
                    assert outer(1, a, c) in Kset and outer(2, a, c) in Kset
                else:
                    counts["c2"] += 1
                    assert len(set(a_u.values())) == 3
                    a1 = a_u[1]
                    ok = any((outer(2, a1, c) ^ outer(1, v, c)) in Kset
                             for v in range(1, 1 << c) if v != a1)
                    assert ok
    return counts

def subspaces_fast(tot, t):
    # enumerate via reduced row echelon form
    for pivots in itertools.combinations(range(tot), t):
        free = [[q for q in range(p + 1, tot) if q not in pivots] for p in pivots]
        for choice in itertools.product(*[range(1 << len(f)) for f in free]):
            basis = []
            for p, f, ch in zip(pivots, free, choice):
                v = 1 << p
                for idx, q in enumerate(f):
                    if (ch >> idx) & 1: v |= 1 << q
                basis.append(v)
            yield frozenset(span(basis))

if __name__ == "__main__":
    t0 = time.time()
    for c in range(1, 7):
        check_upper(c)
    print("[1] Rosowski's algorithm over F_2: 3c+1 ANDs compute <2,2,c> on all inputs, c = 1..6: OK")
    for c in range(1, 5):
        cnt = check_structure(c)
        print("[2] c = %d: all clean W with dim <= c-1 checked; cases %s: OK" % (c, cnt))
    for c in range(1, 50):
        assert (c + 1) * 2 + c - 1 == 3 * c + 1
    print("[3] (c+1)n + c - 1 at n = 2 equals 3c + 1: OK")
    print("total %.1f s\nALL CHECKS PASSED" % (time.time() - t0))
    sys.exit(0)

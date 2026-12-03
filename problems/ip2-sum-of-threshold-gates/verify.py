#!/usr/bin/env python3
"""Finite checks for the conditional SUM o THR / SUM o ETHR lower bound for inner product mod 2.

The theorem itself is conditional on Theorem 1.2 of OpenAI's Fourier paper and is asymptotic;
this script checks the elementary ingredients exactly (rational arithmetic, standard library):
 1. H_n = J - 2P, where P is the 0/1 matrix of IP2_n and H_n the Sylvester-Hadamard matrix (n = 1..5);
 2. Lemma L: every N x N matrix of an ETHR gate [u(x) = v(y)] or a THR gate [u(x) >= v(y)]
    splits as L + S with rank L <= q and |supp S| <= N^2/q, for every 1 <= q <= N
    (random real-weight gates, n = 2..4, all q; the decomposition is the one in the proof);
 3. the resulting decomposition of H_n from an exact representation IP2 = a_0 + sum a_i g_i:
    checked on the trivial exact representation of IP2_2 as a sum of point indicators (equality matrices).
python3 verify.py   (a few seconds)
"""
import itertools, random, sys
from fractions import Fraction

random.seed(1203)


def rank_Q(M):
    A = [[Fraction(x) for x in row] for row in M]
    rk = 0
    cols = len(A[0]) if A else 0
    for c in range(cols):
        piv = next((i for i in range(rk, len(A)) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        for i in range(len(A)):
            if i != rk and A[i][c] != 0:
                f = A[i][c] / A[rk][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[rk])]
        rk += 1
    return rk


def bitsof(x, n):
    return [(x >> i) & 1 for i in range(n)]


ok = True
# 1
for n in range(1, 6):
    N = 2 ** n
    H = [[1]]
    for _ in range(n):
        H = [r + r for r in H] + [r + [-v for v in r] for r in H]
    P = [[sum(a & b for a, b in zip(bitsof(x, n), bitsof(y, n))) % 2 for y in range(N)] for x in range(N)]
    ok &= all(H[x][y] == 1 - 2 * P[x][y] for x in range(N) for y in range(N))
print("1. H_n = J - 2P for n = 1..5:", ok)


def lemma_L(u, v, kind, q):
    N = len(u)
    if kind == "eq":
        E = [[int(u[x] == v[y]) for y in range(N)] for x in range(N)]
        # blocks: classes by value; keep (row class, col class) with >= N/q columns
        vals = set(v)
        big = {val for val in vals if sum(1 for y in range(N) if v[y] == val) * q >= N}
        L = [[int(E[x][y] and v[y] in big) for y in range(N)] for x in range(N)]
    else:
        E = [[int(u[x] >= v[y]) for y in range(N)] for x in range(N)]
        order = sorted(range(N), key=lambda y: v[y])
        size = -(-N // q)
        chunks = [order[i:i + size] for i in range(0, N, size)]
        L = [[0] * N for _ in range(N)]
        for x in range(N):
            for ch in chunks:
                if all(E[x][y] for y in ch):
                    for y in ch:
                        L[x][y] = 1
    S = [[E[x][y] - L[x][y] for y in range(N)] for x in range(N)]
    supp = sum(1 for x in range(N) for y in range(N) if S[x][y])
    return E, L, supp


cases = 0
for n in range(2, 5):
    N = 2 ** n
    for trial in range(15):
        a = [random.choice([0, 1, -1, 2, 0.5, random.uniform(-3, 3)]) for _ in range(n)]
        b = [random.choice([0, 1, -1, 2, 0.5, random.uniform(-3, 3)]) for _ in range(n)]
        if trial % 3 == 0:
            a = [random.randint(-2, 2) for _ in range(n)]
            b = [random.randint(-2, 2) for _ in range(n)]
        t = random.choice([0, 1, 0.5, random.randint(-2, 3)])
        u = [sum(ai * xi for ai, xi in zip(a, bitsof(x, n))) for x in range(N)]
        v = [t - sum(bi * yi for bi, yi in zip(b, bitsof(y, n))) for y in range(N)]
        for kind in ("eq", "thr"):
            for q in range(1, N + 1):
                E, L, supp = lemma_L(u, v, kind, q)
                r = rank_Q(L)
                good = r <= q and supp * q <= N * N
                ok &= good
                cases += 1
print("2. Lemma L on %d (gate, q) cases (ETHR and THR, n = 2..4): rank L <= q and |supp S| <= N^2/q:" % cases, ok)

# 3. trivial exact representation of IP2_2 by point indicators [x = x0 and y = y0] = ETHR gates
n, N = 2, 4
gates = []
for x0 in range(N):
    for y0 in range(N):
        if sum(p & r for p, r in zip(bitsof(x0, n), bitsof(y0, n))) % 2:
            # [sum_k w_k x_k + sum_k w'_k y_k = target] with weights 4^k picks out the point
            gates.append((x0, y0))
s = len(gates)
for q in range(1, N + 1):
    Ls, supp = [], 0
    for (x0, y0) in gates:
        u = [int(x == x0) for x in range(N)]
        v = [int(y == y0) * 1 + (1 - int(y == y0)) * 7 for y in range(N)]   # [u(x) = v(y)] = [x = x0][y = y0]
        E, L, sp = lemma_L(u, v, "eq", q)
        Ls.append(L)
        supp += sp
    B = [[1 - 2 * sum(L[x][y] for L in Ls) for y in range(N)] for x in range(N)]
    ok &= rank_Q(B) <= s * q + 1 and supp * q <= s * N * N
print("3. H_2 = B + Z with rank B <= s q + 1 and |supp Z| <= s N^2/q for the point-indicator representation (s = %d):" % s, ok)
print("ALL CHECKS PASSED" if ok else "FAILED")
sys.exit(0 if ok else 1)

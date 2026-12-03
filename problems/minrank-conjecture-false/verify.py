#!/usr/bin/env python3
"""Sanity check of the dictionary between the Jukna-Schnitger min-rank setting and index coding.

The refutation itself is asymptotic and rests on the Lubetzky-Stav theorem; it is not a finite
computation. This script checks the definitions on small graphs:
  * the 5-cycle C5:  mr(A_G) = 3, lin(A_G) = 2^(5-3) = 4, opt(A_G) = 5  (opt > lin);
  * opt(A_G) is computed as the independence number of the "confusion graph" on {0,1}^n
    (x ~ y iff some i has x_i != y_i and x, y agree on N(i)), i.e. Jukna-Schnitger Theorem 5.2;
  * for all 64 labelled graphs on 4 vertices, opt(A_G) >= lin(A_G) = 2^(n - mr(A_G)).
Standard library only; runs in a few seconds.
"""
import itertools, sys


def rank2(rows):
    b = {}
    for x in rows:
        while x:
            p = x.bit_length() - 1
            if p in b:
                x ^= b[p]
            else:
                b[p] = x
                break
    return len(b)


def mr(n, edges):
    # completions of A_G: diagonal 1, edge entries free (each ordered pair independently), others 0
    free = [(i, j) for i in range(n) for j in range(n) if i != j and (min(i, j), max(i, j)) in edges]
    best = n
    for mask in range(1 << len(free)):
        rows = [1 << i for i in range(n)]
        for t, (i, j) in enumerate(free):
            if (mask >> t) & 1:
                rows[i] |= 1 << j
        best = min(best, rank2(rows))
    return best


def confusion(n, edges):
    nb = [[j for j in range(n) if (min(i, j), max(i, j)) in edges] for i in range(n)]
    adj = [0] * (1 << n)
    for x in range(1 << n):
        for y in range(1 << n):
            if x == y:
                continue
            for i in range(n):
                if (x >> i & 1) != (y >> i & 1) and all((x >> j & 1) == (y >> j & 1) for j in nb[i]):
                    adj[x] |= 1 << y
                    break
    return adj


def max_indep(adj, cand):
    # simple branch and bound
    best = 0
    def rec(c, size):
        nonlocal best
        if c == 0:
            best = max(best, size)
            return
        if size + bin(c).count("1") <= best:
            return
        v = c.bit_length() - 1
        rec(c & ~(1 << v) & ~adj[v], size + 1)
        rec(c & ~(1 << v), size)
    rec(cand, 0)
    return best


def is_solution(n, edges, L):
    # Definition 1.2 with canonical completion M = I: x_i = g_i(x restricted to N(i)) on L
    nb = [[j for j in range(n) if (min(i, j), max(i, j)) in edges] for i in range(n)]
    for i in range(n):
        seen = {}
        for x in L:
            key = tuple((x >> j) & 1 for j in nb[i])
            if seen.setdefault(key, (x >> i) & 1) != (x >> i) & 1:
                return False
    return True


ok = True
n = 5
C5 = {(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)}
m = mr(n, C5)
adj = confusion(n, C5)
opt = max_indep(adj, (1 << (1 << n)) - 1)
print("C5: mr(A_G) =", m, " lin = 2^(n-mr) =", 2 ** (n - m), " opt(A_G) =", opt)
ok &= (m, opt) == (3, 5)
L = [0b00000, 0b00110, 0b10001, 0b11101, 0b11110]  # bit i = x_i
print("explicit solution of size 5 (Definition 1.2):", is_solution(n, C5, L))
ok &= is_solution(n, C5, [0b00000, 0b00110, 0b10001, 0b11101, 0b11110])
# opt >= lin always; check on all graphs with 4 vertices
pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
for mask in range(1 << len(pairs)):
    E = {pairs[t] for t in range(len(pairs)) if (mask >> t) & 1}
    mm = mr(4, E)
    o = max_indep(confusion(4, E), (1 << 16) - 1)
    if o < 2 ** (4 - mm):
        ok = False
print("all 64 labelled graphs on 4 vertices: opt(A_G) >= 2^(n - mr(A_G)):", ok)
print("ALL CHECKS PASSED" if ok else "FAILED")
sys.exit(0 if ok else 1)

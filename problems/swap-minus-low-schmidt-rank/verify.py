#!/usr/bin/env python3
"""Checks for: rank(F - X) >= sum_{i=1}^{Q} max(0, Q - s*i) for the swap F on K^Q (x) K^Q and
X = sum_{t<=s} M_t (x) N_t, over any field; equality at s = 1 (X = I (x) I).

Standard library only.  python3 verify.py        (about 1 minute)
 1. exhaustive s = 1 over F_2 (Q = 2, 3) and F_3 (Q = 2): minimum of rank(F - M (x) N) is Q(Q-1)/2;
 2. X = I (x) I attains Q(Q-1)/2 over F_2, F_3, F_5, F_7 for Q = 2..6;
 3. random X over F_2, F_3, F_5 for Q = 2..6, s = 1..4: the bound holds, and the explicit subspace
    W = (+)_i u_i (x) V_i from the proof has dim >= bound and F - X is injective on W.
"""
import itertools, random, sys

random.seed(20261203)


def rank_mod(rows, p):
    rows = [r[:] for r in rows]
    rk, ncol = 0, len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if rows[i][c] % p), None)
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][c], p - 2, p)
        rows[rk] = [x * inv % p for x in rows[rk]]
        for i in range(len(rows)):
            if i != rk and rows[i][c] % p:
                f = rows[i][c]
                rows[i] = [(x - f * y) % p for x, y in zip(rows[i], rows[rk])]
        rk += 1
    return rk


def kron_op(Ms, Ns, Q, p):
    # matrix of X = sum M_t (x) N_t on basis e_a (x) e_b (index a*Q+b); column = image of basis vector
    n = Q * Q
    X = [[0] * n for _ in range(n)]
    for M, N in zip(Ms, Ns):
        for a in range(Q):
            for b in range(Q):
                for c in range(Q):
                    for d in range(Q):
                        X[c * Q + d][a * Q + b] = (X[c * Q + d][a * Q + b] + M[c][a] * N[d][b]) % p
    return X


def swap_minus(X, Q, p):
    n = Q * Q
    A = [[(-X[i][j]) % p for j in range(n)] for i in range(n)]
    for a in range(Q):
        for b in range(Q):
            A[b * Q + a][a * Q + b] = (A[b * Q + a][a * Q + b] + 1) % p
    return A


def bound(Q, s):
    return sum(max(0, Q - s * i) for i in range(1, Q + 1))


def all_mats(Q, p):
    for vals in itertools.product(range(p), repeat=Q * Q):
        yield [list(vals[i * Q:(i + 1) * Q]) for i in range(Q)]


ok = True
# 1. exhaustive s = 1
for (p, Q) in ((2, 2), (2, 3), (3, 2)):
    mats = list(all_mats(Q, p))
    best = Q * Q
    for M in mats:
        for N in mats:
            r = rank_mod(swap_minus(kron_op([M], [N], Q, p), Q, p), p)
            best = min(best, r)
    good = best == Q * (Q - 1) // 2
    ok &= good
    print("exhaustive s=1 over F_%d, Q=%d: min rank(F - M(x)N) = %d, Q(Q-1)/2 = %d  %s" % (p, Q, best, Q * (Q - 1) // 2, "ok" if good else "FAIL"))
# 2. equality at I (x) I
for p in (2, 3, 5, 7):
    for Q in range(2, 7):
        I = [[int(i == j) for j in range(Q)] for i in range(Q)]
        r = rank_mod(swap_minus(kron_op([I], [I], Q, p), Q, p), p)
        ok &= r == Q * (Q - 1) // 2
print("rank(F - I(x)I) = Q(Q-1)/2 over F_2, F_3, F_5, F_7 for Q = 2..6:", ok)


# 3. random tests with the explicit subspace W
def span_basis(vecs, p, n):
    rows = [v[:] for v in vecs if any(x % p for x in v)]
    out = []
    for v in rows:
        w = v[:]
        for (c, b) in out:
            if w[c] % p:
                f = w[c]
                w = [(x - f * y) % p for x, y in zip(w, b)]
        c = next((i for i in range(n) if w[i] % p), None)
        if c is None:
            continue
        inv = pow(w[c], p - 2, p)
        w = [x * inv % p for x in w]
        out = [(c2, [(x - b2[c] * y) % p for x, y in zip(b2, w)]) for (c2, b2) in out]
        out.append((c, w))
    return out


def complement(basis, n):
    piv = {c for c, _ in basis}
    return [[int(i == j) for i in range(n)] for j in range(n) if j not in piv]


def matvec(M, v, p):
    return [sum(M[i][j] * v[j] for j in range(len(v))) % p for i in range(len(M))]


cnt = 0
for p in (2, 3, 5):
    for Q in range(2, 7):
        for s in range(1, 5):
            for trial in range(6 if Q < 6 else 3):
                Ms = [[[random.randrange(p) for _ in range(Q)] for _ in range(Q)] for _ in range(s)]
                Ns = [[[random.randrange(p) for _ in range(Q)] for _ in range(Q)] for _ in range(s)]
                if trial % 2:   # make some M_t singular / structured
                    for M in Ms:
                        M[0] = [0] * Q
                A = swap_minus(kron_op(Ms, Ns, Q, p), Q, p)
                r = rank_mod(A, p)
                # explicit W with the standard basis u_i = e_i
                Wvecs = []
                for i in range(Q):
                    gens = []
                    for M in Ms:
                        for j in range(i + 1):
                            gens.append([M[c][j] for c in range(Q)])
                    L = span_basis(gens, p, Q)
                    for v in complement(L, Q):
                        w = [0] * (Q * Q)
                        for b in range(Q):
                            w[i * Q + b] = v[b]       # the vector u_i (x) v
                        Wvecs.append(w)
                # images (F - X) w  must be independent
                imgs = [matvec(A, w, p) for w in Wvecs]
                inj = (rank_mod(imgs, p) == len(Wvecs)) if Wvecs else True
                good = r >= bound(Q, s) and len(Wvecs) >= bound(Q, s) and inj
                ok &= good
                cnt += 1
print("random tests (%d cases over F_2, F_3, F_5, Q = 2..6, s = 1..4): bound holds and F - X is injective on W:" % cnt, ok)
print("ALL CHECKS PASSED" if ok else "FAILED")
sys.exit(0 if ok else 1)

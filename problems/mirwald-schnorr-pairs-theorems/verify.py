#!/usr/bin/env python3
"""Verifier for the Mirwald-Schnorr (TCS 102, 1992) pairs entry.

Standard library only.  Exit code 0 iff every check passes.

Conventions.  A quadratic form on n variables is stored by its alternating
(symmetric, zero-diagonal) matrix over F_2; row i is an n-bit integer.  A
linear form is an n-bit integer (bit i = coefficient of z_{i+1}).
D(f) is the row space of the matrix (a subspace of linear forms) and
L(f) = rank/2.
"""
import itertools
import sys

FAIL = []


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


# ---------------------------------------------------------------- linear algebra
def rank(rows):
    rows = [r for r in rows if r]
    r = 0
    basis = []
    for v in rows:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            r += 1
    return r


def span(vecs):
    s = {0}
    for v in vecs:
        s |= {x ^ v for x in s}
    return s


def form(n, monomials):
    """monomials: list of (i, j) with 1-based variable indices, i != j."""
    M = [0] * n
    for i, j in monomials:
        i -= 1
        j -= 1
        M[i] ^= 1 << j
        M[j] ^= 1 << i
    return M


def add(A, B):
    return [a ^ b for a, b in zip(A, B)]


def product(n, u, v):
    """Alternating matrix of the quadratic part of u*v (u, v linear forms)."""
    M = [0] * n
    for i in range(n):
        if (u >> i) & 1:
            M[i] ^= v
        if (v >> i) & 1:
            M[i] ^= u
    # remove the diagonal (z_i^2 = z_i is linear)
    for i in range(n):
        M[i] &= ~(1 << i)
    return M


def rk(M):
    return rank(M)


def D(M):
    return span([r for r in M if r])


def symplectic_decomposition(n, M):
    """Write an alternating form as a sum of rank(M)/2 products u_i v_i."""
    M = list(M)
    prods = []
    while any(M):
        i = next(k for k in range(n) if M[k])
        j = next(k for k in range(n) if (M[i] >> k) & 1)
        # u = row i, v = row j / M[j][i]... with e_i,e_j: B(e_i,e_j)=1
        u, v = M[i], M[j]
        # term = form q(z) = (u.z)(v.z) satisfies q's matrix = u v^T + v u^T
        P = product(n, u, v)
        prods.append((u, v))
        M = add(M, P)
    return prods


def lin_str(n, u):
    t = ["z%d" % (i + 1) for i in range(n) if (u >> i) & 1]
    return "(" + " + ".join(t) + ")" if len(t) > 1 else t[0]


# ---------------------------------------------------------------- Part 1: n = 6
print("== Part 1: explicit 6-variable counterexample to Theorem 4.5 ==")
n = 6
f1 = form(n, [(1, 4), (2, 5), (3, 6)])
f2 = form(n, [(1, 6), (2, 4), (2, 6), (3, 5)])
f3 = add(f1, f2)
r = (rk(f1), rk(f2), rk(f3))
check(r == (6, 6, 6), "ranks of f1, f2, f1+f2 are %s (expected (6,6,6))" % (r,))
lb = -(-(r[0] + r[1] + r[2]) // 4)  # ceil(sum L / 2) = ceil(sum rank / 4)
check(lb == 5, "counting bound: L_1 >= ceil((3+3+3)/2) = %d" % lb)
check(lb > (3 * n) // 4, "5 > floor(3n/4) = %d, so Theorem 4.5 fails at n = 6" % ((3 * n) // 4))

# explicit level-one circuit with 5 products
found = None
lin = range(1, 1 << n)
for u in lin:
    for v in lin:
        if u >= v:
            continue
        q = product(n, u, v)
        if not any(q):
            continue
        if rk(add(f1, q)) == 4 and rk(add(f2, q)) == 4:
            found = (u, v)
            break
    if found:
        break
check(found is not None, "found a common helper product q = u*v with rank(f_i + q) = 4 for i = 1, 2")
u, v = found
q = product(n, u, v)
d1 = symplectic_decomposition(n, add(f1, q))
d2 = symplectic_decomposition(n, add(f2, q))
prods = [(u, v)] + d1 + d2
check(len(prods) == 5, "level-one representation uses %d products" % len(prods))
# re-check: f1 = q + d1, f2 = q + d2 (quadratic parts), and each product has rank 2
acc1 = q
for a, b in d1:
    acc1 = add(acc1, product(n, a, b))
acc2 = q
for a, b in d2:
    acc2 = add(acc2, product(n, a, b))
check(acc1 == f1 and acc2 == f2, "f1 and f2 lie in span(products) modulo linear forms")
for k, (a, b) in enumerate(prods):
    print("     p%d = %s * %s" % (k + 1, lin_str(n, a), lin_str(n, b)))


# truth-table check of the same identity (as Boolean functions, modulo affine)
def tt_quad(n, M):
    out = []
    for z in range(1 << n):
        s = 0
        for i in range(n):
            for j in range(i + 1, n):
                if (M[i] >> j) & 1 and (z >> i) & 1 and (z >> j) & 1:
                    s ^= 1
        out.append(s)
    return out


def tt_prod(n, a, b):
    return [(bin(a & z).count("1") & 1) & (bin(b & z).count("1") & 1) for z in range(1 << n)]


def is_affine(n, tt):
    c = tt[0]
    for z in range(1 << n):
        lin_val = c
        for i in range(n):
            if (z >> i) & 1:
                lin_val ^= tt[1 << i] ^ c
        if lin_val != tt[z]:
            return False
    return True


P = [tt_prod(n, a, b) for a, b in prods]
t1 = tt_quad(n, f1)
t2 = tt_quad(n, f2)
r1 = [t1[z] ^ P[0][z] ^ P[1][z] ^ P[2][z] for z in range(1 << n)]
r2 = [t2[z] ^ P[0][z] ^ P[3][z] ^ P[4][z] for z in range(1 << n)]
check(is_affine(n, r1) and is_affine(n, r2),
      "truth tables: f1 + p1 + p2 + p3 and f2 + p1 + p4 + p5 are affine, so L_1(f1, f2) <= 5")

# ---------------------------------------------------------------- Part 2: family
print("== Part 2: the family n = 2m, m odd >= 3 (n = 2 mod 4, n >= 6) ==")
C2 = [[0, 1], [1, 1]]            # companion of x^2 + x + 1
C3 = [[0, 0, 1], [1, 0, 1], [0, 1, 0]]  # companion of x^3 + x + 1


def block_matrix(m):
    # m = 2a + 3b
    for b in range(m // 3 + 1):
        if (m - 3 * b) % 2 == 0:
            a = (m - 3 * b) // 2
            break
    blocks = [C2] * a + [C3] * b
    Mx = [[0] * m for _ in range(m)]
    off = 0
    for B in blocks:
        k = len(B)
        for i in range(k):
            for j in range(k):
                Mx[off + i][off + j] = B[i][j]
        off += k
    return Mx


def bilinear_form(m, A):
    """quadratic form sum_{i,j} A[i][j] x_i y_j on 2m variables (x = 1..m, y = m+1..2m)."""
    mons = []
    for i in range(m):
        for j in range(m):
            if A[i][j]:
                mons.append((i + 1, m + j + 1))
    return form(2 * m, mons)


def mat_rank(A):
    return rank([int("".join(str(b) for b in row[::-1]), 2) for row in A])


all_ok = True
for m in range(2, 26):
    A = block_matrix(m)
    I_A = [[A[i][j] ^ (1 if i == j else 0) for j in range(m)] for i in range(m)]
    assert mat_rank(A) == m and mat_rank(I_A) == m
    I = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    g1 = bilinear_form(m, I)
    g2 = bilinear_form(m, A)
    ranks = (rk(g1), rk(g2), rk(add(g1, g2)))
    nn = 2 * m
    bound = -(-3 * m // 2)
    ok = ranks == (nn, nn, nn)
    all_ok &= ok
    if m % 2 == 1:
        ok2 = bound > (3 * nn) // 4
        all_ok &= ok2
        print("     n = %2d: ranks %s, L_1 >= %d > %d = floor(3n/4)" % (nn, ranks, bound, (3 * nn) // 4))
    else:
        all_ok &= bound <= (3 * nn) // 4
check(all_ok, "for every m in [2, 25] the three nonzero forms have rank 2m; for odd m the bound beats floor(3n/4)")

# ---------------------------------------------------------------- Part 3: (*) in Theorem 4.6
print("== Part 3: condition (*) in the proof of Theorem 4.6 ==")


def optimal_gs(n, fa, fb, L1):
    """All g with D(g) inside D(fa) & D(fb) satisfying Theorem 4.1's properties
    L(fa) = L(fa+g) + L(g), L(fb) = L(fb+g) + L(g), L(fa+g)+L(fb+g)+L(g) = L_1.
    (Any g with the first property has D(g) inside D(fa), so nothing is missed.)"""
    W = sorted(D(fa) & D(fb))
    # basis of the intersection
    basis = []
    for w in W:
        if w and rank(basis + [w]) > len(basis):
            basis.append(w)
    pairs = list(itertools.combinations(range(len(basis)), 2))
    gens = [product(n, basis[i], basis[j]) for i, j in pairs]
    res = []
    for mask in range(1 << len(gens)):
        g = [0] * n
        for k in range(len(gens)):
            if (mask >> k) & 1:
                g = add(g, gens[k])
        rg = rk(g)
        ra, rb = rk(add(fa, g)), rk(add(fb, g))
        if rk(fa) == ra + rg and rk(fb) == rb + rg and (ra + rb + rg) // 2 == L1 and (ra + rb + rg) % 2 == 0:
            res.append(g)
    return res


def star_count(n, pencil, L1, label):
    names = ["f1", "f2", "f1+f2"]
    tot_g = tot_star = 0
    for a, b in itertools.permutations(range(3), 2):
        fa, fb = pencil[a], pencil[b]
        gs = optimal_gs(n, fa, fb, L1)
        ns = 0
        for g in gs:
            if D(fa) & D(add(fb, g)) == D(add(fa, g)) & D(add(fb, g)):
                ns += 1
        tot_g += len(gs)
        tot_star += ns
        print("     %s basis (%s, %s): %d optimal g, (*) holds for %d" % (label, names[a], names[b], len(gs), ns))
    return tot_g, tot_star


pen6 = [f1, f2, f3]
tg, ts = star_count(6, pen6, 5, "6-var pair")
check(tg == 1008 and ts == 0, "6-variable pair: %d optimal g over 6 ordered bases, (*) holds for %d" % (tg, ts))

# pencil B (7 variables): f1 = p1 + z7 z4, f2 = p2
n7 = 7
b1 = form(n7, [(1, 4), (2, 5), (3, 6), (7, 4)])
b2 = form(n7, [(1, 6), (2, 4), (2, 6), (3, 5)])
b3 = add(b1, b2)
rB = (rk(b1), rk(b2), rk(b3))
check(rB == (6, 6, 6), "pencil B ranks %s (all degenerate in 7 variables)" % (rB,))
check(len(span([x for x in b1 + b2 if x])) == 1 << 7, "pencil B: D(f1) + D(f2) is all 7 linear forms")
# L_1(B) = 5: lower bound by counting, upper bound by a common helper product
hb = None
for u in range(1, 1 << n7):
    for v in range(u + 1, 1 << n7):
        qq = product(n7, u, v)
        if any(qq) and rk(add(b1, qq)) == 4 and rk(add(b2, qq)) == 4:
            hb = (u, v)
            break
    if hb:
        break
check(hb is not None, "pencil B: L_1 = 5 (count gives >= 5, a helper product gives <= 1 + 2 + 2)")
tg, ts = star_count(7, [b1, b2, b3], 5, "pencil B")
check(tg == 240 and ts == 0, "pencil B: %d optimal g over 6 ordered bases, (*) holds for %d" % (tg, ts))

# control: the paper's own 4-variable example (p. 322) IS covered after a change of basis
n4 = 4
c1 = form(n4, [(1, 2), (3, 4)])
c2 = form(n4, [(1, 3), (2, 4)])
c3 = add(c1, c2)
tg, ts = star_count(4, [c1, c2, c3], 3, "p.322 example")
check(ts == 4, "control: the p. 322 example has (*) in the 4 bases containing f1+f2 (proof applies)")

print()
if FAIL:
    print("FAILED: %d check(s)" % len(FAIL))
    sys.exit(1)
print("ALL CHECKS PASSED")

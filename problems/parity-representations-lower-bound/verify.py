#!/usr/bin/env python3
"""Finite, exact checks for the lower bound on t-parity representations (Hrubes, Problem 1).

The theorem is asymptotic and conditional on Corollary 6.2 of OpenAI's paper "Euclidean geometry in the
asymptotic spectrum of tensors" (2026-11-24). This script checks the elementary lemmas exactly
(integers and rationals, standard library only):
 1. seven 8 x 8 integer matrices (octonion right multiplications) that are skew-symmetric, orthogonal and
    pairwise anticommuting;
 2. the sign rules e_A^T = (-1)^{|A|(|A|+1)/2} e_A and e_A e_B = (-1)^{|A||B| - |A cap B|} e_B e_A
    for all 128 subsets A, B of a 7-set;
 3. |Z_0(t)| = 2^{t-2} + 2^{t/2-1} cos(pi t/4) >= 2^{t-3} (t = 3..30), and rho(2^r) >= 2r (r <= 40);
 4. Lemma 3 at t = 7, n = 8: for a 7-parity representation on Z_0(7) with nonzero (3/5) products on odd
    intersections, H_A H_A^T = I and H_A H_B^T + H_B H_A^T = 0 for all A != B, i.e. the sum-of-squares
    identity holds identically; the control with sets of size 2 and 4 mixed fails;
 5. Lemma 2 on that formula: 2G + 2G^beta = 4 [p = p'][q = q'] for all index tuples;
 6. the constants (sqrt5 - 1)/2 = 0.6180339887... and H(1/4) = 0.8112781244....
python3 verify.py      (a few seconds)
"""
import itertools, math, sys
from fractions import Fraction


def qmul(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return (a0*b0 - a1*b1 - a2*b2 - a3*b3, a0*b1 + a1*b0 + a2*b3 - a3*b2,
            a0*b2 - a1*b3 + a2*b0 + a3*b1, a0*b3 + a1*b2 - a2*b1 + a3*b0)


def qconj(a):
    return (a[0], -a[1], -a[2], -a[3])


def omul(x, y):        # Cayley-Dickson: (a,b)(c,d) = (ac - d*b, da + bc*)
    a, b, c, d = x[:4], x[4:], y[:4], y[4:]
    l, r, q, s = qmul(a, c), qmul(qconj(d), b), qmul(d, a), qmul(b, qconj(c))
    return tuple(l[i] - r[i] for i in range(4)) + tuple(q[i] + s[i] for i in range(4))


N = 8
E = [tuple(int(i == k) for i in range(N)) for k in range(N)]
I = [list(r) for r in E]
def mm(A, B): return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def tr(A): return [list(r) for r in zip(*A)]
def add(A, B): return [[a + b for a, b in zip(r, s)] for r, s in zip(A, B)]
def scal(c, A): return [[c * a for a in r] for r in A]
def iszero(A): return all(a == 0 for r in A for a in r)

ok = True
mats = [[list(omul(E[k], E[i])) for k in range(N)] for i in range(1, 8)]   # row k = e_k * u_i
c1 = all(iszero(add(M, tr(M))) and mm(M, tr(M)) == I for M in mats)
c2 = all(iszero(add(mm(mats[i], mats[j]), mm(mats[j], mats[i]))) for i in range(7) for j in range(i + 1, 7))
print("1. 7 skew-symmetric, orthogonal, pairwise anticommuting 8x8 integer matrices:", c1 and c2)
ok &= c1 and c2

def eA(A):
    M = I
    for i in sorted(A): M = mm(M, mats[i])
    return M

subsets = [frozenset(c) for k in range(8) for c in itertools.combinations(range(7), k)]
EA = {A: eA(A) for A in subsets}
bad = 0
for A in subsets:
    k = len(A)
    if tr(EA[A]) != scal((-1) ** (k * (k + 1) // 2), EA[A]): bad += 1
for A in subsets:
    for B in subsets:
        if mm(EA[A], EA[B]) != scal((-1) ** (len(A) * len(B) - len(A & B)), mm(EA[B], EA[A])): bad += 1
print("2. sign rules on all 128 subsets / 16384 ordered pairs, failures:", bad)
ok &= bad == 0

def z0count(t): return sum(math.comb(t, k) for k in range(0, t + 1, 4))
c3 = all(z0count(t) == round(2 ** (t - 2) + 2 ** (t / 2 - 1) * math.cos(math.pi * t / 4)) and z0count(t) >= 2 ** (t - 3)
         for t in range(3, 31))
def rho(n):
    v = (n & -n).bit_length() - 1; a, b = divmod(v, 4); return 8 * a + 2 ** b
c3b = all(rho(2 ** r) >= 2 * r for r in range(1, 41)) and all(rho(2 ** math.ceil((t + 1) / 2)) >= t + 1 for t in range(1, 80))
print("3. |Z_0(t)| formula and >= 2^(t-3) for t = 3..30:", c3, "; Hurwitz-Radon rho(2^r) >= 2r:", c3b)
ok &= c3 and c3b

# 4. a 7-parity representation on Z_0(7) with nonzero products on odd intersections
def build_rep(fam):
    pairs, used = [], set()
    for a, b in itertools.combinations(range(len(fam)), 2):
        if a in used or b in used: continue
        if len(fam[a] & fam[b]) % 2 == 1: pairs.append((a, b)); used |= {a, b}
    D = len(pairs) * 2 + (len(fam) - len(used))
    xi = [[Fraction(0)] * D for _ in fam]; col = 0
    for a, b in pairs:
        xi[a][col] = Fraction(1); xi[b][col] = Fraction(3, 5); xi[b][col + 1] = Fraction(4, 5); col += 2
    for a in range(len(fam)):
        if a not in used: xi[a][col] = Fraction(1); col += 1
    return xi, len(pairs)

def ip(u, v): return sum(a * b for a, b in zip(u, v))

def lemma3(fam, xi):
    """Return the number of failures of H_A H_A^T = I, H_A H_B^T + H_B H_A^T = 0 (A != B), where
    H_A H_B^T = <xi(A), xi(B)> e_A e_B^T."""
    fails = 0
    for a, A in enumerate(fam):
        if scal(ip(xi[a], xi[a]), mm(EA[A], tr(EA[A]))) != I: fails += 1
        for b in range(a + 1, len(fam)):
            B = fam[b]; g = ip(xi[a], xi[b])
            if not iszero(scal(g, add(mm(EA[A], tr(EA[B])), mm(EA[B], tr(EA[A]))))): fails += 1
    return fails

def is_parity_rep(fam, xi):
    return all(ip(xi[a], xi[a]) == 1 for a in range(len(fam))) and all(
        ip(xi[a], xi[b]) == 0 for a, b in itertools.combinations(range(len(fam)), 2) if len(fam[a] & fam[b]) % 2 == 0)

Z0 = [A for A in subsets if len(A) % 4 == 0]
xi, npairs = build_rep(Z0)
f = lemma3(Z0, xi)
print("4. Z_0(7): %d sets, D = %d, %d odd pairs with product 3/5; valid representation: %s; identity failures: %d"
      % (len(Z0), len(xi[0]), npairs, is_parity_rep(Z0, xi), f))
ok &= f == 0 and is_parity_rep(Z0, xi) and npairs > 0
A2, B4 = frozenset({0, 1}), frozenset({0, 2, 3, 4})
mixed = [A2, B4]
xim = [[Fraction(1), Fraction(0)], [Fraction(3, 5), Fraction(4, 5)]]
fm = lemma3(mixed, xim)
print("   control: A = {0,1} (size 2), B = {0,2,3,4} (size 4), product 3/5: identity fails:", fm > 0)
ok &= fm > 0

# 5. Lemma 2 applied to the formula of step 4: G(p,q,p',q') = (e_A e_B^T)[p][p'] <xi(A), xi(B)>, q = A, q' = B
bad2 = 0
G = {}
for a, A in enumerate(Z0):
    for b, B in enumerate(Z0):
        G[(a, b)] = scal(ip(xi[a], xi[b]), mm(EA[A], tr(EA[B])))
for a in range(len(Z0)):
    for b in range(len(Z0)):
        Gab, Gba = G[(a, b)], G[(b, a)]          # G^beta(p, a, p', b) = G(p, b, p', a)
        for p in range(N):
            for pp in range(N):
                lhs = 2 * Gab[p][pp] + 2 * Gba[p][pp]
                if lhs != 4 * (p == pp) * (a == b): bad2 += 1
print("5. Lemma 2 on the [8, 36, %d] formula: 2G + 2G^beta = 4 * wire, failures: %d" % (8 * len(xi[0]), bad2))
ok &= bad2 == 0

g0 = (math.sqrt(5) - 1) / 2
H = 2 - 0.75 * math.log2(3)
print("6. (sqrt5-1)/2 = %.13f, H(1/4) = %.13f; 0.618 < gamma0 and H(1/4) > 0.811: %s"
      % (g0, H, g0 > 0.618 and H > 0.811))
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
sys.exit(0 if ok else 1)

#!/usr/bin/env python3
"""Verifier for: one-sided XOR-AND circuits computing a pair of quadratic
functions need (L(f1) + L(f2) + L(f1+f2)) / 2 AND gates.

Standard library only.  Exit code 0 iff every check passes.

Circuit encoding.  Variables x_0..x_{n-1}.  Gate j computes A_j * B_j where
each input is (xmask, gmask, const): the XOR of the variables in xmask, of the
earlier gates in gmask, and of the constant.  The circuit is one-sided if every
B_j has gmask = 0 (B_j is an affine form in the variables only).
Outputs are XORs of gates (a 'mask' over gates); affine terms are irrelevant.
"""
import random
import sys
from fractions import Fraction
from itertools import product as iproduct

FAIL = []


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


def parity(v):
    return bin(v).count("1") & 1


def eval_input(inp, x, gvals):
    xm, gm, c = inp
    v = parity(xm & x) ^ c
    j = 0
    while gm:
        if gm & 1:
            v ^= gvals[j]
        gm >>= 1
        j += 1
    return v


def gate_values(circ, n, x):
    g = []
    for A, B in circ:
        g.append(eval_input(A, x, g) & eval_input(B, x, g))
    return g


def truth_table(circ, n, mask):
    out = []
    for x in range(1 << n):
        g = gate_values(circ, n, x)
        out.append(sum(g[j] for j in range(len(circ)) if (mask >> j) & 1) & 1)
    return out


def anf(tt, n):
    a = list(tt)
    for i in range(n):
        for x in range(1 << n):
            if (x >> i) & 1:
                a[x] ^= a[x ^ (1 << i)]
    return a


def rank(rows):
    basis = []
    for v in rows:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


def L_of(tt, n):
    """None if degree > 2, else half the rank of the quadratic part."""
    a = anf(tt, n)
    rows = [0] * n
    for mon in range(1 << n):
        if a[mon]:
            d = bin(mon).count("1")
            if d > 2:
                return None
            if d == 2:
                i, j = [k for k in range(n) if (mon >> k) & 1]
                rows[i] ^= 1 << j
                rows[j] ^= 1 << i
    r = rank(rows)
    assert r % 2 == 0
    return r // 2


def noise_sums(circ, n):
    """S[mask][x] = sum over branches e of (-1)^{Delta_mask(x, e)}, where in branch e
    each AND is replaced by zeta = (e2+1)a + (e1+1)b + (e1+1)(e2+1), which differs
    from a*b exactly when (a, b) = (e1, e2).  b_mask(x) = S / 4^s."""
    s = len(circ)
    nm = 1 << s
    S = [[0] * (1 << n) for _ in range(nm)]
    for x in range(1 << n):
        g = gate_values(circ, n, x)
        for e in iproduct(range(4), repeat=s):
            z = []
            for j, (A, B) in enumerate(circ):
                a = eval_input(A, x, z)
                b = eval_input(B, x, z)
                e1, e2 = e[j] & 1, e[j] >> 1
                zeta = ((e2 ^ 1) & a) ^ ((e1 ^ 1) & b) ^ ((e1 ^ 1) & (e2 ^ 1))
                assert ((a & b) ^ zeta) == (1 if (a, b) == (e1, e2) else 0)
                z.append(zeta)
            w = 0
            for j in range(s):
                w |= (g[j] ^ z[j]) << j
            for mask in range(1, nm):
                S[mask][x] += -1 if parity(w & mask) else 1
    return S


def random_input(n, gates_allowed, rng):
    return (rng.randrange(1 << n), rng.randrange(1 << gates_allowed) if gates_allowed else 0, rng.randrange(2))


def random_one_sided(n, s, rng):
    circ = []
    for j in range(s):
        A = random_input(n, j, rng)
        B = (rng.randrange(1, 1 << n), 0, rng.randrange(2))
        circ.append((A, B))
    return circ


# ---------------------------------------------------------------- Part 1
print("== Part 1: Theorem (one-sided circuits) on random one-sided circuits ==")
rng = random.Random(20261203)
n_triples = 0
worst = None
pointwise_ok = True
bias_ok = True
pow2_ok = True
for trial in range(60):
    n = rng.choice([3, 4, 5])
    s = rng.choice([2, 3, 4, 5])
    circ = random_one_sided(n, s, rng)
    S = noise_sums(circ, n)
    full = 4 ** s
    Ls = {}
    for mask in range(1, 1 << s):
        tt = truth_table(circ, n, mask)
        Ls[mask] = L_of(tt, n)
        for x in range(1 << n):
            val = S[mask][x]
            # pointwise value must be 4^s * 2^{-k} for some k >= 0
            if val <= 0 or full % val or (full // val) & (full // val - 1):
                pow2_ok = False
        if Ls[mask] is not None:
            tot = sum(S[mask])
            if Fraction(tot, full << n) > Fraction(1, 2 ** Ls[mask]):
                bias_ok = False
    for m1 in range(1, 1 << s):
        for m2 in range(m1 + 1, 1 << s):
            m3 = m1 ^ m2
            if m3 < m2:
                continue
            for x in range(1 << n):
                if S[m1][x] * S[m2][x] * S[m3][x] < 4 ** (2 * s):
                    pointwise_ok = False
            if None in (Ls[m1], Ls[m2], Ls[m3]):
                continue
            n_triples += 1
            d = Ls[m1] + Ls[m2] + Ls[m3] - 2 * s
            worst = d if worst is None else max(worst, d)
check(pow2_ok, "one-sided: every b_c(x) equals 2^{-k} for an integer k >= 0 (positive)")
check(pointwise_ok, "one-sided: b_1 b_2 b_3 >= 4^{-s} at every point, for every triple c1, c2, c1+c2")
check(bias_ok, "|E_x b_c| <= 2^{-L(f_c)} for every output combination of degree <= 2")
check(worst is not None and worst <= 0,
      "L(f1)+L(f2)+L(f1+f2) - 2s <= 0 on all %d degree<=2 triples (max = %s)" % (n_triples, worst))

# ---------------------------------------------------------------- Part 2
print("== Part 2: equality for F_4 multiplication (Karatsuba) and its direct sums ==")


def karatsuba_blocks(j):
    """4j variables a0,a1,b0,b1 per block; 3 one-level gates per block."""
    n = 4 * j
    circ = []
    for t in range(j):
        a0, a1, b0, b1 = (1 << (4 * t)), (1 << (4 * t + 1)), (1 << (4 * t + 2)), (1 << (4 * t + 3))
        circ.append(((a0, 0, 0), (b0, 0, 0)))            # P1 = a0 b0
        circ.append(((a1, 0, 0), (b1, 0, 0)))            # P2 = a1 b1
        circ.append(((a0 | a1, 0, 0), (b0 | b1, 0, 0)))  # P3 = (a0+a1)(b0+b1)
    m0 = m1 = 0
    for t in range(j):
        m0 |= (1 << (3 * t)) | (1 << (3 * t + 1))        # c0 = P1 + P2
        m1 |= (1 << (3 * t)) | (1 << (3 * t + 2))        # c1 = P1 + P3 (+ affine)
    return n, circ, m0, m1


for j in (1, 2, 3):
    n, circ, m0, m1 = karatsuba_blocks(j)
    t0 = truth_table(circ, n, m0)
    t1 = truth_table(circ, n, m1)
    t2 = [p ^ q for p, q in zip(t0, t1)]
    Lv = (L_of(t0, n), L_of(t1, n), L_of(t2, n))
    s = len(circ)
    check(Lv == (2 * j, 2 * j, 2 * j) and sum(Lv) == 2 * s,
          "B_2^(+%d): ranks of f1, f2, f1+f2 all %d (nondegenerate), sum L = %d = 2s with s = %d one-level gates"
          % (j, 4 * j, sum(Lv), s))
    # cross-check the product of F_4 = F_2[w]/(w^2+w+1) on the first block
    if j == 1:
        okmul = True
        for x in range(16):
            a0, a1, b0, b1 = x & 1, (x >> 1) & 1, (x >> 2) & 1, (x >> 3) & 1
            c0 = (a0 & b0) ^ (a1 & b1)
            c1 = (a0 & b1) ^ (a1 & b0) ^ (a1 & b1)
            okmul &= t0[x] == c0 and t1[x] == c1
        check(okmul, "the j = 1 circuit computes F_4 multiplication (coordinates c0, c1)")

# ---------------------------------------------------------------- Part 3
print("== Part 3: the pointwise inequality fails for general circuits ==")
# x1..x4 -> bits 0..3 ; inputs (xmask, gmask, const)
X1, X2, X3, X4 = 1, 2, 4, 8
gen = [
    ((X2, 0, 0), (X1 | X2 | X3 | X4, 0, 0)),          # g0 = x2 (x1+x2+x3+x4)
    ((X1, 0, 1), (X4, 0, 1)),                          # g1 = (x1+1)(x4+1)
    ((X1 | X4, 0, 1), (X1 | X3 | X4, 0, 1)),           # g2 = (x1+x4+1)(x1+x3+x4+1)
    ((X1 | X4, 0b011, 1), (0, 0b110, 1)),              # g3 = (x1+x4+g0+g1+1)(g1+g2+1)
    ((X1 | X4, 0b111, 0), (X3, 0b001, 1)),             # g4 = (x1+x4+g0+g1+g2)(x3+g0+1)
]
n = 4
s = len(gen)
S = noise_sums(gen, n)
masks = (0b00111, 0b11000, 0b11111)
degs_ok = all(L_of(truth_table(gen, n, m), n) is not None for m in masks)
check(degs_ok, "outputs g0+g1+g2, g3+g4 and their sum all have degree <= 2")
bs = [Fraction(sum(S[m]), (4 ** s) << n) for m in masks]
print("     E_x b = %s" % ", ".join(str(b) for b in bs))
prod = bs[0] * bs[1] * bs[2]
check(bs == [Fraction(1, 8), Fraction(9, 128), Fraction(27, 256)] and prod == Fraction(243, 256) / 4 ** s,
      "product of average biases = (243/256) * 4^{-5} < 4^{-5}")
Lv = [L_of(truth_table(gen, n, m), n) for m in masks]
check(sum(Lv) <= 2 * s, "this circuit still satisfies sum L = %d <= 2s = %d (not a counterexample to the inequality)"
      % (sum(Lv), 2 * s))

print()
if FAIL:
    print("FAILED: %d check(s)" % len(FAIL))
    sys.exit(1)
print("ALL CHECKS PASSED")

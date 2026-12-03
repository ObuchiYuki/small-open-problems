#!/usr/bin/env python3
"""Checks for the counterexample family to U'' (shortcut truncation of AND/OR formulas).

Standard library only (Python 3.10+).
 1. Exact Lambda by brute force over all taggings and inputs for F_{1,1} and F_{1,2} (two top trees).
 2. Claim 2: exact arithmetic in Q(sqrt5): the induction step of the domination argument, and
    min over all taggings of E[L] on T_1 (16 taggings) and T_2 (65536 taggings) equals (1-phi)(4 phi)^d.
 3. Claim 3: the counterexample numbers (smallest d and k from Claim 3; d = 3, k = 930 from Claim 4).
 4. Claim 4: exact v_mu(T_d) = 19/16, 57/16 for d = 1, 2 (all taggings), and the grid certificate
    (fronts 6, 57, 440, 2078; minima 5089, 5451, 5841, 6191; S_4 dominated by S_3).
python3 verify.py      (about 5 seconds)
"""
import itertools, math, sys
from bisect import bisect_right
from collections import defaultdict
from decimal import Decimal, getcontext
from fractions import Fraction

ok = True

# ---------------------------------------------------------------- formulas and folding
# Formula: ('leaf', var, positive?) | ('and', L, R) | ('or', L, R)
def leaves(F):
    return [F] if F[0] == 'leaf' else leaves(F[1]) + leaves(F[2])

def fold(F, x, sigma, it):
    """('c', 0/1) if F folds to a constant, else ('f', number of surviving symbolic leaves)."""
    if F[0] == 'leaf':
        s = sigma[next(it)]
        lit = x[F[1]] if F[2] else 1 - x[F[1]]
        if s == 'P' and lit == 0: return ('c', 0)
        if s == 'N' and lit == 1: return ('c', 1)
        return ('f', 1)
    a = fold(F[1], x, sigma, it); b = fold(F[2], x, sigma, it)
    if F[0] == 'and':
        if a == ('c', 0) or b == ('c', 0): return ('c', 0)
        if a == ('c', 1): return b
        if b == ('c', 1): return a
    else:
        if a == ('c', 1) or b == ('c', 1): return ('c', 1)
        if a == ('c', 0): return b
        if b == ('c', 0): return a
    return ('f', a[1] + b[1])

def L(F, x, sigma):
    r = fold(F, x, sigma, iter(range(len(sigma))))
    return 0 if r[0] == 'c' else r[1]

def Lambda(F, nvars):
    s = len(leaves(F)); best = None
    xs = list(itertools.product([0, 1], repeat=nvars))
    for sigma in itertools.product('PN', repeat=s):
        m = 0
        for x in xs:
            m = max(m, L(F, x, sigma))
            if best is not None and m >= best: break
        if best is None or m < best: best = m
    return best

def T(d, start=0):     # read-once alternating tree on 4^d variables, AND above the leaves, OR at the root
    def build(level, lo):
        if level == 0: return ('leaf', lo, True), lo + 1
        a, lo = build(level - 1, lo); b, lo = build(level - 1, lo)
        return (('and' if level % 2 == 1 else 'or'), a, b), lo
    return build(2 * d, start)[0]

def F_family(d, k, top='or'):   # blocks Q_i = (T_d(x) AND y_i) OR y'_i, joined by a chain of `top` gates
    H = 4 ** d; blocks = []
    for i in range(k):
        y, yp = H + 2 * i, H + 2 * i + 1
        blocks.append(('or', ('and', T(d), ('leaf', y, True)), ('leaf', yp, True)))
    G = blocks[0]
    for b in blocks[1:]: G = (top, G, b)
    return G, H + 2 * k

expect = {(1, 'or'): 6, (2, 'or'): 8, (2, 'and'): 8}
for (k, top), want in expect.items():
    G, nv = F_family(1, k, top)
    lam = Lambda(G, nv)
    print("1. Lambda(F_{1,%d}, top tree of %s gates) = %d   (n = %d, s = %d)" % (k, top, lam, nv, len(leaves(G))))
    ok &= lam == want

# ---------------------------------------------------------------- Claim 2, exact in Q(sqrt5)
class Q5:
    """a + b sqrt5 with rational a, b."""
    __slots__ = ("a", "b")
    def __init__(self, a, b=0): self.a, self.b = Fraction(a), Fraction(b)
    def __add__(s, o): o = o if isinstance(o, Q5) else Q5(o); return Q5(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return Q5(-s.a, -s.b)
    def __sub__(s, o): return s + (-(o if isinstance(o, Q5) else Q5(o)))
    def __rsub__(s, o): return Q5(o) - s
    def __mul__(s, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(s.a * o.a + 5 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = o if isinstance(o, Q5) else Q5(o)
        den = o.a * o.a - 5 * o.b * o.b
        return s * Q5(o.a / den, -o.b / den)
    def __eq__(s, o): o = o if isinstance(o, Q5) else Q5(o); return s.a == o.a and s.b == o.b
    def __hash__(s): return hash((s.a, s.b))
    def sign(s):          # sign of a + b sqrt5, exactly
        if s.b == 0: return (s.a > 0) - (s.a < 0)
        if s.a == 0: return (s.b > 0) - (s.b < 0)
        if (s.a > 0) == (s.b > 0): return 1 if s.a > 0 else -1
        c = s.a * s.a - 5 * s.b * s.b        # same sign as |a| - |b| sqrt5
        return (1 if s.a > 0 else -1) * ((c > 0) - (c < 0))
    def __le__(s, o): return (s - o).sign() <= 0
    def __lt__(s, o): return (s - o).sign() < 0

phi = Q5(Fraction(-1, 2), Fraction(1, 2))          # (sqrt5 - 1)/2
assert phi * phi == 1 - phi

def g_and(A, B):
    za, oa, ea = A; zb, ob, eb = B
    return (1 - (1 - za) * (1 - zb), oa * ob, ea * (1 - zb) + eb * (1 - za))

def g_or(A, B):
    za, oa, ea = A; zb, ob, eb = B
    return (za * zb, 1 - (1 - oa) * (1 - ob), ea * (1 - ob) + eb * (1 - oa))

def below(X, Y):     # X is dominated by Y in the order (z <= z', o <= o', e >= e')  [X "⪯" Y]
    return X[0] <= Y[0] and X[1] <= Y[1] and Y[2] <= X[2]

a = Q5(1)            # the step is linear in a; check it at a = 1
Nj, Pj = (Q5(0), phi, a), (1 - phi, Q5(0), a / phi)
X1, X2 = g_and(Nj, Nj), g_and(Pj, Pj)
NP = g_and(Nj, Pj)
N1, P1, X12 = g_or(X1, X1), g_or(X2, X2), g_or(X1, X2)
step = (X1 == (Q5(0), phi * phi, 2 * a) and X2 == (phi, Q5(0), 2 * a) and below(NP, X2)
        and N1 == (Q5(0), phi, 4 * phi * a) and P1 == (1 - phi, Q5(0), 4 * a) and below(X12, N1)
        and P1[2] == N1[2] / phi and Nj[2] / phi == Pj[2])
base = ((Q5(0), phi, 1 - phi) == (Q5(0), phi, (1 - phi) * Q5(1))) and (1 - phi) / phi == phi
print("2. Claim 2 induction step and base, exact in Q(sqrt5):", step and base)
ok &= step and base

def triple(F, sigma, it):
    if F[0] == 'leaf':
        return (Q5(0), phi, 1 - phi) if sigma[next(it)] == 'N' else (1 - phi, Q5(0), phi)
    A = triple(F[1], sigma, it); B = triple(F[2], sigma, it)
    return g_and(A, B) if F[0] == 'and' else g_or(A, B)

def min_e_fast(d):
    """min over all taggings of E[L] on T_d, by enumerating the distinct triples bottom-up (exact)."""
    S = {(Q5(0), phi, 1 - phi), (1 - phi, Q5(0), phi)}
    for level in range(1, 2 * d + 1):
        g = g_and if level % 2 == 1 else g_or
        S = {g(A, B) for A in S for B in S}
    m = None
    for t in S:
        if m is None or t[2] < m: m = t[2]
    return m

for d in (1, 2):
    target = (1 - phi) * (4 * phi) if d == 1 else (1 - phi) * (4 * phi) * (4 * phi)
    if d == 1:
        Td = T(1)
        vals = [triple(Td, sg, iter(range(4)))[2] for sg in itertools.product('PN', repeat=4)]
        m = vals[0]
        for v in vals: m = v if v < m else m
        how = "all 16 taggings"
    else:
        m = min_e_fast(2)
        how = "all 65536 taggings (distinct subtree triples)"
    good = m == target
    print("   d = %d: min over %s of E[L] = (1-phi)(4phi)^d exactly: %s" % (d, how, good))
    ok &= good
# direct sum over inputs for d = 1 (independent of the recurrence), exact
Td = T(1); worst = True
for sg in itertools.product('PN', repeat=4):
    direct = Q5(0)
    for x in itertools.product([0, 1], repeat=4):
        w = Q5(1)
        for b in x: w = w * (phi if b else 1 - phi)
        direct = direct + w * L(Td, x, sg)
    worst &= direct == triple(Td, sg, iter(range(4)))[2]
print("   recurrence equals the direct sum over the 16 inputs for all taggings of T_1:", worst)
ok &= worst

# ---------------------------------------------------------------- Claim 3 numbers
getcontext().prec = 60
s5 = Decimal(5).sqrt(); ph = (s5 - 1) / 2
def ad(d): return (1 - ph) * (4 * ph) ** d
first = None
for d in range(1, 12):
    H = 4 ** d; A = ad(d) + 1
    # Lambda >= k A beats sqrt(n s) iff k A^2 > (H + 2k)(H + 2); possible for some k iff A^2 > 2(H + 2)
    if A * A > 2 * (H + 2):
        k = int(((H * (H + 2)) / (A * A - 2 * (H + 2)))) + 1
        while not (k * A * A > (H + 2 * k) * (H + 2)): k += 1
        while k > 1 and (k - 1) * A * A > (H + 2 * (k - 1)) * (H + 2): k -= 1
        first = (d, k); break
print("3. Claim 3 bound alone first beats sqrt(n s) at d = %d, k = %d" % first)
ok &= first == (7, 19016)
ratio = [float((ad(d) + 1) ** 2 / (3 * (4 ** d + 2))) for d in (10, 20, 40)]
print("   k = 4^d: lower bound on Lambda^2/(n s) = %.3g, %.3g, %.3g at d = 10, 20, 40 (grows like (6-2sqrt5)^d)" % tuple(ratio))
vb = Fraction(5841, 12000) * Fraction(14, 5) ** 3
d, k = 3, 930
n, s = 4 ** d + 2 * k, k * (4 ** d + 2)
lam = math.ceil(k * (vb + 1))
print("   with Claim 4 at d = 3, k = 930: n = %d, s = %d, Lambda >= %d, Lambda^2 = %d > n s = %d: %s"
      % (n, s, lam, lam * lam, n * s, lam * lam > n * s))
ok &= lam == 10868 and lam * lam > n * s

# ---------------------------------------------------------------- Claim 4
def and_exact(A, B):
    z1, o1, a0, a1 = A; z2, o2, b0, b1 = B
    return ((Fraction(3, 4)) * (z1 + z2) - Fraction(1, 2) * z1 * z2, o1 * o2,
            Fraction(1, 2) * (a0 * (1 - z2) + b0 * (1 - z1)) + Fraction(1, 4) * (a0 + b1 * (1 - z1))
            + Fraction(1, 4) * (b0 + a1 * (1 - z2)), a1 + b1)

def or_exact(A, B):
    sw = lambda t: (t[1], t[0], t[3], t[2])
    return sw(and_exact(sw(A), sw(B)))

def v_mu_min(d):
    S = {(Fraction(0), Fraction(1), Fraction(1), Fraction(0)), (Fraction(1), Fraction(0), Fraction(0), Fraction(1))}
    for level in range(1, 2 * d + 1):
        g = and_exact if level % 2 == 1 else or_exact
        S = {g(A, B) for A in S for B in S}
    return min((t[2] + t[3]) / 2 for t in S)

vm = [v_mu_min(1), v_mu_min(2)]
print("4. exact v_mu(T_1) = %s, v_mu(T_2) = %s (all taggings)" % tuple(vm))
ok &= vm == [Fraction(19, 16), Fraction(57, 16)]
print("   the Claim 4 constant fails at d = 1, 2: %s, %s"
      % (Fraction(5841, 12000) * Fraction(14, 5) > vm[0], Fraction(5841, 12000) * Fraction(14, 5) ** 2 > vm[1]))

G, M, NUM, DEN = 60, 6000, 14, 5        # grid: zeta, omega in units 1/60; expectations in units 1/6000

def stair(pts):
    out = []; best = None
    for e0, e1 in sorted(set(pts)):
        if best is None or e1 < best: out.append((e0, e1)); best = e1
    return out

def dominator_tables(points, strict):
    cells = defaultdict(list)
    for z, o, e0, e1 in points: cells[(z, o)].append((e0, e1))
    own = {c: stair(v) for c, v in cells.items()}
    D = {}
    for z in range(G, -1, -1):
        for o in range(G, -1, -1):
            parts = D.get((z + 1, o), []) + D.get((z, o + 1), [])
            D[(z, o)] = stair(parts + own.get((z, o), [])) if (parts or (z, o) in own) else []
    if not strict: return D, own
    return {c: stair(D.get((c[0] + 1, c[1]), []) + D.get((c[0], c[1] + 1), [])) for c in own}, own

def dominated(table, z, o, e0, e1):
    """Is there a stored point with z' >= z, o' >= o, e0' <= e0, e1' <= e1?"""
    st = table.get((z, o), [])
    i = bisect_right(st, (e0, float("inf"))) - 1
    return i >= 0 and st[i][1] <= e1

def front(points):    # the "worse" Pareto front: points not dominated by another point
    S, own = dominator_tables(points, strict=True)
    return sorted((z, o, e0, e1) for (z, o), st in own.items() for e0, e1 in st if not dominated(S, z, o, e0, e1))

def cdiv(a, b): return -((-a) // b)

def gate(S, dual):
    """AND gate on the grid (OR = dual): zeta, omega rounded up, expectations rounded down."""
    if dual: S = [(o, z, e1, e0) for z, o, e0, e1 in S]
    R = []
    for i in range(len(S)):
        z1, o1, a0, a1 = S[i]
        for j in range(i, len(S)):
            z2, o2, b0, b1 = S[j]
            num = 2 * (a0 * (G - z2) + b0 * (G - z1)) + G * a0 + b1 * (G - z1) + G * b0 + a1 * (G - z2)
            R.append((cdiv(3 * G * (z1 + z2) - 2 * z1 * z2, 4 * G), cdiv(o1 * o2, G), num // (4 * G), a1 + b1))
    if dual: R = [(o, z, e1, e0) for z, o, e0, e1 in R]
    return front(R)

S = [(0, G, M, 0), (G, 0, 0, M)]       # N-leaf and P-leaf: (zeta, omega, e^0, e^1)
got = []
for t in range(1, 5):
    mid = gate(S, False)                                  # AND level, rounded, Pareto
    P = gate(mid, True)                                   # OR level, rounded, Pareto
    P = front([(z, o, e0 * DEN // NUM, e1 * DEN // NUM) for z, o, e0, e1 in P])   # rescale by 5/14, floor
    tab, _ = dominator_tables(S, strict=False)
    bad = sum(1 for p in P if not dominated(tab, *p))
    mn = min(e0 + e1 for _, _, e0, e1 in P)
    print("   grid t = %d: front size %d, min (e0+e1) = %d/6000, points of S_%d not dominated by S_%d: %d"
          % (t, len(P), mn, t, t - 1, bad))
    got.append((len(P), mn)); last_bad = bad; S = P
ok &= got == [(6, 5089), (57, 5451), (440, 5841), (2078, 6191)] and last_bad == 0
print("   => S_4 is dominated by S_3, so v_mu(T_d) >= (5841/12000)(14/5)^d for all d >= 3")

print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
sys.exit(0 if ok else 1)

#!/usr/bin/env python3
"""Verify the finite inputs of the proof that border rank can jump under reduction mod 2.

Standard library only.  Usage:  python3 verify.py      (about 1.5 minutes)
Checks every finite input used by the proof in README.md, and also the Lie-algebra
stabiliser dimensions 233 / 234 (a second route to the final contradiction).

All linear algebra is over F_2, with vectors stored as Python integers (bitsets).
Every condition checked below except (R_A), (R_B) is linear algebra over F_2, so the
dimensions are the same over the algebraic closure of F_2; (R_A), (R_B) are handled
by the Frobenius-cubic certificate described in README.md.
"""
import itertools
import json
import os
import sys
import time

T0 = time.time()
FAIL = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (" : " + detail if detail else "") +
          "  [%.1fs]" % (time.time() - T0), flush=True)
    if not ok:
        FAIL.append(name)


def reduce_int(x, basis):
    while x:
        y = basis.get(x.bit_length() - 1)
        if y is None:
            return x
        x ^= y
    return 0


def insert(x, basis):
    x = reduce_int(x, basis)
    if x:
        basis[x.bit_length() - 1] = x
        return True
    return False


def rank(vectors):
    b = {}
    for v in vectors:
        insert(v, b)
    return len(b)


def bits(lst):
    x = 0
    for t, v in enumerate(lst):
        if v:
            x |= 1 << t
    return x


here = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(here, "tensor_data.json")))
LA, LB, LC = ([[int(ch) for ch in row] for row in D[k]] for k in ("LA", "LB", "LC"))
r = len(LA)
print("r =", r)

# ---------------------------------------------------------------- 1. the integer tensor
S = {}
sup = [[[(i, v) for i, v in enumerate(L[l]) if v] for L in (LA, LB, LC)] for l in range(r)]
for l in range(r):
    sa, sb, sc = sup[l]
    for (i, x) in sa:
        for (j, y) in sb:
            xy = x * y
            for (k, z) in sc:
                key = (i, j, k)
                S[key] = S.get(key, 0) + xy * z
check("1a. every entry of sum_l a_l (x) b_l (x) c_l is even", all(v % 2 == 0 for v in S.values()))
T = {key for key, v in S.items() if (v // 2) % 2}
Tint_nonzero = sum(1 for v in S.values() if v)
print("     integer tensor T = (1/2) sum: nonzero entries", Tint_nonzero, "; T mod 2 has", len(T), "nonzero entries")

# flattenings of Tbar = T mod 2
flat = []
for ax in range(3):
    rows = [0] * r
    for key in T:
        o = [key[t] for t in range(3) if t != ax]
        rows[key[ax]] |= 1 << (o[0] * r + o[1])
    flat.append(rank(rows))
check("1b. the three flattenings of T mod 2 have rank 94 (concise; hence R_Q(T) = 94)", flat == [r, r, r], str(flat))

# ---------------------------------------------------------------- 2. block structure
a = 16
evenQ = all(L[l][i] % 2 == 0 for L in (LA, LB, LC) for l in range(r) for i in range(a, r))
oddW = all(L[l][i] in (0, 1) for L in (LA, LB, LC) for l in range(r) for i in range(a))
check("2a. columns 16..93 of LA, LB, LC are even, columns 0..15 are 0/1", evenQ and oddW)
G = {}   # G[X][i] = bitset over l of row i of the generator matrix (16 x 94)
M = {}   # M[X][l] = bitset over q (0..77) of (L[l][16+q] / 2) mod 2
for X, L in (("A", LA), ("B", LB), ("C", LC)):
    G[X] = [bits([L[l][i] for l in range(r)]) for i in range(a)]
    M[X] = [bits([(L[l][a + q] // 2) % 2 for q in range(r - a)]) for l in range(r)]
    full = [bits([L[l][i] if i < a else (L[l][i] // 2) % 2 for i in range(r)]) for l in range(r)]
    check("2b. the 94x94 matrix [L[:, :16] | L[:, 16:]/2] mod 2 is invertible (%s)" % X, rank(full) == r)


def col(X, l):
    """column l of G_X as a bitset over i < 16"""
    return bits([(G[X][i] >> l) & 1 for i in range(a)])


cols = {X: [col(X, l) for l in range(r)] for X in "ABC"}

# zero sum: sum_l alpha_l (x) beta_l (x) gamma_l = 0 over F_2, and kappa
cnt = {}
for l in range(r):
    for i in range(a):
        if not (cols["A"][l] >> i) & 1:
            continue
        for j in range(a):
            if not (cols["B"][l] >> j) & 1:
                continue
            for k in range(a):
                if (cols["C"][l] >> k) & 1:
                    cnt[(i, j, k)] = cnt.get((i, j, k), 0) + 1
check("2c. zero-sum: sum_l alpha_l (x) beta_l (x) gamma_l = 0 mod 2", all(v % 2 == 0 for v in cnt.values()))
kappa = {key for key, v in cnt.items() if (v // 2) % 2}
Wblock = {key for key in T if max(key) < a}
check("2d. W x W x W block of T mod 2 equals kappa = (count/2) mod 2", Wblock == kappa, "weight %d" % len(kappa))
# the other blocks: T^eq
Teq = set()
for l in range(r):
    A_, B_, C_ = cols["A"][l], cols["B"][l], cols["C"][l]
    ia = [i for i in range(a) if (A_ >> i) & 1]
    jb = [j for j in range(a) if (B_ >> j) & 1]
    kc = [k for k in range(a) if (C_ >> k) & 1]
    qa = [a + q for q in range(r - a) if (M["A"][l] >> q) & 1]
    qb = [a + q for q in range(r - a) if (M["B"][l] >> q) & 1]
    qc = [a + q for q in range(r - a) if (M["C"][l] >> q) & 1]
    for (I, J, K) in ((qa, jb, kc), (ia, qb, kc), (ia, jb, qc)):
        for key in itertools.product(I, J, K):
            Teq ^= {key}
check("2e. T mod 2 = kappa + T_eq (T_eq = sum_l [z_l v_l w_l + u_l z'_l w_l + u_l v_l z''_l])", (T - Wblock) == Teq)

# ---------------------------------------------------------------- 3. (G1)
check("3a. every coordinate lies in the support of all three codes",
      all(cols[X][l] for X in "ABC" for l in range(r)))
# parity checks of each code: basis of W_X^perp
def perp(rows, n):
    # returns basis of {x in F_2^n : <x, row> = 0 for all rows}
    piv = {}
    for v in rows:
        v = reduce_int(v, piv)
        if v:
            p = v.bit_length() - 1
            for q in list(piv):
                if (piv[q] >> p) & 1:
                    piv[q] ^= v
            piv[p] = v
    free = [t for t in range(n) if t not in piv]
    out = []
    for f in free:
        x = 1 << f
        for p, v in piv.items():
            if (v >> f) & 1:
                x |= 1 << p
        out.append(x)
    return out


H = {X: perp(G[X], r) for X in "ABC"}
check("3b. dim W_A = dim W_B = dim W_C = 16", all(rank(G[X]) == a and len(H[X]) == r - a for X in "ABC"))
# indecomposable: {d : d o W_X subset W_X for X = A,B,C} = F_2 * 1
eqs = []
for X in "ABC":
    for g in G[X]:
        for h in H[X]:
            eqs.append(g & h)          # sum_l d_l g_l h_l = 0
check("3c. the common stabiliser algebra {d : d o W_X in W_X} of the three codes is F_2*1",
      r - rank(eqs) == 1)
# maximality (used only as a sanity check): span{v o w : v in W_B, w in W_C} has dim 78
for X, Y, Z in (("A", "B", "C"), ("B", "A", "C"), ("C", "A", "B")):
    pr = [g & h for g in G[Y] for h in G[Z]]
    check("3d. dim span(W_%s o W_%s) = 78 = r - 16 (so W_%s = (W_%s o W_%s)^perp)" % (Y, Z, X, Y, Z), rank(pr) == r - a)

# ---------------------------------------------------------------- 4. (Span), (Distinct), (Tangent)
def xvec(l):
    A_, B_, C_ = cols["A"][l], cols["B"][l], cols["C"][l]
    x = 0
    for i in range(a):
        if (A_ >> i) & 1:
            for j in range(a):
                if (B_ >> j) & 1:
                    for k in range(a):
                        if (C_ >> k) & 1:
                            x |= 1 << ((i * a + j) * a + k)
    return x


def tens(A_, B_, C_):
    x = 0
    for i in range(a):
        if (A_ >> i) & 1:
            for j in range(a):
                if (B_ >> j) & 1:
                    for k in range(a):
                        if (C_ >> k) & 1:
                            x |= 1 << ((i * a + j) * a + k)
    return x


xs = [xvec(l) for l in range(r)]
check("4a. (Span) the 94 rank-one tensors x_l span a 93-dimensional space", rank(xs) == r - 1)
check("4b. (Distinct) the columns of each of G_A, G_B, G_C are pairwise distinct",
      all(len(set(cols[X])) == r for X in "ABC"))
span = {}
for v in xs:
    insert(v, span)
worst = 0
for l in range(r):
    tb = {}
    A_, B_, C_ = cols["A"][l], cols["B"][l], cols["C"][l]
    for i in range(a):
        insert(tens(1 << i, B_, C_), tb)
        insert(tens(A_, 1 << i, C_), tb)
        insert(tens(A_, B_, 1 << i), tb)
    both = dict(span)
    new = sum(1 for v in tb.values() if insert(v, both))
    worst = max(worst, len(tb) - new)
check("4c. (Tangent) for every l, (tangent space of the Segre cone at x_l) meets span{x_m} in F_2 x_l only", worst == 1, "max dim %d" % worst)

# ---------------------------------------------------------------- 5. (R_A), (R_B)
def rank_one_certificate(name, G1rows, G2rows):
    n1, n2 = a, a
    # columns: c1[l], c2[l]
    c1 = [bits([(G1rows[j] >> l) & 1 for j in range(n1)]) for l in range(r)]
    c2 = [bits([(G2rows[k] >> l) & 1 for k in range(n2)]) for l in range(r)]
    # syzygies: relations sum C[j,k] (row_j o row_k) = 0
    prods = {}
    syz = []
    for j in range(n1):
        for k in range(n2):
            x = G1rows[j] & G2rows[k]
            tag = 1 << (j * n2 + k)
            while x:
                p = x.bit_length() - 1
                if p in prods:
                    x ^= prods[p][0]
                    tag ^= prods[p][1]
                else:
                    prods[p] = (x, tag)
                    break
            if x == 0:
                syz.append(tag)
    mons = list(itertools.combinations_with_replacement(range(n1), 3))
    idx = {m: t for t, m in enumerate(mons)}
    quad = list(itertools.combinations_with_replacement(range(n1), 2))
    ideal = {}
    for tag in syz:
        terms = [(q // n2, q % n2) for q in range(n1 * n2) if (tag >> q) & 1]
        for qm in quad:
            x = 0
            for (j, k) in terms:
                x ^= 1 << (idx[tuple(sorted(qm + (j,)))] * n2 + k)
            insert(x, ideal)
    quot = len(mons) * n2 - len(ideal)
    evs = {}
    for l in range(r):
        x = 0
        for m, t in idx.items():
            if (c1[l] >> m[0]) & 1 and (c1[l] >> m[1]) & 1 and (c1[l] >> m[2]) & 1:
                for k in range(n2):
                    if (c2[l] >> k) & 1:
                        x |= 1 << (t * n2 + k)
        insert(x, evs)
    notin = 0
    for i in range(n1):
        for j in range(i + 1, n1):
            for k in range(n2):
                x = (1 << (idx[(i, i, j)] * n2 + k)) ^ (1 << (idx[(i, j, j)] * n2 + k))
                if reduce_int(x, ideal):
                    notin += 1
    check("5. %s: %d bilinear equations; dim S_(3,1)/I_(3,1) = %d = rank of evaluation at the 94 points (%d); "
          "all %d cubics b_i b_j (b_i + b_j) g_k lie in I" % (name, len(syz), quot, len(evs), n1 * (n1 - 1) // 2 * n2),
          quot == len(evs) == r and notin == 0)
    # exhaustive F_2 search: beta in F_2^16 \ 0 with nonzero gamma such that beta (x) gamma in span
    # beta^T C_s gamma = 0 for all syzygies C_s  <=>  gamma orthogonal to the vectors (beta^T C_s)
    table = []
    for j in range(n1):
        table.append([sum(((tag >> (j * n2 + k)) & 1) << k for k in range(n2)) for tag in syz])
    found = []
    cur = [0] * len(syz)
    for step in range(1, 1 << n1):
        j = (step & -step).bit_length() - 1
        tj = table[j]
        cur = [x ^ y for x, y in zip(cur, tj)]
        if rank(set(cur)) < n2:
            beta = step ^ (step >> 1)
            found.append((beta, n2 - rank(set(cur))))
    known = set(c1)
    ok = len(found) == r and all(b in known and d == 1 for b, d in found)
    check("5. %s: exhaustive search over all 65535 nonzero beta in F_2^16: rank-one elements occur exactly for the 94 known "
          "beta_l, each with a 1-dimensional gamma-space" % name, ok, "%d found" % len(found))


rank_one_certificate("(R_A) span{beta_l (x) gamma_l}", G["B"], G["C"])
rank_one_certificate("(R_B) span{alpha_l (x) gamma_l}", G["A"], G["C"])

# ---------------------------------------------------------------- 6. [kappa] != 0
# im(delta) = span{ e_i (x) beta_l (x) gamma_l, alpha_l (x) e_i (x) gamma_l, alpha_l (x) beta_l (x) e_i }
imd = {}
for l in range(r):
    A_, B_, C_ = cols["A"][l], cols["B"][l], cols["C"][l]
    for i in range(a):
        insert(tens(1 << i, B_, C_), imd)
        insert(tens(A_, 1 << i, C_), imd)
        insert(tens(A_, B_, 1 << i), imd)
kvec = 0
for (i, j, k) in kappa:
    kvec |= 1 << ((i * a + j) * a + k)
check("6. (G5) [kappa] != 0: rank of im(delta) = %d (so the zero-sum scheme has tangent space of dim %d), kappa not in im(delta)"
      % (len(imd), 3 * a * r - len(imd)), len(imd) == 3513 and reduce_int(kvec, imd) != 0)

# ---------------------------------------------------------------- 7. smoothness of the zero-sum scheme
# computed at the matrix-multiplication coordinates GA_mm (same codes, other basis -> isomorphic point)
Gm = {X: [int(row[::-1], 2) for row in D["G" + X + "_mm"]] for X in "ABC"}
for X in "ABC":
    check("7a. row space of G_%s (data) equals row space of G_%s (matrix coordinates)" % (X, X),
          rank(Gm[X]) == a and rank(Gm[X] + G[X]) == a)
cm = {X: [bits([(Gm[X][i] >> l) & 1 for i in range(a)]) for l in range(r)] for X in "ABC"}
n = 4


def mm_tensor():
    x = 0
    for p_, q_, s_ in itertools.product(range(n), repeat=3):
        x |= 1 << (((p_ * n + q_) * a + (q_ * n + s_)) * a + (s_ * n + p_))
    return x


def tensm(l_list):
    x = 0
    for l in l_list:
        x ^= tens(cm["A"][l], cm["B"][l], cm["C"][l])
    return x


check("7b. columns 0..46 give the matrix multiplication tensor <4,4,4> mod 2, and so do columns 47..93",
      tensm(range(47)) == mm_tensor() and tensm(range(47, 94)) == mm_tensor())
# differential dF: unknowns Delta_X[:, l] (16 x 94 each); dF(Delta) = sum_l Delta_A[:,l] b_l c_l + ...
NA = a * r


def dF(delta):
    # delta: dict (X, i, l) -> 1 ; returns bitset in 16^3
    x = 0
    for (X, i, l) in delta:
        A_, B_, C_ = cm["A"][l], cm["B"][l], cm["C"][l]
        if X == "A":
            x ^= tens(1 << i, B_, C_)
        elif X == "B":
            x ^= tens(A_, 1 << i, C_)
        else:
            x ^= tens(A_, B_, 1 << i)
    return x


# rank of dF at GA_mm
imm = {}
for X in "ABC":
    for l in range(r):
        for i in range(a):
            insert(dF({(X, i, l)}), imm)
tdim = 3 * a * r - len(imm)


def enc(delta):
    x = 0
    for (X, i, l) in delta:
        x ^= 1 << ("ABC".index(X) * NA + i * r + l)
    return x


gens = []
# GL_16^3: Delta_X = E_{st} G_X
for X in "ABC":
    for s_ in range(a):
        for t_ in range(a):
            d = {(X, s_, l) for l in range(r) if (Gm[X][t_] >> l) & 1}
            gens.append(d)
# torus of coordinate scalings with product 1: (column l of A) + (column l of B), (A) + (C)
for l in range(r):
    for Y in "BC":
        d = {("A", i, l) for i in range(a) if (cm["A"][l] >> i) & 1}
        d ^= {(Y, i, l) for i in range(a) if (cm[Y][l] >> i) & 1}
        gens.append(d)
# symmetry group of <4,4,4> acting on the first 47 columns only:
# alpha -> p alpha + alpha q, beta -> q beta + beta s, gamma -> s gamma + gamma p (char 2), p,q,s in gl_4


def mat_of(v):
    return [[(v >> (i * n + j)) & 1 for j in range(n)] for i in range(n)]


def vec_of(m_):
    return sum(m_[i][j] << (i * n + j) for i in range(n) for j in range(n))


def mul(x, y):
    return [[sum(x[i][k] & y[k][j] for k in range(n)) & 1 for j in range(n)] for i in range(n)]


def add(x, y):
    return [[x[i][j] ^ y[i][j] for j in range(n)] for i in range(n)]


zero = [[0] * n for _ in range(n)]
for which in range(3):
    for (u_, v_) in itertools.product(range(n), repeat=2):
        E = [[1 if (i, j) == (u_, v_) else 0 for j in range(n)] for i in range(n)]
        P_, Q_, R_ = [E if w == which else zero for w in range(3)]
        d = set()
        for l in range(47):
            al, be, ga = mat_of(cm["A"][l]), mat_of(cm["B"][l]), mat_of(cm["C"][l])
            na = vec_of(add(mul(P_, al), mul(al, Q_)))
            nb = vec_of(add(mul(Q_, be), mul(be, R_)))
            nc = vec_of(add(mul(R_, ga), mul(ga, P_)))
            for X, v in (("A", na), ("B", nb), ("C", nc)):
                for i in range(a):
                    if (v >> i) & 1:
                        d ^= {(X, i, l)}
        gens.append(d)
inker = all(dF(g) == 0 for g in gens)
orbit_rank = rank(enc(g) for g in gens)
check("7c. smoothness: tangent space of the zero-sum scheme has dim %d; the %d orbit directions "
      "(GL_16^3, scalings, symmetries of <4,4,4> on the first 47 columns) lie in it and span dim %d"
      % (tdim, len(gens), orbit_rank), inker and tdim == 999 and orbit_rank == 999)

# ---------------------------------------------------------------- 8. 111-algebra
nz = sorted(T)


def stabilizer_kernel(Tset, mode):
    by_k = {}
    for (i, j, k) in Tset:
        by_k.setdefault(k, []).append((i, j))
    basis = {}
    for k in range(r):
        ex, ey, ez = {}, {}, {}
        for (i, j) in by_k.get(k, []):
            for i2 in range(r):
                key = (i2, j)
                ex[key] = ex.get(key, 0) ^ (1 << (i * r + i2))
            for j2 in range(r):
                key = (i, j2)
                ey[key] = ey.get(key, 0) ^ (1 << (r * r + j * r + j2))
        for (i, j, k1) in Tset:
            key = (i, j)
            ez[key] = ez.get(key, 0) ^ (1 << (2 * r * r + k1 * r + k))
        for key in set(ex) | set(ey) | set(ez):
            if mode == "stab":
                insert(ex.get(key, 0) ^ ey.get(key, 0) ^ ez.get(key, 0), basis)
            else:
                insert(ex.get(key, 0) ^ ey.get(key, 0), basis)
                insert(ex.get(key, 0) ^ ez.get(key, 0), basis)
    return 3 * r * r - len(basis)


d111 = stabilizer_kernel(T, "111")
check("8. (G1) the 111-algebra of T mod 2 has dimension 94 = r", d111 == r, str(d111))

if True:
    s1 = stabilizer_kernel(T, "stab")
    s2 = stabilizer_kernel(Teq | set(), "stab")
    check("9. dim Lie Stab(T mod 2) = 233, dim Lie Stab(T_eq) = 234 (so T mod 2 and T_eq are not isomorphic)",
          s1 == 233 and s2 == 234, "%d, %d" % (s1, s2))

print("total time %.1fs" % (time.time() - T0))
if FAIL:
    print("FAILED:", FAIL)
    sys.exit(1)
print("ALL CHECKS PASSED")

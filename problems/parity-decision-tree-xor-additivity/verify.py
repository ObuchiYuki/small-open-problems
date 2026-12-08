#!/usr/bin/env python3
"""Verifier for: parity decision tree depth under XOR of functions on disjoint variables.

Standard library only, exact arithmetic.  Exit code 0 iff every check passes.

Part 1: D_xor(f) = D_aff(f) + 1 for every non-constant f on <= 3 variables (exact
        search over affine subspaces), and the boundary case of constant functions.
Part 2: the depth-(k + floor((k-1)/2)) tree for h(x) + h(y), h cubic: built explicitly
        and checked on every point, for random cubic h with k = 1..8.
Part 3: the counting argument: exact big-integer value of the union bound at
        k = 68, d = 18 (between 2^-18 and 2^-17), k = 68 is the least k <= 79 where
        it closes, and the asymptotic inequality for 8 <= k <= 3000.
Part 4: Theorem 6 and Corollary 8 checked by exact depth computations: every pair
        (f, g) with 2 + 2, 2 + 3 and 3 + 2 variables (up to affine terms), and a set
        of pairs with 3 + 3 variables; the D_xor boundary example.
"""
import random
import sys
from fractions import Fraction
from itertools import product
from math import comb, isqrt

FAIL = []


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


# ---------- affine subspaces of F_2^N as bitmasks of points ----------

class Space:
    def __init__(self, N):
        self.N = N
        self.P = 1 << N
        self.all = (1 << self.P) - 1
        # half[l][c] = set of points z with <l, z> = c
        self.half = []
        for l in range(self.P):
            m0 = m1 = 0
            for z in range(self.P):
                if bin(l & z).count("1") & 1:
                    m1 |= 1 << z
                else:
                    m0 |= 1 << z
            self.half.append((m0, m1))


def points(S):
    out = []
    while S:
        low = S & -S
        out.append(low.bit_length() - 1)
        S ^= low
    return out


def basis_of(S):
    pts = points(S)
    s0 = pts[0]
    basis = []
    span = {0}
    for z in pts:
        d = z ^ s0
        if d not in span:
            basis.append(d)
            span |= {x ^ d for x in span}
    return s0, basis


def is_affine_on(f, S):
    """f: int truth table over F_2^N; S nonempty affine subspace (bitmask)."""
    s0, basis = basis_of(S)
    v0 = (f >> s0) & 1
    slopes = [((f >> (s0 ^ b)) & 1) ^ v0 for b in basis]
    for c in range(1 << len(basis)):
        z = s0
        val = v0
        for i, b in enumerate(basis):
            if (c >> i) & 1:
                z ^= b
                val ^= slopes[i]
        if ((f >> z) & 1) != val:
            return False
    return True


def is_const_on(f, S):
    return (f & S) == 0 or (f & S) == S


def depth(sp, f, S, leaf, memo):
    """Least worst-case depth of a parity decision tree on the affine subspace S
    whose leaves satisfy `leaf` (affine or constant)."""
    key = S
    if key in memo:
        return memo[key]
    if leaf(f, S):
        memo[key] = 0
        return 0
    best = None
    for l in range(1, sp.P):
        m0, m1 = sp.half[l]
        S0, S1 = S & m0, S & m1
        if S0 == 0 or S1 == 0:
            continue
        if best is not None:
            # cheap bound: depth >= 1 + max(children)
            pass
        d0 = depth(sp, f, S0, leaf, memo)
        if best is not None and d0 + 1 >= best:
            continue
        d1 = depth(sp, f, S1, leaf, memo)
        d = 1 + max(d0, d1)
        if best is None or d < best:
            best = d
    memo[key] = best
    return best


def D_aff(sp, f, S=None):
    return depth(sp, f, sp.all if S is None else S, is_affine_on, {})


def D_xor(sp, f, S=None):
    return depth(sp, f, sp.all if S is None else S, is_const_on, {})


# ---------- functions ----------

def table_from_func(N, fn):
    t = 0
    for z in range(1 << N):
        if fn(z):
            t |= 1 << z
    return t


def direct_xor(n, f, m, g):
    """(f + g)(x, y) with x = low n bits, y = high m bits."""
    N = n + m
    t = 0
    for z in range(1 << N):
        x = z & ((1 << n) - 1)
        y = z >> n
        if ((f >> x) & 1) ^ ((g >> y) & 1):
            t |= 1 << z
    return t


def anf(N, f):
    a = [(f >> x) & 1 for x in range(1 << N)]
    for i in range(N):
        for x in range(1 << N):
            if (x >> i) & 1:
                a[x] ^= a[x ^ (1 << i)]
    return a


def degree(N, f):
    a = anf(N, f)
    return max((bin(x).count("1") for x in range(1 << N) if a[x]), default=-1)


def reps_mod_affine(N, maxdeg):
    """One function per coset of the affine functions, among functions of degree <= maxdeg
    (truth tables).  Representatives = sums of monomials of degree 2..maxdeg."""
    mons = [x for x in range(1 << N) if 2 <= bin(x).count("1") <= maxdeg]
    out = []
    for c in range(1 << len(mons)):
        a = [0] * (1 << N)
        for i, mo in enumerate(mons):
            if (c >> i) & 1:
                a[mo] = 1
        # Moebius back to truth table
        for i in range(N):
            for x in range(1 << N):
                if (x >> i) & 1:
                    a[x] ^= a[x ^ (1 << i)]
        out.append(sum(a[x] << x for x in range(1 << N)))
    return out


# ---------- Part 1 ----------

def part1():
    print("Part 1: D_xor = D_aff + 1 for non-constant functions")
    bad = 0
    cnt = 0
    for n in (1, 2, 3):
        sp = Space(n)
        for f in range(1 << (1 << n)):
            if f in (0, sp.all):
                if D_xor(sp, f) != 0 or D_aff(sp, f) != 0:
                    bad += 1
                continue
            cnt += 1
            if D_xor(sp, f) != D_aff(sp, f) + 1:
                bad += 1
    check(bad == 0, f"all {cnt} non-constant functions on 1, 2, 3 variables; constants have D_xor = D_aff = 0")


# ---------- Part 2: the explicit tree for h(x) + h(y) ----------

def random_cubic(k, rng):
    mons = [x for x in range(1 << k) if 1 <= bin(x).count("1") <= 3] + [0]
    a = [0] * (1 << k)
    for mo in mons:
        a[mo] = rng.randrange(2)
    for i in range(k):
        for x in range(1 << k):
            if (x >> i) & 1:
                a[x] ^= a[x ^ (1 << i)]
    return sum(a[x] << x for x in range(1 << k))


def polar_matrix(k, q):
    """Polar form B(u, v) = q(u+v) + q(u) + q(v) + q(0) as k row bitmasks (q of degree <= 2)."""
    q0 = q & 1
    rows = []
    for i in range(k):
        r = 0
        for j in range(k):
            u, v = 1 << i, 1 << j
            val = ((q >> (u ^ v)) & 1) ^ ((q >> u) & 1) ^ ((q >> v) & 1) ^ q0
            if i != j and val:
                r |= 1 << j
        rows.append(r)
    return rows


def B(rows, u, v):
    s = 0
    for i in range(len(rows)):
        if (u >> i) & 1:
            s ^= rows[i] & v
    return bin(s).count("1") & 1


def max_isotropic(k, rows):
    """Greedy maximal totally isotropic subspace (list of basis vectors)."""
    L = []
    span = {0}
    for u in range(1, 1 << k):
        if u in span:
            continue
        if all(B(rows, u, w) == 0 for w in L):
            L.append(u)
            span |= {x ^ u for x in span}
    return L, span


def annihilator_basis(k, span):
    """Linear forms a with <a, w> = 0 for all w in span, as a basis (greedy)."""
    forms = [a for a in range(1, 1 << k) if all(bin(a & w).count("1") % 2 == 0 for w in span)]
    basis, sp = [], {0}
    for a in forms:
        if a not in sp:
            basis.append(a)
            sp |= {x ^ a for x in sp}
    return basis


def part2():
    print("Part 2: the depth-(k + floor((k-1)/2)) tree for h(x) + h(y), h cubic")
    rng = random.Random(7)
    for k in range(1, 9):
        trials = 3 if k <= 6 else 1
        for _ in range(trials):
            h = random_cubic(k, rng)
            maxdepth = 0
            ok = True
            for b in range(1 << k):
                # on the branch x + y = b the function is q_b(x) = h(x) + h(x + b)
                qb = 0
                for x in range(1 << k):
                    if ((h >> x) & 1) ^ ((h >> (x ^ b)) & 1):
                        qb |= 1 << x
                if degree(k, qb) > 2:
                    ok = False
                    break
                rows = polar_matrix(k, qb)
                if b and any(B(rows, b, w) for w in range(1 << k)):
                    ok = False  # b must lie in the radical
                    break
                L, span = max_isotropic(k, rows)
                xi = annihilator_basis(k, span)
                r = len(xi)
                if b and 2 * r > k - 1:
                    ok = False
                    break
                # verify the tree: every leaf {x : <xi_s, x> = c_s} is a coset of span,
                # and q_b must be affine on it (as a function of x; y = x + b)
                for c in range(1 << r):
                    S = 0
                    for x in range(1 << k):
                        if all((bin(xi[s] & x).count("1") & 1) == ((c >> s) & 1) for s in range(r)):
                            S |= 1 << x
                    if S and not is_affine_on(qb, S):
                        ok = False
                        break
                if not ok:
                    break
                maxdepth = max(maxdepth, k + r)
            bound = k + (k - 1) // 2
            check(ok and maxdepth <= bound,
                  f"k={k}: explicit tree for h(x)+h(y) verified on all branches, depth {maxdepth} <= {bound}")


# ---------- Part 3: counting ----------

def gauss_binom(k, d):
    num = 1
    den = 1
    for j in range(d):
        num *= (1 << (k - j)) - 1
        den *= (1 << (d - j)) - 1
    assert num % den == 0
    return num // den


def n_aff(k, d):
    return (1 << (k - d)) * gauss_binom(k, d)


def part3():
    print("Part 3: the counting argument")
    k, d = 68, 18
    e = comb(d, 2) + comb(d, 3)
    check(e == 969 == comb(d + 1, 3), "C(18,2) + C(18,3) = 969 = C(19,3)")
    N = n_aff(k, d)
    check(N * (1 << 17) < (1 << e) < N * (1 << 18),
          "2^-18 < N_aff(68, 18) * 2^-969 < 2^-17 (exact integers)")
    # least k at which the argument closes: some d with N_aff(k,d) < 2^C(d+1,3)
    # and k + floor((k-1)/2) < 2(k - d + 1)
    closing = []
    for kk in range(1, 80):
        for dd in range(0, kk + 1):
            if n_aff(kk, dd) < (1 << comb(dd + 1, 3)) and kk + (kk - 1) // 2 < 2 * (kk - dd + 1):
                closing.append(kk)
                break
    check(closing and closing[0] == 68, f"least k <= 79 where the union bound gives a saving: {closing[0] if closing else None}")
    check(closing == [68] + list(range(72, 80)), f"k values in [1, 79] where it closes: 68 and 72..79")
    # asymptotic form: d = ceil(sqrt(6k)) gives N_aff(k, d) < 2^C(d+1,3) for all k >= 8
    bad = 0
    for kk in range(8, 3001):
        dd = isqrt(6 * kk)
        if dd * dd < 6 * kk:
            dd += 1
        if not (n_aff(kk, dd) < (1 << comb(dd + 1, 3))):
            bad += 1
    check(bad == 0, "N_aff(k, ceil(sqrt(6k))) < 2^C(d+1,3) for every 8 <= k <= 3000")


# ---------- Part 4: Theorem 6 and Corollary 8 ----------

def ar_on(sp, f, S):
    """ar(f|_S) = dim S - dim{u in direction(S) : D_u f is constant on S}."""
    s0, basis = basis_of(S)
    dirs = [0]
    for b in basis:
        dirs += [x ^ b for x in dirs]
    pts = points(S)
    good = 0
    for u in dirs:
        vals = {((f >> z) & 1) ^ ((f >> (z ^ u)) & 1) for z in pts}
        if len(vals) == 1:
            good += 1
    return len(basis) - (good.bit_length() - 1)


def all_affine_subspaces(sp):
    seen = set()
    frontier = [sp.all]
    seen.add(sp.all)
    while frontier:
        nxt = []
        for S in frontier:
            for l in range(1, sp.P):
                for m in sp.half[l]:
                    T = S & m
                    if T and T != S and T not in seen:
                        seen.add(T)
                        nxt.append(T)
        frontier = nxt
    return seen


def gamma(sp, f, subs):
    memo = {}
    best = None
    N = sp.N
    for S in subs:
        dim = len(basis_of(S)[1])
        val = (N - dim) + ar_on(sp, f, S) - depth(sp, f, S, is_affine_on, memo)
        if best is None or val < best:
            best = val
    return best


def part4():
    print("Part 4: Theorem 6 and Corollary 8 by exact computation")
    info = {}
    for n in (2, 3):
        sp = Space(n)
        subs = all_affine_subspaces(sp)
        reps = reps_mod_affine(n, n)
        info[n] = []
        for f in reps:
            info[n].append((f, D_aff(sp, f), gamma(sp, f, subs), degree(n, f)))
    # Gamma = D_aff exactly when deg <= 2, Gamma >= 1 when not affine
    okg = all(gm == da for (f, da, gm, dg) in info[2] + info[3] if dg <= 2) and \
        all(gm >= 1 for (f, da, gm, dg) in info[2] + info[3] if dg >= 2)
    check(okg, "Gamma(g) = D_aff(g) for deg g <= 2, and Gamma(g) >= 1 for non-affine g (2 and 3 variables)")
    pairs = 0
    viol = 0
    e4 = 0
    tight = 0
    for (n, m) in ((2, 2), (2, 3), (3, 2)):
        sp = Space(n + m)
        for (f, df, gf, degf) in info[n]:
            for (g, dg, gg, degg) in info[m]:
                h = direct_xor(n, f, m, g)
                d = D_aff(sp, h)
                lo = max(df + gg, dg + gf)
                pairs += 1
                if not (lo <= d <= df + dg):
                    viol += 1
                if lo == d:
                    tight += 1
                if min(degf, degg) <= 2:
                    e4 += 1
                    if d != df + dg:
                        viol += 1
    check(viol == 0, f"{pairs} pairs (2+2, 2+3, 3+2 variables, all cosets of affine functions): "
                     f"max(D(f)+Gamma(g), D(g)+Gamma(f)) <= D_aff(f+g) <= D(f)+D(g); "
                     f"exact additivity in all {e4} pairs with a side of degree <= 2; lower bound tight in {tight}")
    # 3 + 3: a cubic f against every quadratic class g, and cubic x cubic
    sp = Space(6)
    cub = [t for t in info[3] if t[3] == 3]
    quad = [t for t in info[3] if t[3] <= 2]
    viol = 0
    cnt = 0
    for (f, df, gf, degf) in cub[:2]:
        for (g, dg, gg, degg) in quad[:4] + cub[:1]:
            h = direct_xor(3, f, 3, g)
            d = D_aff(sp, h)
            cnt += 1
            if not (max(df + gg, dg + gf) <= d <= df + dg):
                viol += 1
            if degg <= 2 and d != df + dg:
                viol += 1
    check(viol == 0, f"{cnt} pairs with 3 + 3 variables (cubic f against quadratic and cubic g): Theorem 6 holds, "
                     f"additive when g is quadratic")
    # D_xor boundary: g = 0, f = x1
    sp = Space(2)
    f = table_from_func(1, lambda z: z & 1)
    h = direct_xor(1, f, 1, 0)
    dx = D_xor(sp, h)
    check(dx == 1 == D_xor(Space(1), f) + 0, "g = 0, f = x1: D_xor(f+g) = 1 = D_xor(f) + D_xor(g), so the -1 needs both non-constant")
    # D_xor version of Corollary 8 with both non-constant, 2 + 2 (all functions)
    sp4 = Space(4)
    sp2 = Space(2)
    bad = 0
    tot = 0
    for f in range(16):
        for g in range(16):
            if f in (0, 15) or g in (0, 15):
                continue
            h = direct_xor(2, f, 2, g)
            tot += 1
            if D_xor(sp4, h) != D_xor(sp2, f) + D_xor(sp2, g) - 1:
                bad += 1
    check(bad == 0, f"D_xor(f+g) = D_xor(f) + D_xor(g) - 1 for all {tot} pairs of non-constant functions on 2 + 2 variables")


def main():
    part1()
    part2()
    part3()
    part4()
    print()
    if FAIL:
        print(f"{len(FAIL)} check(s) FAILED")
        sys.exit(1)
    print("all checks passed")


if __name__ == "__main__":
    main()

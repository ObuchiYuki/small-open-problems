#!/usr/bin/env python3
"""Verifier for: correlation with quadratic polynomials vs multiplicative complexity,
    corr_2(f) >= (3/4)^(a - a_top) >= (3/4)^(MC(f) - 1)   (f not affine),
    corr_2(f) >= (3/4)^MC(f)                                (all f).

Standard library only, exact integer arithmetic.  Exit code 0 iff every check passes.

Part 1: exact corr_2 of the equality examples (all quadratic polynomials enumerated).
Part 2: the proof run as an algorithm on random circuits over the full B_2 basis
        (all 16 two-input gates, same-wire gates, fan-out, dead gates).  For every
        circuit it performs the walk of Lemma (*) over all non-affine gates and the
        walk of the refinement over the non-top gates, checks every step by truth
        table, and checks corr_2(f) >= |D| / 2^n >= (3/4)^(number of walked gates).
Part 3: power check: the base 3/4 cannot be raised (the examples break it).
"""
import random
import sys
from fractions import Fraction

FAIL = []


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


# ---------- truth tables: an int whose bit x is the value at the point x ----------

def var_table(n, i):
    t = 0
    for x in range(1 << n):
        if (x >> i) & 1:
            t |= 1 << x
    return t


def full(n):
    return (1 << (1 << n)) - 1


def linear_tables(n):
    """Truth tables of all 2^n linear forms <a, x>."""
    vs = [var_table(n, i) for i in range(n)]
    out = []
    for a in range(1 << n):
        t = 0
        for i in range(n):
            if (a >> i) & 1:
                t ^= vs[i]
        out.append(t)
    return out


def corr2(n, f):
    """Exact corr_2(f) = max over deg<=2 q of |E (-1)^(f+q)|, as a Fraction.
    Enumerates all quadratic parts by Gray code and all linear forms; the constant
    term only flips the sign."""
    vs = [var_table(n, i) for i in range(n)]
    mons = [vs[i] & vs[j] for i in range(n) for j in range(i + 1, n)]
    lin = linear_tables(n)
    N = 1 << n
    best = 0
    q = 0
    K = len(mons)
    for step in range(1 << K):
        if step:
            q ^= mons[(step & -step).bit_length() - 1]
        h = f ^ q
        for L in lin:
            w = (h ^ L).bit_count()
            v = abs(N - 2 * w)
            if v > best:
                best = v
                if best == N:
                    return Fraction(1)
    return Fraction(best, N)


def anf_degree(n, f):
    a = [(f >> x) & 1 for x in range(1 << n)]
    for i in range(n):
        for x in range(1 << n):
            if (x >> i) & 1:
                a[x] ^= a[x ^ (1 << i)]
    return max((bin(x).count("1") for x in range(1 << n) if a[x]), default=-1)


# ---------- circuits ----------
# wires 0..n-1 are inputs; gate k is wire n+k with (u, v, g), g a 4-bit truth table:
# value = (g >> (2*bu + bv)) & 1.  Output = (wire, negate).

def gate_eval(g, U, V, F):
    r = 0
    for bu in (0, 1):
        for bv in (0, 1):
            if (g >> (2 * bu + bv)) & 1:
                r |= (U if bu else F ^ U) & (V if bv else F ^ V)
    return r


def is_and_type(g, u, v):
    if u == v:            # same-wire gate: a function of one wire, hence affine
        return False
    return bin(g).count("1") % 2 == 1   # c_11 = parity of the truth table


def gate_coeffs(g):
    """g(u,v) = c11 uv + c10 u + c01 v + c00 over F_2."""
    g00, g01, g10, g11 = (g >> 0) & 1, (g >> 1) & 1, (g >> 2) & 1, (g >> 3) & 1
    c00 = g00
    c10 = g00 ^ g10
    c01 = g00 ^ g01
    c11 = g00 ^ g01 ^ g10 ^ g11
    return c11, c10, c01, c00


def evaluate(n, gates):
    F = full(n)
    vals = [var_table(n, i) for i in range(n)]
    for (u, v, g) in gates:
        vals.append(gate_eval(g, vals[u], vals[v], F))
    return vals


def nonaffine_gates(n, gates):
    return [k for k, (u, v, g) in enumerate(gates) if is_and_type(g, u, v)]


def top_gates(n, gates):
    """Non-affine gates with no directed path to a different non-affine gate."""
    m = len(gates)
    na = set(nonaffine_gates(n, gates))
    reach_na = [False] * m   # gate k reaches some non-affine gate strictly downstream
    children = [[] for _ in range(m)]
    for k, (u, v, g) in enumerate(gates):
        for w in {u, v}:
            if w >= n:
                children[w - n].append(k)
    for k in reversed(range(m)):
        reach_na[k] = any((c in na) or reach_na[c] for c in children[k])
    return {k for k in na if not reach_na[k]}


def walk(n, gates, out, walked, lin_tab):
    """Run the proof.  `walked` = set of non-affine gates to remove cells for; every
    other non-affine gate must have affine inputs on D and is kept as a quadratic.
    Returns |D| and the representative (truth table) of the output on D, after
    checking every step.  Representatives are full truth tables of polynomials of
    degree <= 2 that agree with the wire on the current D."""
    F = full(n)
    vals = evaluate(n, gates)
    D = F
    rep = [var_table(n, i) for i in range(n)]
    repdeg = [1] * n
    for k, (u, v, g) in enumerate(gates):
        U, V = rep[u], rep[v]
        c11, c10, c01, c00 = gate_coeffs(g)
        if not is_and_type(g, u, v):
            if u == v:
                # g(u,u) is affine in u
                r = gate_eval(g, U, U, F)
                d = repdeg[u] if r not in (0, F) else 0
            else:
                r = (F if c00 else 0) ^ (U if c10 else 0) ^ (V if c01 else 0)
                d = max(repdeg[u] if c10 else 0, repdeg[v] if c01 else 0)
            rep.append(r)
            repdeg.append(d)
        else:
            if repdeg[u] > 1 or repdeg[v] > 1:
                return None, "input of a non-affine gate is not affine on D"
            # g = (u + al)(v + be) + ga with al = c01, be = c10, ga = c00 + c10 c01
            al, be = c01, c10
            ga = c00 ^ (c10 & c01)
            Up = U ^ (F if al else 0)
            Vp = V ^ (F if be else 0)
            if k in walked:
                cells = {}
                for p in (0, 1):
                    for q in (0, 1):
                        cell = (Up if p else F ^ Up) & (Vp if q else F ^ Vp) & D
                        cells[(p, q)] = cell
                (p, q) = min(cells, key=lambda c: cells[c].bit_count())
                Dn = D & ~cells[(p, q)] & F
                if 4 * Dn.bit_count() < 3 * D.bit_count():
                    return None, "step lost more than a quarter"
                # affine function agreeing with Up*Vp off the removed cell
                if (p, q) == (1, 1):
                    prod = 0
                elif (p, q) == (1, 0):
                    prod = Up
                elif (p, q) == (0, 1):
                    prod = Vp
                else:
                    prod = Up ^ Vp ^ F
                r = prod ^ (F if ga else 0)
                D = Dn
                rep.append(r)
                repdeg.append(1)
            else:
                r = (Up & Vp) ^ (F if ga else 0)
                rep.append(r)
                repdeg.append(2)
        # check the representative on D
        if (rep[-1] ^ vals[n + k]) & D:
            return None, "representative disagrees with the wire on D"
    w, neg = out
    f = vals[w] ^ (F if neg else 0)
    r = rep[w] ^ (F if neg else 0)
    if (f ^ r) & D:
        return None, "output representative disagrees on D"
    if anf_degree(n, r) > 2:
        return None, "output representative has degree > 2"
    return (D.bit_count(), r), None


def random_circuit(n, ngates, rng):
    gates = []
    for k in range(ngates):
        W = n + k
        u = rng.randrange(W)
        v = u if rng.random() < 0.05 else rng.randrange(W)
        g = rng.randrange(16)
        gates.append((u, v, g))
    out = (rng.randrange(n + ngates), rng.randrange(2))
    return gates, out


def part1():
    print("Part 1: exact corr_2 of the equality examples")
    # x1x2x3 on 3 and on 6 variables: corr_2 = 3/4; MC = 2 (degree 3 forces >= 2)
    for n in (3, 6):
        v = [var_table(n, i) for i in range(n)]
        f = v[0] & v[1] & v[2]
        c = corr2(n, f)
        check(c == Fraction(3, 4), f"n={n}: corr_2(x1x2x3) = {c} = (3/4)^(MC-1), MC = 2")
    n = 6
    v = [var_table(n, i) for i in range(n)]
    f = ((v[0] & v[1]) ^ v[2]) & ((v[3] & v[4]) ^ v[5])
    check(anf_degree(n, f) == 4, "(x1x2+x3)(x4x5+x6) has degree 4, so MC >= 3; three ANDs compute it, so MC = 3")
    c = corr2(n, f)
    check(c == Fraction(9, 16), f"corr_2((x1x2+x3)(x4x5+x6)) = {c} = (3/4)^(MC-1)")
    h = f ^ (v[2] & v[5])
    best = max(abs(64 - 2 * (h ^ L).bit_count()) for L in linear_tables(n))
    check(Fraction(best, 64) == Fraction(9, 16), "the value 9/16 is attained by q = x3x6 (plus an affine function)")
    n = 5
    v = [var_table(n, i) for i in range(n)]
    f = (v[0] & v[1] & v[2]) ^ (v[3] & v[4])
    c = corr2(n, f)
    check(c == Fraction(3, 4), f"corr_2(x1x2x3 + x4x5) = {c}; circuit with a = 3, a_top = 2 gives equality (3/4)^(3-2)")
    n = 4
    v = [var_table(n, i) for i in range(n)]
    f = (v[0] & v[1]) ^ (v[2] & v[3])
    c = corr2(n, f)
    check(c == Fraction(1), f"corr_2(x1x2 + x3x4) = {c}; circuit with a = 2, a_top = 2 gives equality (3/4)^0")
    return


def explicit_circuits():
    """The four equality circuits, checked through the same walk code."""
    print("Part 1b: the equality circuits, a and a_top computed from the DAG")
    items = []
    # x1x2x3: g0 = x0 x1, g1 = g0 x2
    items.append(("x1x2x3", 3, [(0, 1, 8), (3, 2, 8)], (4, 0), Fraction(3, 4)))
    # (x1x2+x3)(x4x5+x6): g0 = x0x1, g1 = g0 xor x2, g2 = x3x4, g3 = g2 xor x5, g4 = g1 g3
    items.append(("(x1x2+x3)(x4x5+x6)", 6, [(0, 1, 8), (6, 2, 6), (3, 4, 8), (8, 5, 6), (7, 9, 8)],
                  (10, 0), Fraction(9, 16)))
    # x1x2x3 + x4x5: g0 = x0x1, g1 = g0 x2, g2 = x3x4, g3 = g1 xor g2
    items.append(("x1x2x3+x4x5", 5, [(0, 1, 8), (5, 2, 8), (3, 4, 8), (6, 7, 6)], (8, 0), Fraction(3, 4)))
    # x1x2 + x3x4
    items.append(("x1x2+x3x4", 4, [(0, 1, 8), (2, 3, 8), (4, 5, 6)], (6, 0), Fraction(1)))
    for name, n, gates, out, expect in items:
        na = nonaffine_gates(n, gates)
        top = top_gates(n, gates)
        a, at = len(na), len(top)
        lin = linear_tables(n)
        res, err = walk(n, gates, out, set(na) - top, lin)
        vals = evaluate(n, gates)
        f = vals[out[0]]
        c = corr2(n, f)
        bound = Fraction(3, 4) ** (a - at)
        ok = err is None and c == expect and c == bound and Fraction(res[0], 1 << n) <= c
        check(ok, f"{name}: a = {a}, a_top = {at}, corr_2 = {c} = (3/4)^(a - a_top)")


def part2():
    print("Part 2: the proof as an algorithm on random B_2 circuits")
    rng = random.Random(20261208)
    plan = [(3, 300, 6), (4, 300, 8), (5, 200, 9), (6, 150, 10)]
    total = 0
    viol = 0
    eq = 0
    for n, count, maxg in plan:
        lin = linear_tables(n)
        cache = {}
        for _ in range(count):
            ng = rng.randrange(1, maxg + 1)
            gates, out = random_circuit(n, ng, rng)
            na = nonaffine_gates(n, gates)
            top = top_gates(n, gates)
            a, at = len(na), len(top)
            if a >= 1 and at < 1:
                viol += 1
                print("FAIL a >= 1 but a_top = 0")
            # Lemma (*): walk over all non-affine gates; representative must be affine
            r1, e1 = walk(n, gates, out, set(na), lin)
            if e1 is not None or anf_degree(n, r1[1]) > 1 or 4 ** a * r1[0] < 3 ** a * (1 << n):
                viol += 1
                print("FAIL Lemma (*)", n, gates, out, e1)
                continue
            # refinement: walk over the non-top gates only
            r2, e2 = walk(n, gates, out, set(na) - top, lin)
            b = a - at
            if e2 is not None or 4 ** b * r2[0] < 3 ** b * (1 << n):
                viol += 1
                print("FAIL refinement walk", n, gates, out, e2)
                continue
            F = full(n)
            vals = evaluate(n, gates)
            f = vals[out[0]] ^ (F if out[1] else 0)
            if f not in cache:
                cache[f] = corr2(n, f)
            c = cache[f]
            if c < Fraction(r2[0], 1 << n) or c < Fraction(3, 4) ** b:
                viol += 1
                print("FAIL corr_2 bound", n, gates, out)
            if c == Fraction(3, 4) ** b:
                eq += 1
            total += 1
    check(viol == 0, f"{total} random circuits (n = 3..6): every step of both walks verified, "
                     f"corr_2(f) >= |D|/2^n >= (3/4)^(a - a_top); equality in {eq} circuits")


def part3():
    print("Part 3: the base 3/4 is best possible for the refined bound")
    # x1x2x3: MC = 2, corr = 3/4; (3/4 + eps)^(2-1) > 3/4 for any eps > 0.
    c = Fraction(3, 4)
    beta = Fraction(3, 4) + Fraction(1, 10 ** 6)
    check(c < beta ** 1, "corr_2(x1x2x3) = 3/4 < beta^(MC-1) for beta = 3/4 + 10^-6")
    check(Fraction(9, 16) < beta ** 2, "corr_2((x1x2+x3)(x4x5+x6)) = 9/16 < beta^(MC-1)")


def main():
    part1()
    explicit_circuits()
    part2()
    part3()
    print()
    if FAIL:
        print(f"{len(FAIL)} check(s) FAILED")
        sys.exit(1)
    print("all checks passed")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Verifier for: a 4-variable function (and a family) whose AND-minimal
circuits are not size-minimal.

Model P: single-output circuits of fan-in-2 gates over F_2, unlimited fan-out,
correct on all inputs.  AND-type gates (a+alpha)(b+beta)+gamma (8 kinds) and
XOR-type gates a+b+gamma (2 kinds) cost 1 each; negations and constants are
free.  c = number of AND-type gates, x = number of XOR-type gates.

Standard library only.  Exit code 0 iff every check passes.

Part 1  f_D = abd + ac + b + c: the two circuits (AND 2 / XOR 3 and AND 3 / XOR 1),
        degree 3 (so MC = 2), and an exhaustive search over all circuits with
        at most 4 gates: no circuit of size <= 3, and no circuit with
        <= 2 AND-type and <= 2 XOR-type gates.  Hence s(f_D) = 4,
        X(f_D, 2) = 3 and S_and(f_D) = 5 > 4 = s(f_D).
Part 2  Exhaustive: no function of 3 variables, and no function of 4 variables
        with s <= 3, has S_and > s.
Part 3  The family f_p = sum_j z_j (e_j + e_{j+1}) (indices mod p), p = 3..9:
        rank 2(p-1) of the alternating form, and the two circuits
        (AND p-1 / XOR 3p-4 and AND p / XOR 2p-1) on every input.
The lower bound X(f_p, p-1) >= 3p-4 is proved in the text, not here.
"""
import sys
from itertools import product

FAIL = []


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


def var_tt(i, n):
    return sum(1 << z for z in range(1 << n) if (z >> i) & 1)


def anf(tt, n):
    a = [(tt >> z) & 1 for z in range(1 << n)]
    for i in range(n):
        for z in range(1 << n):
            if (z >> i) & 1:
                a[z] ^= a[z ^ (1 << i)]
    return a


def degree(tt, n):
    a = anf(tt, n)
    return max((bin(z).count("1") for z in range(1 << n) if a[z]), default=-1)


def quad_rank(tt, n):
    """Rank of the alternating form of a function of degree <= 2."""
    a = anf(tt, n)
    rows = []
    for i in range(n):
        r = 0
        for j in range(n):
            if i != j and a[(1 << i) | (1 << j)]:
                r |= 1 << j
        rows.append(r)
    rank, rows = 0, rows[:]
    for bit in range(n):
        piv = next((k for k in range(len(rows)) if (rows[k] >> bit) & 1), None)
        if piv is None:
            continue
        p = rows.pop(piv)
        rows = [r ^ p if (r >> bit) & 1 else r for r in rows]
        rank += 1
    return rank


# ------------------------------------------------------------ enumeration
def enumerate_circuits(n, max_gates, target=None, target_limits=None):
    """All circuits (model P) with at most max_gates gates on n inputs.
    Node values are normalised up to complement (negations are free).
    Returns best[f] = (min size, set of AND-type counts among min-size circuits)
    for every normalised f reachable with at most max_gates - 1 gates, and,
    if target is given, whether target is computed by a circuit with exactly
    max_gates gates within target_limits = (max AND-type, max XOR-type).
    (Smaller circuits for target show up in best.)"""
    ONE = (1 << (1 << n)) - 1
    norm = lambda f: f ^ ONE if f & 1 else f
    inputs = tuple(var_tt(i, n) for i in range(n))
    best = {0: (0, {0})}
    for x in inputs:
        best[x] = (0, {0})
    level = {(frozenset(), 0, 0)}
    hit = False
    for size in range(1, max_gates + 1):
        nxt = set()
        last = size == max_gates
        for gates, c, x in level:
            nodes = inputs + tuple(gates)
            have = set(nodes)
            for i in range(len(nodes)):
                u = nodes[i]
                for j in range(i + 1, len(nodes)):
                    v = nodes[j]
                    outs = [(norm(u & v), 1), (norm(u & (v ^ ONE)), 1),
                            (norm((u ^ ONE) & v), 1), (norm((u ^ ONE) & (v ^ ONE)), 1),
                            (norm(u ^ v), 0)]
                    for g, isand in outs:
                        if g == 0 or g in have:
                            continue
                        c2, x2 = c + isand, x + (1 - isand)
                        if last:
                            if target is not None and g == target and \
                                    c2 <= target_limits[0] and x2 <= target_limits[1]:
                                hit = True
                            continue
                        b = best.get(g)
                        if b is None or b[0] > size:
                            best[g] = (size, {c2})
                        elif b[0] == size:
                            b[1].add(c2)
                        nxt.add((gates | {g}, c2, x2))
        level = nxt
    return best, hit


# ------------------------------------------------------------ Part 1
print("== Part 1: f_D = abd + ac + b + c ==")
n = 4
a, b, c, d = (var_tt(i, n) for i in range(4))
ONE = (1 << 16) - 1
fD = (a & b & d) ^ (a & c) ^ b ^ c
G1 = b & d
N = c ^ G1
G2 = a & N
circ1 = (G2 ^ b) ^ c                                   # AND 2, XOR 3
circ2 = ((a ^ ONE) & c) ^ (b & ((a & d) ^ ONE))        # AND-type 3, XOR 1
check(circ1 == fD, "circuit with 2 AND-type and 3 XOR-type gates computes f_D")
check(circ2 == fD, "circuit with 3 AND-type and 1 XOR-type gate computes f_D")
check(degree(fD, n) == 3, "deg f_D = 3, so MC(f_D) >= 2; with the first circuit MC(f_D) = 2")
best4, hit = enumerate_circuits(4, 4, target=fD, target_limits=(2, 2))
check(fD not in best4, "no circuit with at most 3 gates computes f_D: s(f_D) = 4")
check(not hit, "no circuit with <= 2 AND-type and <= 2 XOR-type gates computes f_D: X(f_D, 2) = 3")
print("     so S_and(f_D) = 2 + 3 = 5 > 4 = s(f_D)")


# ------------------------------------------------------------ Part 2
def mc_lower(f, n):
    dg = degree(f, n)
    if dg <= 1:
        return 0
    if dg == 2:
        return quad_rank(f, n) // 2
    return dg - 1


print("== Part 2: small functions ==")
best3, _ = enumerate_circuits(3, 6)
ONE3 = (1 << 8) - 1
allnorm3 = [f for f in range(1 << 8) if not f & 1]
check(all(f in best3 for f in allnorm3), "every function of 3 variables has a circuit with <= 5 gates")
bad3 = [f for f in allnorm3 if mc_lower(f, 3) not in best3[f][1]]
check(not bad3, "every function of 3 variables has a size-minimal circuit with MC(f) AND-type gates "
      "(MC certified: lower bound by degree or rank, attained by that circuit)")
small4 = [f for f, (s, _) in best4.items() if s <= 3]
bad4 = [f for f in small4 if mc_lower(f, 4) not in best4[f][1]]
check(not bad4, "every function of 4 variables with s <= 3 (%d classes up to complement) has a size-minimal "
      "circuit with MC(f) AND-type gates" % len(small4))


# ------------------------------------------------------------ Part 3
print("== Part 3: the family f_p ==")
for p in range(3, 10):
    n = 2 * p
    z = [var_tt(i, n) for i in range(p)]
    e = [var_tt(p + i, n) for i in range(p)]
    f = 0
    for j in range(p):
        f ^= z[j] & (e[j] ^ e[(j + 1) % p])
    # AND-minimal circuit: f = sum_{j<p-1} (z_j + z_{p-1})(e_j + e_{j+1})
    andc = xorc = 0
    acc = None
    for j in range(p - 1):
        u = z[j] ^ z[p - 1]; xorc += 1
        v = e[j] ^ e[j + 1]; xorc += 1
        g = u & v; andc += 1
        if acc is None:
            acc = g
        else:
            acc ^= g; xorc += 1
    ok1 = acc == f and andc == p - 1 and xorc == 3 * p - 4
    # the defining formula: p AND, 2p - 1 XOR
    andc2 = xorc2 = 0
    acc2 = None
    for j in range(p):
        v = e[j] ^ e[(j + 1) % p]; xorc2 += 1
        g = z[j] & v; andc2 += 1
        if acc2 is None:
            acc2 = g
        else:
            acc2 ^= g; xorc2 += 1
    ok2 = acc2 == f and andc2 == p and xorc2 == 2 * p - 1
    rk = quad_rank(f, n) if n <= 12 else None
    ok3 = rk is None or rk == 2 * (p - 1)
    check(ok1 and ok2 and ok3 and degree(f, n) == 2 if n <= 12 else ok1 and ok2,
          "p = %d: circuits (AND %d, XOR %d) and (AND %d, XOR %d) compute f_p%s; sizes %d vs %d"
          % (p, p - 1, 3 * p - 4, p, 2 * p - 1,
             "" if rk is None else ", rank %d" % rk, 4 * p - 5, 3 * p - 1))

print()
if FAIL:
    print("FAILED: %d check(s)" % len(FAIL))
    sys.exit(1)
print("ALL CHECKS PASSED")

#!/usr/bin/env python3
"""Verifier for the exposure trade-off for circuits whose single-point responses form a
rectangle-free matrix:
    for all p in [0,1]:  s + m >= s_2 + m >= p * sum_{A_ij = 1} (1 - p)^{d_ij},
    hence (s + m)(1 + dbar) > |A| / e,
and the per-mask form  s_2 >= sum_i max(|row_i(A_T)| - 1, 0)  for every T.

Standard library only, exact rational arithmetic.  Exit code 0 iff every check passes.

The script evaluates circuits only on the n + 1 points 0, e_1, ..., e_n (that is all the
statement depends on), computes S_v, D_v, the exposures d_ij exactly (minimal unions along
live paths, by a Pareto search), A_T for every mask T, and checks the inequalities on:
  - the naive OR circuits for the projective planes PG(2,2) and PG(2,3) (equality at p = 1);
  - random circuits over all 1- and 2-input gates (XOR-heavy, so that cancellation occurs),
    with outputs chosen greedily so that the response matrix is rectangle-free;
  - a power check: with the rectangle-free hypothesis dropped (J_n - I_n), both forms fail.
It also checks the incidence facts used in Corollary 1 for q = 2, 3, 5, 7.
"""
import random
import sys
from fractions import Fraction

FAIL = []
E_LOW = Fraction(271828, 100000)   # e > 2.71828


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


# A circuit: n inputs (nodes 0..n-1), then gates.  Gate = ("1", u, t) with t in
# {"id","not","c0","c1"}, or ("2", u, w, g) with g a 4-bit table, value (g >> (2a+b)) & 1.
# Outputs: list of node indices.  Points: index 0 = the zero vector, index j+1 = e_j.

def evaluate(n, gates):
    P = n + 1
    vals = []
    for i in range(n):
        vals.append([1 if pt == i + 1 else 0 for pt in range(P)])
    for gt in gates:
        if gt[0] == "1":
            _, u, t = gt
            a = vals[u]
            if t == "id":
                vals.append(list(a))
            elif t == "not":
                vals.append([1 - x for x in a])
            elif t == "c0":
                vals.append([0] * P)
            else:
                vals.append([1] * P)
        else:
            _, u, w, g = gt
            vals.append([(g >> (2 * vals[u][k] + vals[w][k])) & 1 for k in range(P)])
    return vals


def supports(n, vals):
    S = []
    for v in vals:
        m = 0
        for j in range(n):
            if v[j + 1] != v[0]:
                m |= 1 << j
        S.append(m)
    return S


def analyse(n, gates, outs):
    vals = evaluate(n, gates)
    S = supports(n, vals)
    Dm = [0] * len(vals)
    parents = [[] for _ in range(len(vals))]
    two = [False] * len(vals)
    for k, gt in enumerate(gates):
        v = n + k
        if gt[0] == "1":
            parents[v] = [gt[1]]
        else:
            u, w = gt[1], gt[2]
            parents[v] = [u, w]
            two[v] = True
            Dm[v] = (S[u] | S[w]) & ~S[v]
    s = len(gates)
    s2 = sum(1 for gt in gates if gt[0] == "2")
    A = [S[o] for o in outs]
    return vals, S, Dm, parents, two, s, s2, A


def rectangle_free(rows):
    for i in range(len(rows)):
        for k in range(i + 1, len(rows)):
            if bin(rows[i] & rows[k]).count("1") >= 2:
                return False
    return True


def minimal_masks(masks):
    ms = sorted(set(masks), key=lambda x: bin(x).count("1"))
    keep = []
    for m in ms:
        if not any((k & m) == k for k in keep):
            keep.append(m)
    return keep


def exposures(n, S, Dm, parents, two, outs):
    """d[i][j] = min |union of D_v over 2-input gates v| over live paths x_j -> o_i."""
    N = len(S)
    d = {}
    for j in range(n):
        bit = 1 << j
        front = [None] * N
        front[j] = [0]
        for v in range(n, N):
            if not (S[v] & bit):
                continue
            cand = []
            for p in parents[v]:
                if front[p] is not None:
                    for m in front[p]:
                        cand.append(m | Dm[v] if two[v] else m)
            if cand:
                front[v] = minimal_masks(cand)
        for i, o in enumerate(outs):
            if S[o] & bit:
                if front[o] is None:
                    return None   # a live path must exist
                d[(i, j)] = min(bin(m).count("1") for m in front[o])
    return d


def A_T(n, S, Dm, parents, two, outs, T):
    N = len(S)
    rows = []
    for o in outs:
        rows.append(0)
    for j in range(n):
        bit = 1 << j
        if not (T & bit):
            continue
        reach = [False] * N
        reach[j] = True
        for v in range(n, N):
            if not (S[v] & bit):
                continue
            if two[v] and (Dm[v] & T):
                continue
            if any(reach[p] for p in parents[v]):
                reach[v] = True
        for i, o in enumerate(outs):
            if reach[o] and (S[o] & bit):
                rows[i] |= bit
    return rows


def test_circuit(name, n, gates, outs, all_masks=False, expect_eq=None, verbose=True):
    vals, S, Dm, parents, two, s, s2, A = analyse(n, gates, outs)
    m = len(outs)
    if not rectangle_free(A):
        return None
    total = sum(bin(r).count("1") for r in A)
    if total == 0:
        return None
    d = exposures(n, S, Dm, parents, two, outs)
    if d is None:
        check(False, f"{name}: a live path is missing")
        return False
    ok = True
    best_rhs = Fraction(0)
    for k in range(0, 41):
        p = Fraction(k, 40)
        rhs = p * sum((1 - p) ** dij for dij in d.values())   # Fraction ** 0 == 1, so 0^0 = 1
        best_rhs = max(best_rhs, rhs)
        if not (s + m >= s2 + m >= rhs):
            ok = False
    dbar = Fraction(sum(d.values()), total)
    if not ((s2 + m) * (1 + dbar) * E_LOW >= total):
        ok = False
    if dbar == 0 and not (s2 + m >= total):
        ok = False
    masks = range(1 << n) if all_masks else [random.Random(len(gates)).randrange(1 << n) for _ in range(64)]
    for T in masks:
        rows = A_T(n, S, Dm, parents, two, outs, T)
        lhs = sum(max(bin(r).count("1") - 1, 0) for r in rows)
        if not (s2 >= lhs >= sum(bin(r).count("1") for r in rows) - m):
            ok = False
            break
    if expect_eq is not None and best_rhs != expect_eq:
        ok = False
    if verbose:
        check(ok, f"{name}: n={n}, s={s}, s_2={s2}, m={m}, |A|={total}, dbar={dbar}, "
                  f"max_p rhs={best_rhs} <= s_2+m={s2 + m}" + (", all 2^n masks" if all_masks else ""))
    return ok


# ---------- projective planes ----------

def pg2(q):
    """Incidence matrix of PG(2, q), q prime: rows = lines, columns = points (bitmasks)."""
    pts = []
    for a in range(q):
        for b in range(q):
            pts.append((a, b, 1))
    for a in range(q):
        pts.append((a, 1, 0))
    pts.append((1, 0, 0))
    lines = pts  # dual coordinates
    rows = []
    for L in lines:
        r = 0
        for j, P in enumerate(pts):
            if (L[0] * P[0] + L[1] * P[1] + L[2] * P[2]) % q == 0:
                r |= 1 << j
        rows.append(r)
    return len(pts), rows


def or_circuit(n, rows):
    OR = 0b1110
    gates, outs = [], []
    for r in rows:
        cols = [j for j in range(n) if (r >> j) & 1]
        cur = cols[0]
        for c in cols[1:]:
            gates.append(("2", cur, c, OR))
            cur = n + len(gates) - 1
        outs.append(cur)
    return gates, outs


def part_planes():
    print("Part 1: projective planes")
    for q in (2, 3, 5, 7):
        n, rows = pg2(q)
        tot = sum(bin(r).count("1") for r in rows)
        ok = n == q * q + q + 1 and len(rows) == n and rectangle_free(rows) and tot == n * (q + 1) \
            and tot * tot > n ** 3 and all(bin(r).count("1") == q + 1 for r in rows)
        check(ok, f"PG(2,{q}): n = m = {n}, rectangle-free, |A| = n(q+1) = {tot} > n^(3/2)")
    for q in (2, 3):
        n, rows = pg2(q)
        gates, outs = or_circuit(n, rows)
        tot = n * (q + 1)
        test_circuit(f"naive OR circuit for PG(2,{q}) (equality s_2 + m = |A| at p = 1)", n, gates, outs,
                     all_masks=True, expect_eq=Fraction(tot))


def fano_xor13():
    """A 13-gate XOR circuit for the 7 lines L_i = {i, i+1, i+3} of PG(2,2), using
    cancellation (L4 = L2 + (L0 + L1)); below the cancellation-free value |A| - m = 14."""
    n = 7
    gates = []

    def x(a, b):
        gates.append(("2", a, b, 6))
        return n + len(gates) - 1

    def line(i):
        return x(x(i % 7, (i + 1) % 7), (i + 3) % 7)
    L0, L1, L3 = line(0), line(1), line(3)
    t = x(L0, L1)
    L6 = x(t, L3)
    L2 = line(2)
    L4 = x(L2, t)
    L5 = x(x(L6, L0), L2)
    return n, gates, [L0, L1, L2, L3, L4, L5, L6]


def part_cancel():
    print("Part 1b: a circuit that beats the cancellation-free bound")
    n, gates, outs = fano_xor13()
    vals, S, Dm, parents, two, s, s2, A = analyse(n, gates, outs)
    expect = [sum(1 << (j % 7) for j in (i, i + 1, i + 3)) for i in range(7)]
    check(A == expect and s == 13 and s + len(outs) < 21,
          "13 XOR gates compute the Fano lines; s + m = 20 < |A| = 21, below the bound |A| - m that every circuit with dbar = 0 obeys")
    test_circuit("13-gate Fano XOR circuit", n, gates, outs, all_masks=True)


# ---------- random circuits ----------

def random_circuit(n, ngates, rng, xor_bias):
    gates = []
    for k in range(ngates):
        W = n + k
        r = rng.random()
        if r < 0.08:
            gates.append(("1", rng.randrange(W), rng.choice(["id", "not", "c0", "c1"])))
        else:
            u = rng.randrange(W)
            w = u if rng.random() < 0.03 else rng.randrange(W)
            if rng.random() < xor_bias:
                g = rng.choice([6, 9])          # XOR, XNOR
            else:
                g = rng.randrange(16)
            gates.append(("2", u, w, g))
    return gates


def choose_outputs(n, gates, rng):
    vals = evaluate(n, gates)
    S = supports(n, vals)
    order = list(range(len(S)))
    rng.shuffle(order)
    chosen, rows = [], []
    for v in order:
        r = S[v]
        if r == 0:
            continue
        if all(bin(r & x).count("1") <= 1 for x in rows):
            chosen.append(v)
            rows.append(r)
    return chosen


def part_random():
    print("Part 2: random circuits (all 1- and 2-input gates, cancellation allowed)")
    rng = random.Random(88)
    done = 0
    bad = 0
    maxd = Fraction(0)
    for trial in range(1500):
        n = rng.choice([4, 5, 6, 7, 8])
        ng = rng.randrange(n, 4 * n)
        gates = random_circuit(n, ng, rng, xor_bias=rng.choice([0.3, 0.7, 0.95]))
        outs = choose_outputs(n, gates, rng)
        if not outs:
            continue
        res = test_circuit(f"random {trial}", n, gates, outs, all_masks=(n <= 6), verbose=False)
        if res is None:
            continue
        done += 1
        if not res:
            bad += 1
            print("FAIL", n, gates, outs)
        vals, S, Dm, parents, two, s, s2, A = analyse(n, gates, outs)
        d = exposures(n, S, Dm, parents, two, outs)
        tot = sum(bin(r).count("1") for r in A)
        maxd = max(maxd, Fraction(sum(d.values()), tot))
    check(bad == 0 and done > 1000,
          f"{done} random rectangle-free circuits (n = 4..8): both inequalities and the per-mask form hold "
          f"(all masks for n <= 6); largest dbar seen = {maxd}")


# ---------- power check ----------

def part_power():
    print("Part 3: the rectangle-free hypothesis is needed (J_n - I_n)")
    XOR = 6
    for n in (7, 13, 17, 20):
        gates = []
        cur = 0
        for j in range(1, n):
            gates.append(("2", cur, j, XOR))
            cur = n + len(gates) - 1
        pall = cur
        outs = []
        for i in range(n):
            gates.append(("2", pall, i, XOR))
            outs.append(n + len(gates) - 1)
        vals, S, Dm, parents, two, s, s2, A = analyse(n, gates, outs)
        m = n
        d = exposures(n, S, Dm, parents, two, outs)
        tot = sum(bin(r).count("1") for r in A)
        rhs_half = Fraction(1, 2) * sum(Fraction(1, 2) ** x for x in d.values())
        dbar = Fraction(sum(d.values()), tot)
        p_fails = s + m < rhs_half
        # average form fails if (s+m)(1+dbar) < |A|/e; use e < 2.71829
        avg_fails = (s + m) * (1 + dbar) * Fraction(271829, 100000) < tot
        print(f"     n={n}: s+m={s + m}, |A|={tot}, dbar={dbar}, p=1/2 rhs={rhs_half}, "
              f"p-form fails: {p_fails}, average form fails: {avg_fails}")
        if n == 13:
            check(p_fails and not rectangle_free(A), "n = 13: the p-form fails without the hypothesis")
        if n == 17:
            check(p_fails and avg_fails, "n = 17: both forms fail without the hypothesis")


def main():
    part_planes()
    part_cancel()
    part_random()
    part_power()
    print()
    if FAIL:
        print(f"{len(FAIL)} check(s) FAILED")
        sys.exit(1)
    print("all checks passed")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Mechanical check of the substitution chain proving
L(<a,n,c>) >= n(a+c-1) for a x n times n x c matrix product over F_2,
for all 1 <= a, n, c <= 5, and of the trivial upper bound circuits
(nc ANDs for a = 1) on all inputs for <1,2,4> and <1,3,3>.
Standard library only. Exit code 0 on success."""
import itertools, sys, time


def outputs(a, n, c):
    """(XY)_{ik} as set of monomials (x_ij, y_jk)."""
    return {(i, k): {(('x', i, j), ('y', j, k)) for j in range(n)}
            for i in range(a) for k in range(c)}


def step_gain(earlier, fs, v):
    """Multi-output substitution lemma: new outputs fs, substituted vars v."""
    v = set(v)
    for g in earlier:
        for m in g:
            assert not (set(m) & v)
    coeff = {w: [set() for _ in fs] for w in v}
    for q, f in enumerate(fs):
        for (p, r) in f:
            assert not (p in v and r in v)
            if p in v:
                coeff[p][q] ^= {r}
            elif r in v:
                coeff[r][q] ^= {p}
    others = sorted({(q, u) for w in v for q in range(len(fs)) for u in coeff[w][q]})
    basis = []
    for w in sorted(v):
        r = sum(1 << others.index((q, u)) for q in range(len(fs)) for u in coeff[w][q])
        for b in basis:
            r = min(r, r ^ b)
        assert r != 0, "coefficient vectors dependent"
        basis.append(r)
    return len(v)


def chain(a, n, c):
    O = outputs(a, n, c)
    done, gain = [], 0
    for k in range(c):  # columns of Y, outputs of row 0
        gain += step_gain(done, [O[(0, k)]], [('y', j, k) for j in range(n)])
        done.append(O[(0, k)])
    for i in range(1, a):  # rows of X, all c outputs of that row at once
        new = [O[(i, k)] for k in range(c)]
        gain += step_gain(done, new, [('x', i, j) for j in range(n)])
        done += new
    assert gain == n * (a + c - 1)


def upper(n, c):
    for bits in range(1 << (n + n * c)):
        x = [(bits >> j) & 1 for j in range(n)]
        Y = [[(bits >> (n + j * c + k)) & 1 for k in range(c)] for j in range(n)]
        ands = 0; out = []
        for k in range(c):
            s = 0
            for j in range(n):
                s ^= x[j] & Y[j][k]; ands += 1
            out.append(s)
        assert ands == n * c
        assert out == [sum(x[j] * Y[j][k] for j in range(n)) % 2 for k in range(c)]


if __name__ == "__main__":
    t = time.time()
    for a, n, c in itertools.product(range(1, 6), repeat=3):
        chain(a, n, c)
    print("[1] substitution chain valid, gain n(a+c-1), for all 1 <= a,n,c <= 5: OK")
    upper(2, 4); upper(3, 3)
    print("[2] naive circuits with nc ANDs for <1,2,4> (8) and <1,3,3> (9) correct on all inputs: OK")
    print("    hence L(<1,2,4>) = 8 and L(<1,3,3>) = 9")
    print("total %.1f s\nALL CHECKS PASSED" % (time.time() - t))
    sys.exit(0)

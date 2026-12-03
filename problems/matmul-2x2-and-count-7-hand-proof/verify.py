#!/usr/bin/env python3
"""Mechanical check of the hand proof that 2x2 matrix multiplication over F_2
needs 7 AND gates (and Strassen's 7-AND upper bound). Standard library only.

Checks:
 1. Strassen's 7 products (signs dropped, over F_2) give XY at all 256 inputs.
 2. The 15 nonzero 2x2 matrices D form two orbits under D -> P D R
    (P, R in GL_2(F_2)): rank 1 (9, contains E11) and rank 2 (6, contains I).
 3. For D = E11 and D = I, the outputs in D^perp contain the chain of the
    proof, and every substitution step satisfies the hypotheses of the
    substitution lemma (new variables absent from earlier outputs; no product
    of two new variables; coefficient forms linearly independent). The gains
    add up to 6 in both cases.
 4. Brute-force sanity check of the substitution lemma's base case:
    the inner product x1 y1 + x2 y2 has no 1-AND circuit.
Exit code 0 on success.
"""
import itertools, sys, time

# variables: ('x',i,j) for X_ij, ('y',j,k) for Y_jk, indices 0/1


def out(C):
    """f_C = sum_{i,k} C[i][k] (XY)_{ik} as a set of monomials (x_ij, y_jk)."""
    mons = set()
    for i in range(2):
        for k in range(2):
            if C[i][k]:
                for j in range(2):
                    mons ^= {(('x', i, j), ('y', j, k))}
    return mons


def mat(*e):  # list of (i,k) -> 2x2 0/1 matrix
    M = [[0, 0], [0, 0]]
    for i, k in e:
        M[i][k] ^= 1
    return M


def check_strassen():
    for bits in range(256):
        a = [(bits >> t) & 1 for t in range(8)]
        A = [[a[0], a[1]], [a[2], a[3]]]; B = [[a[4], a[5]], [a[6], a[7]]]
        m1 = (A[0][0] ^ A[1][1]) & (B[0][0] ^ B[1][1])
        m2 = (A[1][0] ^ A[1][1]) & B[0][0]
        m3 = A[0][0] & (B[0][1] ^ B[1][1])
        m4 = A[1][1] & (B[1][0] ^ B[0][0])
        m5 = (A[0][0] ^ A[0][1]) & B[1][1]
        m6 = (A[1][0] ^ A[0][0]) & (B[0][0] ^ B[0][1])
        m7 = (A[0][1] ^ A[1][1]) & (B[1][0] ^ B[1][1])
        C = [[m1 ^ m4 ^ m5 ^ m7, m3 ^ m5], [m2 ^ m4, m1 ^ m2 ^ m3 ^ m6]]
        for i in range(2):
            for k in range(2):
                assert C[i][k] == (A[i][0] & B[0][k]) ^ (A[i][1] & B[1][k])
    print("[1] Strassen's 7 AND gates compute 2x2 matrix product over F_2 on all 256 inputs: OK")


def mm(P, Q):
    return [[(P[i][0] & Q[0][k]) ^ (P[i][1] & Q[1][k]) for k in range(2)] for i in range(2)]


def check_orbits():
    mats = [[[a, b], [c, d]] for a, b, c, d in itertools.product((0, 1), repeat=4)]
    GL = [M for M in mats if (M[0][0] & M[1][1]) ^ (M[0][1] & M[1][0])]
    assert len(GL) == 6
    key = lambda M: tuple(M[0] + M[1])
    nonzero = [M for M in mats if any(M[0] + M[1])]
    orb_E11 = {key(mm(mm(P, mat((0, 0))), R)) for P in GL for R in GL}
    orb_I = {key(mm(mm(P, mat((0, 0), (1, 1))), R)) for P in GL for R in GL}
    assert len(orb_E11) == 9 and len(orb_I) == 6 and orb_E11 | orb_I == {key(M) for M in nonzero}
    print("[2] nonzero D: 9 of rank 1 (orbit of E11) + 6 of rank 2 (orbit of I) under D -> P D R: OK")


def perp(D):
    return lambda C: sum(C[i][k] & D[i][k] for i in range(2) for k in range(2)) % 2 == 0


def step_gain(earlier, f, v):
    """Check the substitution-lemma hypotheses; return the gain len(v)."""
    v = set(v)
    for g in earlier:
        for m in g:
            assert not (set(m) & v), "earlier output uses a substituted variable"
    coeff = {w: set() for w in v}
    for (p, q) in f:
        assert not (p in v and q in v), "product of two substituted variables"
        if p in v:
            coeff[p] ^= {q}
        elif q in v:
            coeff[q] ^= {p}
    # coefficient forms are homogeneous linear forms; check linear independence over F_2
    others = sorted({u for s in coeff.values() for u in s})
    rows = [sum(1 << others.index(u) for u in coeff[w]) for w in sorted(v)]
    basis = []
    for r in rows:
        for b in basis:
            r = min(r, r ^ b)
        assert r != 0, "coefficient forms dependent"
        basis.append(r)
    return len(v)


def X(i, j): return ('x', i, j)
def Y(j, k): return ('y', j, k)


def check_chains():
    # Case rank 1: D = E11, K = span{E12, E21, E22} (0-indexed E01, E10, E11)
    D = mat((0, 0)); inK = perp(D)
    C1, C2, C3 = mat((1, 1)), mat((0, 1)), mat((1, 0))
    assert all(inK(C) for C in (C1, C2, C3))
    g = 0
    g += step_gain([], out(C1), [X(1, 0), X(1, 1)])               # (XY)_22: L >= 2
    g += step_gain([out(C1)], out(C2), [X(0, 0), X(0, 1)])        # + (XY)_12: row 1 of X
    g += step_gain([out(C1), out(C2)], out(C3), [Y(0, 0), Y(1, 0)])  # + (XY)_21: column 1 of Y
    assert g == 6
    # Case rank 2: D = I, K = span{E12, E21, E11+E22}
    D = mat((0, 0), (1, 1)); inK = perp(D)
    C1, C2 = mat((0, 1)), mat((0, 0), (1, 1))
    assert inK(C1) and inK(C2)
    g = 0
    g += step_gain([], out(C1), [X(0, 0), X(0, 1)])                 # (XY)_12: L >= 2
    g += step_gain([out(C1)], out(C2), [X(1, 0), X(1, 1), Y(0, 0), Y(1, 0)])  # + trace: +4
    assert g == 6
    print("[3] both cases: substitution chains valid, each gives >= 6 ANDs for the 3 outputs in D^perp: OK")


def check_ip2():
    # no single AND of two affine forms (plus affine) equals x1y1+x2y2 on F_2^4
    pts = list(itertools.product((0, 1), repeat=4))
    target = tuple((p[0] & p[2]) ^ (p[1] & p[3]) for p in pts)
    aff = [tuple((sum(c[i] & p[i] for i in range(4)) + c[4]) % 2 for p in pts)
           for c in itertools.product((0, 1), repeat=5)]
    prods = {tuple(a[t] & b[t] for t in range(16)) for a in aff for b in aff}
    reach = {tuple(pr[t] ^ l[t] for t in range(16)) for pr in prods for l in aff}
    assert target not in reach
    print("[4] inner product of length 2 needs 2 ANDs (brute force over 1-AND circuits): OK")


if __name__ == "__main__":
    t = time.time()
    check_strassen(); check_orbits(); check_chains(); check_ip2()
    print("total %.1f s\nALL CHECKS PASSED" % (time.time() - t))
    sys.exit(0)

#!/usr/bin/env python3
"""Binary rank of the Kronecker square of the 5x5 matrix A5 (Watson's matrix with one column deleted):
br(A5 (x) A5) = 24.

Standard library only (Python 3.10+).

  python3 verify.py                 # witness + fooling set + CNF self-test + regenerate the 8 lower-bound CNFs
                                    # and compare their SHA-256 with the CNFs whose DRAT proofs were checked
  python3 verify.py cnf A5 23 out.cnf [z]   # write one DIMACS CNF ("A5(x)A5 has a partition into <= 23
                                            # rectangles", case z = 0..7 of the case split; no z = unsplit)

The UNSAT side (no partition into 23 rectangles) needs an external SAT solver; see README.md.

Orientation: rows are pairs of edges of K4 (edge 34 deleted for A5), columns are pairs over {0,1,2,3,4};
entry 1 iff each coordinate is 0 or an endpoint of the corresponding edge. This is the transpose of the
matrix as printed in README.md; binary rank is invariant under transposition.
"""
import hashlib, itertools, sys

EDGES = {"M": ["12", "13", "14", "23", "24", "34"], "A5": ["12", "13", "14", "23", "24"]}

# Explicit partition of A5 (x) A5 into 24 all-ones rectangles: (row indices, column indices).
WIT_A5 = [[[0,1,2,5,6,7,10,11,12],[0,5,6]],[[1,3,6,8,11,13],[3,8]],[[2,4,7,9,12,14],[4,9]],[[0,3,4,5,10],[2,7]],
          [[5,6,7,15,16,17],[1,15,16]],[[6,8,16,18],[18]],[[7,9,17,19],[19]],[[5,8,9,15,18,19],[17]],
          [[10,11,12,20,21,22],[1,20,21]],[[11,13,21,23],[23]],[[12,14,22,24],[24]],[[10,13,14,20,23,24],[22]],
          [[15,20],[0,2,10,11]],[[1,3,16,18,21,23],[13]],[[2,4,17,19,22,24],[14]],[[0,3,4,15,18,19,20,23,24],[12]],
          [[0,1,2],[1,10,11]],[[3,4],[0,5,10]],[[8,9,13,14],[0,5,7]],[[8,9,18,19],[2,15]],[[13,14,23,24],[2,20]],
          [[16,18,21,23],[0,3,10]],[[16,17,21,22],[11]],[[17,19,22,24],[0,4,10]]]

# SHA-256 of the eight CNFs (A5, K = 23, cases z = 0..7) for which Kissat 4.0.4 produced DRAT proofs
# that drat-trim accepted (s VERIFIED).
CHECKED_CNF_SHA256 = {
    0: "6bf82e7cefe6405b8c3c967c385b02a8cbb8d3d869e1c0471f5269756c321f03",
    1: "2cdd4acab54d2d94a431dba625a6f92f809d18df11e99a493aee92d43febb160",
    2: "a58c1575fad13f3bc423fa282c93b8df761e47abbcd2ab17ad0ec42331c5b800",
    3: "93a658bac1ba58af26c6b4c01ae6d292f1463495f7797f57288afa7704c4c5e8",
    4: "894f02759bac1b4bb7730583aea8b3a2d6edbd1e4e60645cb705705f1455c8f7",
    5: "e791798f45e87fd2fcb0cd0111abf745a786898447b09fbe331456716c61709c",
    6: "f2d79913833f0679eccddedc33735f466b84f5aa58e7523042cccbe7b6c21af5",
    7: "733f0d1688164d66c247f5ea6ef74ed0204f3d059c4a0b958d2bdd1adfccc972",
}


def matrix(mat, k=2):
    rows = list(itertools.product(EDGES[mat], repeat=k))
    cols = list(itertools.product("01234", repeat=k))
    A = [[1 if all(x == "0" or x in e for e, x in zip(r, c)) else 0 for c in cols] for r in rows]
    return rows, cols, A


def check_partition(A, rects):
    """Exact partition of the 1-entries: every listed cell is in range and a 1-entry, every 1-entry once."""
    nr, nc = len(A), len(A[0])
    cov = {}
    for R, C in rects:
        if not R or not C or len(set(R)) != len(R) or len(set(C)) != len(C):
            return False
        for i in R:
            for j in C:
                if not (0 <= i < nr and 0 <= j < nc):
                    return False
                cov[(i, j)] = cov.get((i, j), 0) + 1
    ones = {(i, j) for i in range(nr) for j in range(nc) if A[i][j]}
    return set(cov) == ones and all(v == 1 for v in cov.values())


def fooling(rows, cols, A):
    # base fooling set of size 4: (edge 12, vertex 1), (13, 3), (14, 4), (23, 2); its Kronecker square
    base = [("12", "1"), ("13", "3"), ("14", "4"), ("23", "2")]
    fix = [(rows.index(tuple(e for e, _ in cb)), cols.index(tuple(v for _, v in cb)))
           for cb in itertools.product(base, repeat=2)]
    for (i, j), (i2, j2) in itertools.combinations(fix, 2):
        assert A[i][j] == 1 and A[i2][j2] == 1 and A[i][j2] * A[i2][j] == 0
    return fix


def encode(mat, K, z=None):
    """CNF for 'the square of mat has a partition into at most K all-ones rectangles' (see README.md)."""
    rows, cols, A = matrix(mat); nr, nc = len(rows), len(cols)
    ones = [(i, j) for i in range(nr) for j in range(nc) if A[i][j]]
    fix = fooling(rows, cols, A); assert K >= len(fix)
    nv = [0]
    def new(): nv[0] += 1; return nv[0]
    R = [[new() for _ in range(nr)] for _ in range(K)]
    C = [[new() for _ in range(nc)] for _ in range(K)]
    Z = [[new() for _ in ones] for _ in range(K)]
    U = [[new() for _ in ones] for _ in range(K)]
    cl = []
    for t in range(K):
        for n, (i, j) in enumerate(ones):                       # Z <-> R and C
            cl += [[-Z[t][n], R[t][i]], [-Z[t][n], C[t][j]], [Z[t][n], -R[t][i], -C[t][j]]]
        for i in range(nr):
            for j in range(nc):
                if not A[i][j]: cl.append([-R[t][i], -C[t][j]])  # no 0-entry in a rectangle
    for n in range(len(ones)):                                  # every 1-entry covered exactly once
        cl.append([Z[t][n] for t in range(K)])
        for t, u in itertools.combinations(range(K), 2): cl.append([-Z[t][n], -Z[u][n]])
    pos = {e: n for n, e in enumerate(ones)}
    for t, e in enumerate(fix): cl.append([Z[t][pos[e]]])       # fooling entries in rectangles 0..15
    for t in range(K):                                          # U[t][n] -> t covers an entry of index <= n
        cl.append([-U[t][0], Z[t][0]])
        for n in range(1, len(ones)): cl.append([-U[t][n], U[t][n - 1], Z[t][n]])
    F = len(fix)
    full = [j for j, c in enumerate(cols) if all(v != "0" for v in c)]
    if z is None:
        groups = [range(F, K)]
    else:
        assert 0 <= z <= K - F
        groups = [range(F, K - z), range(K - z, K)]
        for t in range(F, K - z): cl.append([C[t][j] for j in full])
        for t in range(K - z, K):
            for j in full: cl.append([-C[t][j]])
    for g in groups:                                            # first-cover order inside each group
        for t in list(g)[1:]:
            cl.append([-Z[t][0]])
            for n in range(1, len(ones)): cl.append([-Z[t][n], U[t - 1][n - 1]])
    return nv[0], cl, dict(rows=rows, cols=cols, A=A, ones=ones, fix=fix, R=R, C=C, Z=Z, U=U, full=full)


def dimacs(nv, cl):
    out = ["p cnf %d %d\n" % (nv, len(cl))]
    out += [" ".join(map(str, c)) + " 0\n" for c in cl]
    return "".join(out).encode()


def witness_assignment(K, rects, info, split):
    ones, fix, A = info["ones"], info["fix"], info["A"]; pos = {e: n for n, e in enumerate(ones)}
    cover = {}
    for r, (Rs, Cs) in enumerate(rects):
        for i in Rs:
            for j in Cs: cover[(i, j)] = r
    fixed = [cover[e] for e in fix]; assert len(set(fixed)) == len(fix)
    rest = [r for r in range(len(rects)) if r not in fixed]
    first = {r: min(pos[(i, j)] for i in rects[r][0] for j in rects[r][1]) for r in rest}
    if not split:
        order = fixed + sorted(rest, key=lambda r: first[r]); zval = None
    else:
        fullset = set(info["full"])
        T = sorted([r for r in rest if fullset & set(rects[r][1])], key=lambda r: first[r])
        Zg = sorted([r for r in rest if not fullset & set(rects[r][1])], key=lambda r: first[r])
        zval = K - len(fix) - len(T)
        order = fixed + T + Zg + [None] * (zval - len(Zg))
    val = {}
    for t in range(K):
        if t < len(order) and order[t] is not None:
            Rs, Cs = set(rects[order[t]][0]), set(rects[order[t]][1])
        else:
            Rs, Cs = set(), set()
        for i in range(len(A)): val[info["R"][t][i]] = i in Rs
        for j in range(len(A[0])): val[info["C"][t][j]] = j in Cs
        seen = False
        for n, (i, j) in enumerate(ones):
            zz = i in Rs and j in Cs; val[info["Z"][t][n]] = zz; seen = seen or zz; val[info["U"][t][n]] = seen
    return val, zval


def satisfies(val, cl):
    return all(any((val[abs(l)] if l > 0 else not val[abs(l)]) for l in c) for c in cl)


def main():
    ok = True
    rows, cols, A = matrix("A5")
    nones = sum(map(sum, A))
    good = check_partition(A, WIT_A5)
    print("A5 (x) A5: shape %dx%d, %d ones; explicit partition into %d rectangles is exact: %s"
          % (len(rows), len(cols), nones, len(WIT_A5), good))
    ok &= good and len(WIT_A5) == 24 and nones == 225
    # robustness of the checker: an out-of-range piece is rejected
    neg = check_partition([[1]], [([0], [0]), ([1], [0])])
    print("checker rejects an out-of-range rectangle:", not neg); ok &= not neg
    fix = fooling(rows, cols, A)
    full = {j for j, c in enumerate(cols) if all(v != "0" for v in c)}
    print("fooling set of size %d (pairwise fooling, all in full columns: %s)"
          % (len(fix), all(j in full for _, j in fix)))
    ok &= len(fix) == 16
    # witness satisfies the K = 24 CNFs (unsplit and its own case z)
    nv, cl, info = encode("A5", 24)
    val, _ = witness_assignment(24, WIT_A5, info, split=False)
    s1 = satisfies(val, cl)
    _, _, info0 = encode("A5", 24, 0)
    val, zv = witness_assignment(24, WIT_A5, info0, split=True)
    nv2, cl2, _ = encode("A5", 24, zv)
    s2 = satisfies(val, cl2)
    print("K = 24 control: unsplit CNF (%d vars, %d clauses) satisfied by the witness: %s; case z = %d: %s"
          % (nv, len(cl), s1, zv, s2))
    ok &= s1 and s2
    # regenerate the 8 lower-bound CNFs (K = 23) and compare with the DRAT-checked files
    for z in range(8):
        nv, cl, _ = encode("A5", 23, z)
        h = hashlib.sha256(dimacs(nv, cl)).hexdigest()
        same = h == CHECKED_CNF_SHA256[z]
        print("K = 23, case z = %d: %d vars, %d clauses, sha256 %s... matches checked CNF: %s"
              % (z, nv, len(cl), h[:16], same))
        ok &= same
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "cnf":
        mat, K, out = sys.argv[2], int(sys.argv[3]), sys.argv[4]
        z = int(sys.argv[5]) if len(sys.argv) > 5 else None
        nv, cl, _ = encode(mat, K, z)
        with open(out, "wb") as f:
            f.write(dimacs(nv, cl))
        print("wrote", out, "vars", nv, "clauses", len(cl))
        sys.exit(0)
    sys.exit(main())

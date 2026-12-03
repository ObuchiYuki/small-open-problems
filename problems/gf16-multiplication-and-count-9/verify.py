#!/usr/bin/env python3
"""Verifier for: MC(GF(16) multiplication) = 9 over F_2 (XOR-AND circuits).

Default mode (pure Python, standard library, about a second):
  1. an explicit 9-AND circuit computes GF(16) multiplication on all 256 inputs;
  2. the peeling arithmetic: 8 AND gates would force agreement >= 729/4096 > 45/256;
  3. the identity a*b = (affine in a,b) + [a=a0][b=b0] used in the reduction;
  4. affine maps agree with F on at most 31 points (so v != 0 in step 4 of the proof);
  5. the 1800 symmetries satisfy F(g(z)) = sigma(F(z)) and split the 10795
     two-dimensional spaces of linear forms into 15 orbits (sizes as in README).
--full additionally compiles and runs search_c2.c (needs a C compiler; about
  2 minutes), the exhaustive part: no map computable with <= 2 AND gates agrees
  with F on >= 46 points.
Exit code 0 on success.
"""
import os, shutil, subprocess, sys, tempfile, time
from fractions import Fraction

N = 256  # points z = (x << 4) | y, x, y in GF(16)


def gmul(a, b):
    p = 0
    for i in range(4):
        if (b >> i) & 1:
            p ^= a
        hi = (a >> 3) & 1
        a = (a << 1) & 0xF
        if hi:
            a ^= 0x3  # t^4 = t + 1
    return p


def frob(a, k):
    for _ in range(k):
        a = gmul(a, a)
    return a


F = [gmul(z >> 4, z & 15) for z in range(N)]
ALL = (1 << N) - 1


def var(i):  # truth table (bit z) of input bit i; bits 0-3 = y, 4-7 = x
    return sum(1 << z for z in range(N) if (z >> i) & 1)


class Circ:
    def __init__(self):
        self.ands = 0

    def AND(self, a, b):
        self.ands += 1
        return a & b


def check_upper_bound():
    c = Circ()
    x = [var(4 + i) for i in range(4)]
    y = [var(i) for i in range(4)]

    def mul2(a, b):  # Karatsuba, 3 ANDs: (a0 + a1 t)(b0 + b1 t)
        p0 = c.AND(a[0], b[0]); p2 = c.AND(a[1], b[1])
        pm = c.AND(a[0] ^ a[1], b[0] ^ b[1])
        return [p0, pm ^ p0 ^ p2, p2]

    def add(u, v):
        return [p ^ q for p, q in zip(u, v)]

    A0, A1, B0, B1 = x[:2], x[2:], y[:2], y[2:]
    P0 = mul2(A0, B0); P2 = mul2(A1, B1); Pm = mul2(add(A0, A1), add(B0, B1))
    Mid = add(add(Pm, P0), P2)
    prod = [0] * 7
    for i in range(3):
        prod[i] ^= P0[i]; prod[i + 2] ^= Mid[i]; prod[i + 4] ^= P2[i]
    # reduce mod t^4 + t + 1 (linear, free): t^4 = t+1, t^5 = t^2+t, t^6 = t^3+t^2
    r = prod[:4]
    r[0] ^= prod[4]; r[1] ^= prod[4]
    r[1] ^= prod[5]; r[2] ^= prod[5]
    r[2] ^= prod[6]; r[3] ^= prod[6]
    for z in range(N):
        val = sum(((r[j] >> z) & 1) << j for j in range(4))
        assert val == F[z], z
    assert c.ands == 9
    print("[1] 9-AND circuit (two-level Karatsuba + linear reduction) computes GF(16) mult on all 256 points: OK")


def check_peeling_arithmetic():
    lhs = Fraction(3, 4) ** 6
    assert lhs == Fraction(729, 4096) and lhs > Fraction(45, 256) and Fraction(45, 256) * 256 == 45
    assert Fraction(3, 4) ** 6 * 256 > 45  # so agreement >= 46 points would be forced
    print("[2] (3/4)^6 = 729/4096 = 45.5625/256 > 45/256: an 8-AND circuit would force a C_2 map with >= 46 agreements: OK")


def check_identity():
    for a0 in (0, 1):
        for b0 in (0, 1):
            # want lambda, mu, nu with a*b = lambda a + mu b + nu + [a=a0][b=b0] on F_2^2
            found = False
            for lam in (0, 1):
                for mu in (0, 1):
                    for nu in (0, 1):
                        if all((a & b) == (lam * a ^ mu * b ^ nu ^ int(a == a0 and b == b0))
                               for a in (0, 1) for b in (0, 1)):
                            found = True
            assert found
    print("[3] a*b = (affine in a,b) XOR [a=a0][b=b0] for every class (a0,b0): OK")


def fwht(v):
    v = list(v); h = 1
    while h < len(v):
        for i in range(0, len(v), 2 * h):
            for j in range(i, i + h):
                u, w = v[j], v[j + h]
                v[j], v[j + h] = u + w, u - w
        h *= 2
    return v


def check_affine_agreement():
    # #{z : F(z) = A(z)} = (1/16) sum_c (-1)^{c.b} W_c(l_c) <= (256 + sum_c max|W_c|)/16
    tot = 256
    for c in range(1, 16):
        w = fwht([1 - 2 * (bin(c & F[z]).count("1") & 1) for z in range(N)])
        m = max(abs(t) for t in w)
        assert m == 16, m
        tot += m
    assert tot // 16 == 31
    print("[4] every affine map agrees with F on <= 31 < 35 points (Walsh bound): OK")


def dot(l, z):
    return bin(l & z).count("1") & 1


def check_symmetries_and_orbits():
    syms = []
    for a in range(1, 16):
        for b in range(1, 16):
            for f in range(4):
                for sw in range(2):
                    ab = gmul(a, b)
                    perm = []
                    for z in range(N):
                        x, y = frob(z >> 4, f), frob(z & 15, f)
                        nx, ny = (gmul(a, y), gmul(b, x)) if sw else (gmul(a, x), gmul(b, y))
                        nz = (nx << 4) | ny
                        assert F[nz] == gmul(ab, frob(F[z], f))
                        perm.append(nz)
                    syms.append(perm)
    assert len(syms) == 1800 and len({tuple(p) for p in syms}) == 1800
    # pullback of linear forms: (l o g)(z) = <l, g(z)>; g is linear (images of basis vectors)
    def pull(perm, l):
        return sum(dot(l, perm[1 << i]) << i for i in range(8))
    spaces = {}
    for a1 in range(1, 256):
        for a2 in range(a1 + 1, 256):
            a3 = a1 ^ a2
            if a2 < a3:
                spaces[(a1, a2, a3)] = None
    assert len(spaces) == 10795
    keys = list(spaces)
    idx = {k: i for i, k in enumerate(keys)}
    parent = list(range(len(keys)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = parent[i]
        return i
    # generators of the group: x->g x ; y->g y ; Frobenius ; swap
    g = 2  # t generates GF(16)^*
    gens = [syms[((g - 1) * 15 + 0) * 8 + 0], syms[(0 * 15 + (g - 1)) * 8 + 0],
            syms[(0 * 15 + 0) * 8 + 1 * 2 + 0], syms[0 * 8 + 1]]
    pulls = [[pull(p, l) for l in range(256)] for p in gens]
    for k in keys:
        for P in pulls:
            img = tuple(sorted(P[t] for t in k))
            ra, rb = find(idx[k]), find(idx[img])
            if ra != rb:
                parent[ra] = rb
    sizes = {}
    for i in range(len(keys)):
        r = find(i); sizes[r] = sizes.get(r, 0) + 1
    got = sorted(sizes.values())
    want = sorted([60, 10, 225, 1800, 900, 450, 450, 900, 1800, 900, 900, 1800, 450, 75, 75])
    assert got == want, got
    print("[5] 1800 symmetries with F(g z) = sigma(F z); 10795 spaces split into 15 orbits, sizes %s: OK" % got)


def run_c_search():
    cc = shutil.which("cc") or shutil.which("gcc") or shutil.which("clang")
    if not cc:
        print("[6] no C compiler found; exhaustive part NOT run")
        return False
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "search_c2.c")
    with tempfile.TemporaryDirectory() as d:
        exe = os.path.join(d, "search_c2")
        subprocess.run([cc, "-O2", "-o", exe, src], check=True)
        t = time.time()
        out = subprocess.run([exe], check=True, capture_output=True, text=True).stdout
    print(out.rstrip())
    ok = "hits_ge46 (ANY C2 with agreement >= 46) = 0" in out and "Completed 100%" in out
    print("[6] exhaustive search over all maps with <= 2 AND gates (%.0f s): %s"
          % (time.time() - t, "no agreement >= 46, OK" if ok else "FAILED"))
    return ok


def main():
    t = time.time()
    check_upper_bound(); check_peeling_arithmetic(); check_identity()
    check_affine_agreement(); check_symmetries_and_orbits()
    ok = True
    if "--full" in sys.argv:
        ok = run_c_search()
    else:
        print("[6] skipped (run with --full for the exhaustive part)")
    print("total %.1f s" % (time.time() - t))
    print("ALL CHECKS PASSED" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

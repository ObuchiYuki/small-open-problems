#!/usr/bin/env python3
"""Verifier for the padding theorem
    c_and(f(x) + 1_{x*}(x) * y_1 ... y_m) >= c_and(f) + m.

Standard library only.  Exit code 0 iff every check passes.

Part 1 runs the proof as an algorithm.  It builds many (deliberately scrambled)
XOR-AND circuits for Phi = f + 1_{x*} y_1...y_m.  It then removes one AND gate
per y-variable, exactly as in the proof (Lemma S+ and the choice of c).  It
checks by truth table, after every step, that the circuit computes
f + 1_{x*} * (product of the remaining y's), and at the end that a circuit for f
with k - m gates is left.
Part 2 checks the integer arithmetic behind the unconditional N + 3 family.
Part 3 checks the 6-variable seed used in the conditional family.
"""
import random
import sys
from math import prod

FAIL = []


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


def par(v):
    return bin(v).count("1") & 1


# A linear form is a dict with keys: 'x' (int mask over x), 'y' (frozenset of y
# labels), 'g' (frozenset of gate ids), 'c' (0/1).
def F(x=0, y=(), g=(), c=0):
    return {"x": x, "y": frozenset(y), "g": frozenset(g), "c": c}


def fxor(a, b):
    return {"x": a["x"] ^ b["x"], "y": a["y"] ^ b["y"], "g": a["g"] ^ b["g"], "c": a["c"] ^ b["c"]}


class Circuit:
    def __init__(self, n, ylabels):
        self.n = n
        self.ys = list(ylabels)
        self.gates = []  # list of (gid, A, B) in topological order
        self.out = F()
        self._next = 0

    def add(self, A, B):
        gid = self._next
        self._next += 1
        self.gates.append((gid, A, B))
        return gid

    def evaluate(self, x, yval):
        val = {}

        def ev(fm):
            v = par(fm["x"] & x) ^ fm["c"]
            for lab in fm["y"]:
                v ^= yval[lab]
            for gid in fm["g"]:
                v ^= val[gid]
            return v

        for gid, A, B in self.gates:
            val[gid] = ev(A) & ev(B)
        return ev(self.out), val, ev


def indicator(x, xs):
    return 1 if x == xs else 0


def all_y(ys):
    for t in range(1 << len(ys)):
        yield {lab: (t >> i) & 1 for i, lab in enumerate(ys)}


def computes(circ, ftt, xs):
    """circuit computes f(x) + 1_{x*}(x) * prod(remaining y)"""
    for x in range(1 << circ.n):
        for yv in all_y(circ.ys):
            want = ftt[x] ^ (indicator(x, xs) & prod(yv.values()) if circ.ys else 0)
            if not circ.ys:
                want = ftt[x]
            got, _, _ = circ.evaluate(x, yv)
            if got != want:
                return False
    return True


def random_form(rng, n, ys, gids, py=0.5):
    return F(x=rng.randrange(1 << n),
             y=[l for l in ys if rng.random() < py * 0.5],
             g=[g for g in gids if rng.random() < 0.4],
             c=rng.randrange(2))


def build(rng, n, m, kf):
    """Circuit for Phi = f + 1_{x*} y_1..y_m where f is computed by kf random
    gates on x; the product is built in random order; redundant y-gates and
    random cancelling XOR terms are mixed in."""
    ys = ["y%d" % (i + 1) for i in range(m)]
    C = Circuit(n, ys)
    xs = rng.randrange(1 << n)
    fg = []
    for _ in range(kf):
        fg.append(C.add(random_form(rng, n, [], fg), random_form(rng, n, [], fg)))
    fout = F(x=rng.randrange(1 << n), g=[g for g in fg if rng.random() < 0.6], c=rng.randrange(2))
    # literals of the product: (x_i + x*_i + 1) for each i, and each y
    lits = [F(x=1 << i, c=((xs >> i) & 1) ^ 1) for i in range(n)] + [F(y=[l]) for l in ys]
    rng.shuffle(lits)
    acc = lits[0]
    allg = list(fg)
    for lit in lits[1:]:
        # optionally add a redundant gate that touches y (its value is used nowhere)
        if rng.random() < 0.3:
            allg.append(C.add(random_form(rng, n, ys, allg, 1.0), random_form(rng, n, ys, allg, 1.0)))
        # pad the inputs with a pair of identical gate terms (cancel out)
        pad = F(g=[g for g in allg if rng.random() < 0.3])
        A = fxor(fxor(acc, pad), pad)
        gid = C.add(A, lit)
        allg.append(gid)
        acc = F(g=[gid])
    C.out = fxor(fout, acc)
    # truth table of f
    ftt = []
    for x in range(1 << n):
        v, _, _ = C.evaluate(x, {l: 0 for l in ys})  # product vanishes when y = 0
        ftt.append(v)
    return C, ftt, xs


def eliminate_once(C, xs):
    """One step of the proof.  Returns False if no gate touches y (should not happen)."""
    idx = None
    for t, (gid, A, B) in enumerate(C.gates):
        if A["y"] or B["y"]:
            idx = t
            break
    if idx is None:
        return False
    gid, A, B = C.gates[idx]
    side, other = (A, B) if A["y"] else (B, A)
    j0 = sorted(side["y"])[0]
    lam_rest = side["y"] - {j0}
    P = {"x": side["x"], "y": frozenset(), "g": side["g"], "c": side["c"]}  # x / earlier gates / const
    # value P(x*): earlier gates depend on x only
    _, val, ev = C.evaluate(xs, {l: 0 for l in C.ys})
    Pxs = ev(P)
    m = len(C.ys)
    if m >= 2:
        c = 1 ^ Pxs ^ (len(lam_rest) & 1)   # keep 1_{x*} * y_2...y_m
    else:
        c = Pxs                              # kill the term (m = 1)
    sub = {"x": P["x"], "y": lam_rest, "g": P["g"], "c": P["c"] ^ c}  # y_j0 := P + lambda' + c

    def subst(fm):
        if j0 in fm["y"]:
            fm = dict(fm)
            fm["y"] = fm["y"] - {j0}
            fm = fxor(fm, sub)
        return fm

    newgates = []
    for g2, A2, B2 in C.gates:
        newgates.append((g2, subst(A2), subst(B2)))
    C.out = subst(C.out)
    C.ys = [l for l in C.ys if l != j0]
    # gate idx now has a constant input
    g2, A2, B2 = newgates[idx]
    const_side, lin_side = (A2, B2) if side is A else (B2, A2)
    assert const_side["x"] == 0 and not const_side["y"] and not const_side["g"], "chosen input is not constant"
    repl = lin_side if const_side["c"] == 1 else F()

    def drop(fm):
        if g2 in fm["g"]:
            fm = dict(fm)
            fm["g"] = fm["g"] - {g2}
            fm = fxor(fm, repl)
        return fm

    C.gates = [(gg, drop(a), drop(b)) for t, (gg, a, b) in enumerate(newgates) if t != idx]
    C.out = drop(C.out)
    return True


print("== Part 1: the proof of the padding theorem, run as an algorithm ==")
rng = random.Random(1203)
trials = 0
ok_all = True
for trial in range(1000):
    n = rng.choice([1, 2, 3, 4])
    m = rng.choice([1, 2, 3])
    kf = rng.choice([0, 1, 2, 3])
    C, ftt, xs = build(rng, n, m, kf)
    k0 = len(C.gates)
    if not computes(C, ftt, xs):
        ok_all = False
        print("     builder error"); break
    good = True
    for step in range(m):
        if not eliminate_once(C, xs) or not computes(C, ftt, xs):
            good = False
            break
    if not good or len(C.gates) != k0 - m or C.ys:
        ok_all = False
        print("     failure at trial %d" % trial)
        break
    trials += 1
check(ok_all and trials == 1000,
      "1000 scrambled circuits: each step removes one AND, keeps correctness, and ends with a circuit for f with k - m ANDs")

print("== Part 2: arithmetic for the unconditional family ==")
n8, k = 8, 10
count = prod((2 ** (n8 + i - 1) - 1) * (2 ** (n8 + i - 1) - 2) // 6 for i in range(1, k + 1)) * 2 ** (n8 + 1 + k)
check(count < 2 ** 244 < 2 ** 256,
      "number of 8-variable functions with c_and <= 10 is < 2^244 < 2^256 (log2 = %.2f)" % (count.bit_length() - 1))
bpp = 2 ** (k * k + 2 * k * n8 + 2 * k + n8 + 1)
check(count <= bpp, "consistent with the Boyar-Peralta-Pochuev bound 2^(k^2+2kn+2k+n+1)")
M8 = 2 ** 4 - 1 + 2 ** 4 - 4 - 1
check(M8 == 26, "upper bound M(8) <= 2^4 - 1 + 2^4 - 4 - 1 = 26, so N + 3 <= c_and(F_N) <= N + 25")


def K(m):
    kk = 0
    while (kk + 1) ** 2 + 2 * (kk + 1) * m + 2 * (kk + 1) + m + 1 < 2 ** m:
        kk += 1
    return kk + 1


Ks = {m: K(m) - m for m in (8, 9, 10)}
check(Ks == {8: 2, 9: 6, 10: 13}, "growing seeds: excess K_m - m = %s for m = 8, 9, 10" % Ks)
check(all(K(m) >= 2 ** (m // 2) - m for m in range(2, 41)), "K_m >= 2^floor(m/2) - m for 2 <= m <= 40")

print("== Part 3: the 6-variable seed of the conditional family ==")
# f_2 from Calik-Sonmez Turan-Peralta (2019), Sec. 4.3, p. 15
mons = [(4, 5), (3, 4, 5), (2, 5), (2, 4), (2, 4, 6), (1, 5, 6), (1, 4), (1, 3), (1, 2, 4, 5), (1, 2, 3, 6)]


def h(x):
    v = 0
    for mo in mons:
        t = 1
        for i in mo:
            t &= (x >> (i - 1)) & 1
        v ^= t
    return v


tt = [h(x) for x in range(64)]
a = list(tt)
for i in range(6):
    for x in range(64):
        if (x >> i) & 1:
            a[x] ^= a[x ^ (1 << i)]
deg = max(bin(x).count("1") for x in range(64) if a[x])
dep = all(any(tt[x] != tt[x ^ (1 << i)] for x in range(64)) for i in range(6))
check(deg == 4 and dep, "seed h has degree 4 and depends on all 6 variables (degree bound gives only 3)")

print()
if FAIL:
    print("FAILED: %d check(s)" % len(FAIL))
    sys.exit(1)
print("ALL CHECKS PASSED")

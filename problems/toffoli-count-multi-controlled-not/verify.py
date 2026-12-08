#!/usr/bin/env python3
"""Verifier for: the k-controlled NOT needs at least 2k - 3 Toffoli gates in
reversible circuits over {NOT, CNOT, SWAP, Toffoli} (NOT, CNOT, SWAP free),
whatever the number of ancillas.

Standard library only.  Exit code 0 iff every check passes.

Part 1  Upper-bound circuits, simulated on every input:
        - the textbook ladder (k - 2 clean ancillas, 2k - 3 Toffolis), k = 2..10;
        - a 5-Toffoli circuit for k = 4 with one clean ancilla.
Part 2  Why the hypotheses matter (small demonstrations):
        - leaving garbage: k - 1 Toffolis suffice, k = 3..8;
        - no ancilla at all and n = k + 1 lines: impossible for k >= 3 (parity).
Part 3  The proof's "state graph" searched exhaustively for k = 2 and k = 3.
        States are subspaces of Boolean functions of (x_1..x_k, y) containing 1;
        moves are the relaxed moves of the proof (no bound on the dimension,
        so the search covers every number of clean or dirty ancillas at once).
        k = 2: distance 1.  k = 3: distance at least 3 = 2k - 3.
These are small cases; the theorem for all k rests on the written proof.
"""
import sys
from itertools import product

FAIL = []


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


# ---------------------------------------------------------------- Part 1, 2
def run(circuit, state):
    s = list(state)
    for g in circuit:
        if g[0] == "TOF":
            _, a, b, c = g
            s[c] ^= s[a] & s[b]
        elif g[0] == "CNOT":
            _, a, c = g
            s[c] ^= s[a]
        elif g[0] == "NOT":
            s[g[1]] ^= 1
    return s


def tof_count(circuit):
    return sum(1 for g in circuit if g[0] == "TOF")


def ladder(k):
    """Lines 0..k-1 controls, line k target, lines k+1.. ancillas (k-2 of them)."""
    if k == 2:
        return [("TOF", 0, 1, 2)], 0
    anc = list(range(k + 1, k + 1 + (k - 2)))
    comp = [("TOF", 0, 1, anc[0])]
    for j in range(1, k - 2):
        comp.append(("TOF", anc[j - 1], j + 1, anc[j]))
    mid = [("TOF", anc[-1], k - 1, k)]
    return comp + mid + comp[::-1], k - 2


def implements_ckx(circuit, k, w, restore=True):
    for bits in product((0, 1), repeat=k + 1):
        out = run(circuit, list(bits) + [0] * w)
        want = list(bits)
        want[k] ^= int(all(bits[:k]))
        if out[: k + 1] != want:
            return False
        if restore and any(out[k + 1:]):
            return False
    return True


print("== Part 1: upper-bound circuits ==")
for k in range(2, 11):
    c, w = ladder(k)
    check(implements_ckx(c, k, w) and tof_count(c) == 2 * k - 3,
          "ladder: C^%d NOT with %d clean ancillas and %d = 2k-3 Toffolis" % (k, w, tof_count(c)))
# k = 4, one clean ancilla (line 5): x1..x4 = lines 0..3, target = line 4.
c4 = [("TOF", 0, 1, 5), ("TOF", 2, 3, 0), ("TOF", 5, 0, 4), ("CNOT", 5, 4),
      ("TOF", 2, 3, 0), ("TOF", 0, 1, 5)]
check(implements_ckx(c4, 4, 1) and tof_count(c4) == 5,
      "C^4 NOT with 1 clean ancilla and 5 = 2k-3 Toffolis")

print("== Part 2: the hypotheses ==")
for k in range(3, 9):
    comp, w = ladder(k)
    garbage = comp[: k - 2] + [comp[k - 2]]  # compute the ladder, hit the target, stop
    ok = implements_ckx(garbage, k, w, restore=False) and not implements_ckx(garbage, k, w)
    check(ok and tof_count(garbage) == k - 1 < 2 * k - 3,
          "garbage allowed: C^%d NOT with %d < 2k-3 Toffolis (ancillas not restored)" % (k, k - 1))


def perm_parity(f, r):
    seen, par = [False] * (1 << r), 0
    for s in range(1 << r):
        if not seen[s]:
            L, t = 0, s
            while not seen[t]:
                seen[t] = True
                t = f(t)
                L += 1
            par ^= (L - 1) & 1
    return par


def gate_perm(g, r):
    def f(s):
        bits = [(s >> i) & 1 for i in range(r)]
        bits = run([g], bits)
        return sum(b << i for i, b in enumerate(bits))
    return f


for r in (4, 5, 6):
    gates = [("NOT", 0), ("CNOT", 0, 1), ("TOF", 0, 1, 2)]
    swap = lambda s: (s & ~3) | ((s & 1) << 1) | ((s >> 1) & 1)
    pars = [perm_parity(gate_perm(g, r), r) for g in gates] + [perm_parity(swap, r)]
    k = r - 1
    ckx = lambda s, k=k: s ^ ((1 << k) if (s & ((1 << k) - 1)) == (1 << k) - 1 else 0)
    check(pars == [0, 0, 0, 0] and perm_parity(ckx, r) == 1,
          "r = %d lines: NOT, CNOT, SWAP, Toffoli are even, C^%d NOT is odd (no ancilla: impossible)" % (r, k))

# ---------------------------------------------------------------- Part 3
# Functions of the k+1 variables (x_1..x_k, y) as truth tables (ints of 2^(k+1) bits).


def var_tt(i, nv):
    return sum(1 << z for z in range(1 << nv) if (z >> i) & 1)


def reduce_basis(vectors):
    """Canonical basis of the span: the reduced row echelon form
    (pivot = highest set bit; every pivot bit cleared from all other rows)."""
    rows = {}
    for v in vectors:
        while v:
            p = v.bit_length() - 1
            if p in rows:
                v ^= rows[p]
            else:
                rows[p] = v
                break
    for p in sorted(rows):
        for q in rows:
            if q != p and (rows[q] >> p) & 1:
                rows[q] ^= rows[p]
    return tuple(sorted(rows.values()))


def elements(basis):
    els = [0]
    for b in basis:
        els = els + [e ^ b for e in els]
    return els


def coords(basis):
    """Express elements as bit-vectors over the basis: dict element -> mask."""
    d = {0: 0}
    for i, b in enumerate(basis):
        for e, m in list(d.items()):
            d[e ^ b] = m | (1 << i)
    return d


def moves(state, one):
    """All states reachable in one relaxed move:
    H a subspace containing 1 with W = H + <v> (codimension 0 or 1),
    h1, h2 in H, W' = H + <v + h1*h2>."""
    basis = list(state)
    els = elements(basis)
    out = set()
    # codimension 0: H = W, any v in W (W' = W + <h1 h2>)
    for i, a in enumerate(els):
        for b in els[i:]:
            out.add(reduce_basis(basis + [a & b]))
    # codimension 1: H = kernel of a nonzero functional phi with phi(1) = 0
    cd = coords(basis)
    d = len(basis)
    one_mask = cd[one]
    for phi in range(1, 1 << d):
        if bin(phi & one_mask).count("1") & 1:
            continue
        H = [e for e in els if not (bin(cd[e] & phi).count("1") & 1)]
        v = next(e for e in els if bin(cd[e] & phi).count("1") & 1)
        Hb = reduce_basis(H)
        for i, a in enumerate(H):
            for b in H[i:]:
                out.add(reduce_basis(list(Hb) + [v ^ (a & b)]))
    return out


def compose_pi(f, k):
    """f o pi where pi(x, y) = (x, y + x_1...x_k); y is variable index k."""
    nv = k + 1
    full = (1 << k) - 1
    g = 0
    for z in range(1 << nv):
        zz = z ^ ((1 << k) if (z & full) == full else 0)
        if (f >> zz) & 1:
            g |= 1 << z
    return g


print("== Part 3: exhaustive search in the proof's state graph ==")
for k in (2, 3):
    nv = k + 1
    one = (1 << (1 << nv)) - 1
    xs = [var_tt(i, nv) for i in range(nv)]
    A = reduce_basis([one] + xs)
    m = 0
    for z in range(1 << nv):
        if (z & ((1 << k) - 1)) == (1 << k) - 1:
            m |= 1 << z
    target = reduce_basis([one] + xs[:k] + [xs[k] ^ m])
    F1 = moves(A, one)
    piF1 = {reduce_basis([compose_pi(f, k) for f in S]) for S in F1}
    check(reduce_basis([compose_pi(f, k) for f in A]) == target,
          "k = %d: A o pi is the target state span(1, x, y + x_1..x_k)" % k)
    if k == 2:
        check(target in F1, "k = 2: the target is one move from A (distance 1 = 2k-3)")
    else:
        check(target not in F1 and not (F1 & piF1),
              "k = 3: %d states at distance <= 1 from A, none at distance <= 1 from the target: "
              "distance >= 3 = 2k-3 for every number of ancillas" % len(F1))

print()
if FAIL:
    print("FAILED: %d check(s)" % len(FAIL))
    sys.exit(1)
print("ALL CHECKS PASSED")

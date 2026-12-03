#!/usr/bin/env python3
"""Border rank of det_n = per_n in characteristic 2.

Standard library only (Python 3.10+). All arithmetic is over F_2 or F_2[t].
  1. The degeneration: sum over c in {1, 1+t}^(n-1) of (e_1 + sum_{i>=2} c_i e_i)^{(x)n}
     equals t^(n-1) per_n + t^n Q, coefficient by coefficient, for n = 2..6.
  2. Rank-one sanity check: the flattening rank of random rank-one tensors (F_2-rational) is prod C(n-1, p).
     (The proof is the change-of-basis argument in README.md; this is only a sample.)
  3. The recursive Koszul flattening of per_n with p = (1, ..., n-2), contracted on factor n-1, output
     factor n: rank over F_2 by direct Gaussian elimination (n = 3, 4, 5), and by an independent
     weight-block elimination (n = 3, 4, 5, 6). Lower bound ceil(rank / prod C(n-1, p)).
python3 verify.py     (about half a minute)
"""
import itertools, random, sys
from collections import Counter, defaultdict
from math import comb, prod


def pmul(a, b):                      # product in F_2[t], polynomials as bitmasks
    out = 0
    while b:
        if b & 1: out ^= a
        a <<= 1; b >>= 1
    return out


def degeneration_ok(n):
    ok = True
    for idx in itertools.product(range(n), repeat=n):
        total = 0
        for c in itertools.product([1, 3], repeat=n - 1):   # 1 and 1+t
            term = 1
            for i in idx:
                if i >= 1: term = pmul(term, c[i - 1])
            total ^= term
        low = total & ((1 << (n - 1)) - 1)                  # coefficients of t^0..t^(n-2)
        lead = (total >> (n - 1)) & 1                       # coefficient of t^(n-1)
        if low != 0 or lead != (1 if len(set(idx)) == n else 0):
            ok = False
    return ok


def flattening_rows(n, tensor):
    """Lambda^{p_1}V (x) ... (x) Lambda^{p_{n-2}}V (x) V^* -> Lambda^{p_1+1}V (x) ... (x) Lambda^{p_{n-2}+1}V (x) V,
    a_1 (x) ... (x) a_n : (s_1, ..., s_{n-2}, alpha) -> alpha(a_{n-1}) (a_1 ^ s_1) (x) ... (x) (a_{n-2} ^ s_{n-2}) (x) a_n.
    Signs are irrelevant over F_2."""
    ps = list(range(1, n - 1))
    src_parts = [list(itertools.combinations(range(n), p)) for p in ps]
    dst_parts = [list(itertools.combinations(range(n), p + 1)) for p in ps]
    dst_index = [{s: i for i, s in enumerate(part)} for part in dst_parts]
    dims = [len(p) for p in dst_parts] + [n]
    rows = []
    for ss in itertools.product(*src_parts):
        for a in range(n):
            v = 0
            for idx in tensor:
                if idx[n - 2] != a: continue
                pos = 0; ok = True
                for i, s in enumerate(ss):
                    if idx[i] in s: ok = False; break
                    pos = pos * dims[i] + dst_index[i][tuple(sorted(s + (idx[i],)))]
                if ok:
                    v ^= 1 << (pos * n + idx[n - 1])
            rows.append(v)
    return rows


def rank_f2(rows):
    basis = {}; r = 0
    for v in rows:
        while v:
            h = v.bit_length() - 1
            if h in basis: v ^= basis[h]
            else: basis[h] = v; r += 1; break
    return r


def masks(n, p):
    return [sum(1 << x for x in c) for c in itertools.combinations(range(n), p)]


def weight(selected, n):
    return tuple(sum(s >> j & 1 for s in selected) for j in range(n))


def rank_by_weight_blocks(n):
    """Same flattening of per_n, built independently and eliminated block by block: every permutation
    term uses each coordinate once, so a source of weight w maps into output weight w + (1, ..., 1)."""
    out_sizes = Counter(); out = {}
    for ss in itertools.product(*(masks(n, p + 1) for p in range(1, n - 1))):
        counts = weight(ss, n)
        for j in range(n):
            w = tuple(c + (j == i) - 1 for i, c in enumerate(counts))
            out[(*ss, j)] = out_sizes[w]; out_sizes[w] += 1
    per = [[] for _ in range(n)]
    for pi in itertools.permutations(range(n)):
        per[pi[-2]].append((tuple(1 << i for i in pi[:-2]), pi[-1]))
    pivots = defaultdict(dict); nsrc = 0
    for ss in itertools.product(*(masks(n, p) for p in range(1, n - 1))):
        counts = weight(ss, n)
        for j in range(n):
            nsrc += 1
            w = tuple(c - (j == i) for i, c in enumerate(counts))
            vec = 0
            for add, last in per[j]:
                if any(a & s for a, s in zip(add, ss)): continue
                dest = tuple(a | s for a, s in zip(add, ss))
                vec ^= 1 << out[(*dest, last)]
            tab = pivots[w]
            while vec:
                low = vec & -vec
                if low in tab: vec ^= tab[low]
                else: tab[low] = vec; break
    return sum(map(len, pivots.values())), nsrc, sum(out_sizes.values())


def main():
    random.seed(1)
    ok = True
    for n in range(2, 7):
        d = degeneration_ok(n)
        print("n = %d: sum of %d rank-one tensors = t^%d per_%d + O(t^%d): %s" % (n, 2 ** (n - 1), n - 1, n, n, d))
        ok &= d
    expected = {3: 8, 4: 70, 5: 1426, 6: 70692}
    for n in range(3, 7):
        rho = prod(comb(n - 1, p) for p in range(1, n - 1))
        r_blocks, nsrc, ndst = rank_by_weight_blocks(n)
        line = "n = %d: flattening %d x %d, rank over F_2 = %d (weight blocks)" % (n, ndst, nsrc, r_blocks)
        ok &= r_blocks == expected[n]
        if n <= 5:
            per = {sg: 1 for sg in itertools.permutations(range(n))}
            r_direct = rank_f2(flattening_rows(n, per))
            line += ", %d (direct)" % r_direct
            ok &= r_direct == r_blocks
            ranks1 = set()
            for _ in range(5):
                vecs = []
                for _ in range(n):
                    while True:
                        v = [random.randint(0, 1) for _ in range(n)]
                        if any(v): break
                    vecs.append(v)
                t1 = {idx: 1 for idx in itertools.product(range(n), repeat=n) if all(vecs[j][idx[j]] for j in range(n))}
                ranks1.add(rank_f2(flattening_rows(n, t1)))
            line += "; rank-one samples %s, rho = %d" % (sorted(ranks1), rho)
            ok &= ranks1 == {rho}
        else:
            line += "; rho = %d" % rho
        line += "; border rank >= %d, <= %d" % (-(-r_blocks // rho), 2 ** (n - 1))
        print(line, flush=True)
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

"""Independent exhaustive check of one fixed circuit (Python 3 standard library)."""
from fractions import Fraction
from itertools import product


def circuit(x, branch=None):
    x1, x2, x3, x4 = x
    g = []
    def gate(a, b):
        if branch is None:
            v = a & b
        else:
            e1, e2 = branch[len(g)]
            v = ((1 ^ e2) & a) ^ ((1 ^ e1) & b) ^ ((1 ^ e1) & (1 ^ e2))
        g.append(v)
    gate(x2, x1 ^ x2 ^ x3 ^ x4)
    gate(x1 ^ 1, x4 ^ 1)
    gate(x1 ^ x4 ^ 1, x1 ^ x3 ^ x4 ^ 1)
    gate(x1 ^ x4 ^ g[0] ^ g[1] ^ 1, g[1] ^ g[2] ^ 1)
    gate(x1 ^ x4 ^ g[0] ^ g[1] ^ g[2], x3 ^ g[0] ^ 1)
    a, b = g[0] ^ g[1] ^ g[2], g[3] ^ g[4]
    return a, b, a ^ b

inputs = [tuple((i >> j) & 1 for j in range(4)) for i in range(16)]
truth = [circuit(x) for x in inputs]
degrees = []
for k in range(3):
    coeff = [row[k] for row in truth]
    for bit in range(4):
        for mask in range(16):
            if mask & (1 << bit):
                coeff[mask] ^= coeff[mask ^ (1 << bit)]
    degrees.append(max((mask.bit_count() for mask in range(16) if coeff[mask]), default=0))
totals = [0, 0, 0]
for x, actual in zip(inputs, truth):
    for bits in product((0, 1), repeat=10):
        branch = tuple((bits[2*j], bits[2*j+1]) for j in range(5))
        linear = circuit(x, branch)
        for k in range(3):
            totals[k] += 1 if actual[k] == linear[k] else -1
bias = [Fraction(t, 16 * 4**5) for t in totals]
p = bias[0] * bias[1] * bias[2]
print('ANF degrees:', *degrees)
print('signed sums:', *totals)
print('average biases:', ', '.join(map(str, bias)))
print('product:', p, '<', Fraction(1, 4**5), '=', p < Fraction(1, 4**5))
assert all(d <= 2 for d in degrees)
assert bias == [Fraction(1, 8), Fraction(9, 128), Fraction(27, 256)]
assert p == Fraction(243, 256 * 4**5) and p < Fraction(1, 4**5)
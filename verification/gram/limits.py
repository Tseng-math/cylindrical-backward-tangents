#!/usr/bin/env python3
"""Independent exact checks on constants, precision budgets and machine ranges."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial, gcd, prod

if not __debug__:
    raise RuntimeError('Run with assertions enabled.')

moduli = [2**61 - b for b in (1, 31, 45)]
den = 3072 * 5 * 10**7 * factorial(16)
assert all(gcd(p, q) == 1 for p, q in combinations(moduli, 2))
assert all(gcd(p, den) == 1 for p in moduli)
assert 2 * den * 10**12 < prod(moduli)
assert den * 2**23 < 2**128  # join.cpp, one half of the 46-bit shift
for b, p in zip((1, 31, 45), moduli):
    # Bounds after each high-to-low limb fold in arith.h.
    v = 2**61 - 1 + ((p - 1)**2 >> 61) * b
    assert v < 2**128
    assert 2**61 - 1 + (v >> 61) * b < 2*p

assert comb(20, 4) == 4845 and comb(19, 3) == 969
assert 969 * 11 * 3 * 6 * 15 == 2877930
assert 969 * (6 + 9*3*6 + 1) * 15 == 2456415
for n in range(2, 17):
    assert Q(comb(16, n), 16 * comb(14, n - 2)) == Q(15, n * (n - 1))
    assert 15 * comb(16, n) * 424 * 2**46 + comb(16, n)*n*(n - 1) < 2**127

initial = Q(15, 4) + Q(3, 2) + 14
assert initial == Q(77, 4)
assert 424 * Q(15, 2) + (initial + 128) * Q(1, 2**46) < 3181
raw = 3181 * 2**46
shape = 9 * 2**59
assert 4 * raw < 2**63  # radial interpolation
assert 24 * raw < 2**63 and shape < 2**63
assert max(raw, shape) * 2**16 < 2**127  # largest subdivision sum
# Mean and derivative products, with the temporary factors 3 and 4
# in the correction numerators. A conservative bound covers every partial sum.
assert (4 * 9 + 24 * 4 * 3) * raw * 2**59 + 2**64 < 2**127
assert 4 * (4 * 9 + 24 * 3) * 4 * 3181 * 2**40 < 2**63


def budget(a, b):
    return (Q(108, 64) * (initial + a)
            + Q(28 * 3181, 2**19) * (Q(1, 2) + b) + Q(501, 1000))


assert budget(0, 0) < 34
assert 14 * budget(0, 0) + 8 < 1024
assert 14 * budget(128, 192) + 8 < 4096
assert (1 + 33) * 2**56 < 2**63
assert 33**2 * 96 * (120 * 2**47)**2 + 33 * 2**116 < 2**127
print('Moduli, counts, precision budgets and integer bounds verified.')

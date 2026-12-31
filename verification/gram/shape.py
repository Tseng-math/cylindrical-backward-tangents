#!/usr/bin/env python3
"""Exact angular Bernstein factors, with nearest-even dyadic output."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path

DEGREE = 10
BITS = 59


def axis(a, b, c):
    """Scalar part and coefficients of the two traceless rank-one terms."""
    return [(a + b + 2*c)/4, a - c, b - c, Q(0)]


def curvature(k, u, w, B):
    """Components for the two-form diagonal (k,u,u,w,w,B)."""
    a, b, c = k + 2*u, k + 2*w, B + u + w
    return [(k + B + 2*(u + w))/6, (a - c)/2, (b - c)/2, (k + B - u - w)/2]


def factors(r, v, h):
    # r denotes z^2. The four sectional terms below have absorbed one D.
    R = Q(1 - r)
    D = 2 + R
    m = R + v*(D/3 - R)
    k = R*m*h[1]/2
    u = R*m*(1 + h[2])/4
    w = R*m*(1 - h[2])/4
    B = R*D/2 - k - 2*u - 2*w
    a, b, c = k + 2*u, k + 2*w, B + u + w
    assert a + b + 2*c == R*D
    return (
        [D*D, D*(a - c), D*(b - c), D*(k + B - u - w)/2]
        + axis(a*a, b*b, c*c)
        + axis(k*b + 2*u*c, k*a + 2*w*c, u*a + w*b + B*c)
        + axis(R*D*a, R*D*b, R*D*c)
        + curvature(k*(a + b), u*(a + c), w*(b + c), B*2*c)
        + curvature(a*b, a*c, b*c, c*c)
    )


def middle(left, mid, right):
    return [2*x - (a + b)/2 for a, x, b in zip(left, mid, right)]


def interval(r, n, h):
    if n != 1:
        return factors(r, Q(n, 2), h)
    return middle(*(factors(r, Q(i, 2), h) for i in range(3)))


def simplex(r, n, i, j):
    vertices = [[Q(a == b) for a in range(3)] for b in range(3)]
    if i == j:
        return interval(r, n, vertices[i])
    h = [(x + y)/2 for x, y in zip(vertices[i], vertices[j])]
    return middle(interval(r, n, vertices[i]), interval(r, n, h),
                  interval(r, n, vertices[j]))


def powers(values):
    """Interpolate at integers starting at zero in the variable r."""
    y = list(values)
    for i in range(1, len(y)):
        for j in range(len(y) - 1, i - 1, -1):
            y[j] = (y[j] - y[j - 1])/i
    for i in range(len(y) - 2, 0, -1):
        for j in range(i, len(y) - 1):
            y[j] -= i*y[j + 1]
    for x, val in enumerate(values):
        assert sum(c*x**j for j, c in enumerate(y)) == val
    return y


def bernstein(poly, power, index, boost):
    # The redundant z^5,z^6 slots (and responses z^3,z^4) have
    # identically zero stored multipliers. They need no angular factor.
    ans = Q(0)
    for i, val in enumerate(poly):
        if val:
            k = 2*i + power + boost
            assert k <= DEGREE
            ans += val*Q(comb(index, k), comb(DEGREE, k))
    return ans*Q(4, 5)**boost


def initializer(items):
    if isinstance(items, list):
        return '{' + ','.join(map(initializer, items)) + '}'
    assert isinstance(items, Q)
    rounded = round(items * 2**BITS)
    assert abs(rounded) < 2**63
    return str(rounded) + 'LL'


def main():
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled.")
    rows = []
    peaks = [Q(0), Q(0)]
    for boost in range(3):
        for n in range(3):
            for i, j in combinations_with_replacement(range(3), 2):
                c = [powers(y) for y in zip(*(simplex(r, n, i, j) for r in range(5)))]
                for z in range(DEGREE + 1):
                    H = [[[bernstein(c[l], 2*k + odd, z, boost)
                           if 2*k + odd <= 4 - 2*(l > 0) else Q(0)
                           for k in range(4)] for odd in (0, 1)] for l in range(4)]
                    U = [[bernstein(c[4 + 4*l + k], 0, z, boost)
                          for k in range(4)] for l in range(5)]
                    for group, vectors in enumerate([H[0], H[1] + H[2] + H[3] + U]):
                        peaks[group] = max(peaks[group], *(abs(x) for v in vectors for x in v))
                    rows.append(initializer([H, U]))
    assert len(rows) == 594 and peaks[0] <= 9 and peaks[1] <= 3
    for start in (0, 198, 396):
        for i in range(18):
            assert rows[start + i*11] == rows[start + (i % 6)*11]
            assert rows[start + i*11 + 10] == rows[start + 10]
    Path('shape.inc').write_text(',\n'.join(rows[:198]) + '\n')
    Path('boost.inc').write_text(',\n'.join(rows[198:]) + '\n')
    print('Angular factors: 594 rows. Maxima (mean, other) =', *peaks)


if __name__ == '__main__':
    main()

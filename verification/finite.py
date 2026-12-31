#!/usr/bin/env python3
"""Exact FIK angular reduction and determinant certificates.

The ring is Z[sqrt(2)]. Degree bounds give finite interpolation grids.
Complex frame tensors are represented by their real and imaginary parts.
"""

from itertools import product
from math import factorial


def require(condition, context):
    if not condition:
        raise ArithmeticError(context)


class Quad:
    """a + b sqrt(2), with arbitrary-precision integer coefficients."""

    def __init__(self, a, b=0):
        require(type(a) is int and type(b) is int, (a, b))
        self.a, self.b = a, b

    def __repr__(self):
        return f"({self.a},{self.b})"

    def __eq__(self, other):
        return (self-other).a == (self-other).b == 0

    def __neg__(self):
        return Quad(-self.a, -self.b)

    def __add__(self, x):
        if type(x) is int:
            return Quad(self.a+x, self.b)
        return Quad(self.a+x.a, self.b+x.b)

    __radd__ = __add__

    def __sub__(self, x):
        return self+(-x)

    def __rsub__(self, x):
        return -self+x

    def __mul__(self, x):
        if type(x) is int:
            return Quad(x*self.a, x*self.b)
        return Quad(self.a*x.a+2*self.b*x.b, self.a*x.b+self.b*x.a)

    __rmul__ = __mul__

    def __pow__(self, n):
        require(type(n) is int and n >= 0, n)
        value = Quad(1)
        for _ in range(n):
            value *= self
        return value

    def divide(self, d):
        require(self.a % d == self.b % d == 0, (self, d))
        return Quad(self.a//d, self.b//d)

    def sign(self):
        a, b = self.a, self.b
        if a*b < 0:
            require(a*a != 2*b*b, self)
            a = a if a*a > 2*b*b else b
        else:
            a += b
        return (a > 0) - (a < 0)


def interpolate(values):
    """Convert Newton forward differences at 0,1,... to monomials."""
    out = [Quad(0)]*len(values)
    basis = [1]
    for k in range(len(out)):
        factor = values[0].divide(factorial(k))
        for i, c in enumerate(basis):
            out[i] += c*factor
        basis = [a-k*b for a, b in zip([0]+basis, basis+[0])]
        values = [b-a for a, b in zip(values, values[1:])]
    return out


class Chart:
    """Scaled entries at x=U/V. The common multiplier is K = X G_*."""

    def __init__(self, U, V):
        root = Quad(0, 1)
        self.X = 2*U**2
        self.G = root*(U-V)*(U+(root-1)*V)
        self.u = (2-root)*U**2
        self.z = 2*(root-1)*U*V
        self.e = (2-root)*V**2
        self.d = self.z+2*self.e
        self.K = self.X*self.G
        require(self.G+self.z+self.e+self.u == self.X, 'G identity')

    def diagonal(self, name, m):
        """K times the diagonal minus K(D-m^2), m the actual weight."""
        X, g, d = self.X, self.G, self.d
        if name == 'T':
            return (m*X)**2 - 4*self.u*g
        if name == 'Z':
            return self.diagonal('T', m) + 8*(g-d)*g
        if name == 'W':
            return ((m-2)*X-d)**2 + 4*(d+g)*g
        if name == 'B':
            return ((m+2)*X-2*g-d)**2 + 8*(g-d)*g
        if name == 'A':
            return (m*X-2*g-2*d)**2 + (8*self.e+4*g)*g
        if name == 'C':
            return ((m+4)*X-2*g)**2 + (8*X-4*g)*g
        raise ValueError(name)

    def determinant(self, sector, j, m):
        D = j*(j+2)

        def diag(name, weight):
            return self.diagonal(name, weight)+self.K*(D-weight**2)

        center = diag('Z' if sector == 'H' else 'B', m)
        if (sector, j, m) in (('H', 2, 0), ('A', 1, -1)):
            center += 6*self.K
        leaves = []
        if sector == 'H':
            leaves.append((diag('T', m), 16*(self.u+self.z)**2*self.G**2))
        for s in (1, -1):
            k = m+2*s
            if abs(k) <= j:
                a = diag('W', s*k) if sector == 'H' else diag('A' if s == 1 else 'C', k)
                leaves.append((a, 8*(D-m*k)*self.X*self.G**3))

        # Only a transposition with the central index can occur in a
        # nonidentity term of the permutation expansion.
        def others(skip):
            p = Quad(1)
            for i, (a, _) in enumerate(leaves):
                if i != skip:
                    p *= a
            return p

        det = center*others(None)-sum(b*others(i) for i, (_, b) in enumerate(leaves))
        return 1+len(leaves), det


# Matrices have row-major entries. Complex tensors are (real, imaginary).
indices = range(4)
pairs = tuple(product(indices, repeat=2))


def matrix(f):
    return tuple(f(i, j) for i, j in pairs)


def add(*terms):
    return tuple(map(sum, zip(*terms)))


def scale(s, h):
    return tuple(s*x for x in h)


def rotation(a, b, h):
    # [K_ab,h] for symmetric h and K_ab e_a = e_b.
    def row(i, j):
        return h[4*a+j] if i == b else -h[4*b+j] if i == a else 0
    return matrix(lambda i, j: row(i, j)+row(j, i))


def basis():
    # Unnormalized tensors, using a_0 = (1,i,0,0), a_1 = (0,0,1,i).
    zero = (0,)*16
    identity = matrix(lambda i, j: int(i == j))
    z = matrix(lambda i, j: (1 if i < 2 else -1)*int(i == j))

    def tensor(a, b, s):
        def sym(i, j, k, l):
            return int((i, j) == (k, l))+int(a != b and (j, i) == (k, l))
        re = matrix(lambda i, j: sym(i, j, a, b)-s*sym(i, j, a+1, b+1))
        im = matrix(lambda i, j: sym(i, j, a+1, b)+s*sym(i, j, a, b+1))
        return re, im

    return {'T': (identity, zero), 'Z': (z, zero), 'W': tensor(0, 2, -1),
            'B': tensor(0, 2, 1), 'A': tensor(0, 0, 1), 'C': tensor(2, 2, 1)}


def horizontal(i, h):
    if i == 2:
        return add(rotation(0, 2, h), rotation(1, 3, h))
    return add(rotation(0, 3, h), scale(-1, rotation(1, 2, h)))


def curvature_components(ch):
    # 4 x X R_ijkl. Include all contributions by pair symmetries.
    R = {}

    def put(i, j, k, l, value):
        for a, b, s in ((i, j, 1), (j, i, -1)):
            for c, d, r in ((k, l, 1), (l, k, -1)):
                R[a, b, c, d] = R[c, d, a, b] = (s*r)*value

    put(0, 1, 0, 1, 4*ch.e)
    put(2, 3, 2, 3, 4*(ch.X-ch.G))
    for i, k in product(range(2), (2, 3)):
        put(i, k, i, k, -ch.d)
    put(0, 2, 1, 3, -ch.d)
    put(0, 3, 1, 2, ch.d)
    put(0, 1, 2, 3, -2*ch.d)
    return R


def connection(x, ch):
    """Recover 4 x G X^2 R from the connection and the frame brackets.

    X=2x^2. The connection matrices and brackets are scaled by 2 sqrt(xG) X.
    Every identity below is polynomial of degree at most four in x.
    """
    X, g, d = ch.X, ch.G, ch.d
    alpha = Quad(0, 1)

    def skew(a, b):
        return matrix(lambda i, j: int((i, j) == (b, a))-int((i, j) == (a, b)))

    k2 = add(skew(0, 2), skew(1, 3))
    k3 = add(skew(0, 3), skew(2, 1))
    O = [(0,)*16, add(scale(g+d, skew(0, 1)), scale(g-2*X, skew(2, 3))),
         scale(g, k2), scale(g, k3)]
    # D_i = X x d(O_i/X)/dx, using x d(d/X)/dx = -(z+4e)/X.
    D = [(0,)*16, add(scale(d-ch.z-4*ch.e, skew(0, 1)), scale(d, skew(2, 3))),
         scale(d, k2), scale(d, k3)]
    bracket = {}
    for i, j, k, c in [(0, 1, 1, -g-d), (0, 2, 2, -g), (0, 3, 3, -g),
                       (1, 2, 3, -2*X), (2, 3, 1, -2*g), (3, 1, 2, -2*X)]:
        bracket[i, j, k] = c
        bracket[j, i, k] = -c
    R = curvature_components(ch)
    for i, j in pairs:
        for k in indices:
            require(O[i][4*k+j]-O[j][4*k+i] == bracket.get((i, j, k), 0),
                    ('torsion', i, j, k))
        for k, l in pairs:
            val = sum(O[i][4*k+t]*O[j][4*t+l]-O[j][4*k+t]*O[i][4*t+l]
                      - bracket.get((i, j, t), 0)*O[t][4*k+l] for t in indices)
            if i == 0:
                val += 2*g*D[j][4*k+l]-(g+d)*O[j][4*k+l]
            if j == 0:
                val -= 2*g*D[i][4*k+l]-(g+d)*O[i][4*k+l]
            require(val == g*R.get((i, j, k, l), 0), ('curvature', i, j, k, l))
        ric = sum(R.get((i, k, j, k), 0) for k in indices)
        hess = 2*x*alpha*(g+d if i < 2 else g)*int(i == j)
        require(ric+hess == 2*x*X*int(i == j), ('shrinker', i, j))
    require(2*g+d-alpha*x*g == (2-x)*X, 'radial drift')
    # Substitute b'/b=1/(2xG) in the first spherical eigenfunction
    # equation, then multiply by 4xGX.
    require(-2*(g+d)+X+2*(2-x)*X-(2*g+X)+2*alpha*x*g == 0, 'first harmonics')


def angular(ch):
    X, g, d = ch.X, ch.G, ch.d
    R = curvature_components(ch)
    b = basis()

    def rm(h):
        return matrix(lambda i, j: sum(R.get((i, k, j, l), 0)*h[4*k+l] for k, l in pairs))

    def hopf(h):
        return add(scale(g+d, rotation(0, 1, h)), scale(g-2*X, rotation(2, 3, h)))

    def action(h, partner, m):
        return add(scale(-1, hopf(hopf(h))), scale((m*X)**2, h),
                   scale(2*m*X, hopf(partner)), scale(-2*g, rm(h)),
                   *(scale(-g**2, horizontal(i, horizontal(i, h))) for i in (2, 3)))

    for name, (re, im) in b.items():
        for m in (-1, 0, 1):  # degree at most 2 in m
            for h, partner, n in ((re, im, 0), (im, scale(-1, re), 1)):
                rhs = scale(ch.diagonal(name, m), h)
                if name in ('T', 'Z'):
                    rhs = add(rhs, scale(4*(ch.u+ch.z)*g, b['Z' if name == 'T' else 'T'][n]))
                require(action(h, partner, m) == rhs, ('angular', name, m, n))


def shifts():
    # The two cross terms use K_2 minus/plus i K_3. Check every column,
    # including absence of other couplings. The second anti-Hermitian
    # sector follows by complex conjugation and reversal of weights.
    b = basis()
    ext = dict(b, w=(b['W'][0], scale(-1, b['W'][1])))
    edges = {('Z', 1): ('W', 2), ('Z', -1): ('w', 2),
             ('B', 1): ('A', -4), ('B', -1): ('C', 4)}

    def norm(h):
        return sum(x*x for row in h for x in row)

    for (name, s), (target, c) in list(edges.items()):
        den, num = norm(ext[name]), norm(ext[target])
        require(c*c*num == 8*den and (c*num) % den == 0, ('weight', name, s))
        edges[target, -s] = (name, -c*num//den)
    for name, (re, im) in ext.items():
        for s in (1, -1):
            val = (add(horizontal(2, re), scale(s, horizontal(3, im))),
                   add(horizontal(2, im), scale(-s, horizontal(3, re))))
            dest, c = edges.get((name, s), ('T', 0))
            require(val == tuple(scale(c, h) for h in ext[dest]), ('shift', name, s))


def determinants():
    expected = {('A', 0, 0): (1, 0), ('H', 1, -1): (3, 0),
                ('A', 1, -1): (2, 2), ('A', 1, 1): (2, 0),
                ('H', 2, -2): (3, 0), ('H', 2, 0): (4, 2),
                ('A', 2, -2): (2, 0), ('A', 2, 0): (3, 1),
                ('A', 2, 2): (2, 0)}
    charts = [lambda t: Chart(3+4*t, 3+3*t), lambda t: Chart(4+t, 3)]
    count = coefficients = zeros = 0
    for j in range(3):
        for sector in ('A', 'H'):
            if sector == 'H' and j == 0:
                continue
            for m in range(-j, j+1, 2):
                key = (sector, j, -abs(m) if sector == 'H' else m)
                size, initial = expected[key]
                for i, chart in enumerate(charts):
                    values = []
                    for t in range(4*size+1):
                        n, p = chart(t).determinant(sector, j, m)
                        require(n == size, (key, n))
                        if sector == 'H':
                            require(chart(t).determinant(sector, j, -m) == (n, p), (j, m))
                        values.append(p)
                    z = initial if i == 0 else 0
                    coeffs = interpolate(values)
                    require([a.sign() for a in coeffs] == [0]*z+[1]*(4*n+1-z), (key, m, i))
                    count += 1
                    coefficients += len(coeffs)
                    zeros += z
    p = interpolate([Chart(1+t, 1).determinant('A', 0, 0)[1] for t in range(5)])
    require(p == [Quad(4), Quad(-8, -8), Quad(124, -80), Quad(32, 8),
                  Quad(40, -16)], 'A00')
    print(f'FIK: {count} determinant tests (including reflected weights), '
          f'{coefficients-zeros} positive and {zeros} zero coefficients.')


if __name__ == '__main__':
    # After scaling, the constant-weight entries have degree <=4 in x.
    for x in range(2, 7):
        connection(x, Chart(x, 1))
        angular(Chart(x, 1))
    print('FIK frame brackets, curvature, shrinker and radial equations verified.')
    shifts()
    print('FIK angular identities and all weight shifts verified.')
    determinants()

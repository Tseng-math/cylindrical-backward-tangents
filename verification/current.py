#!/usr/bin/env python3
"""An exact component check of the weighted Jacobian current identity.

Use free algebraic curvature, symmetric map Hessian and target gradient.
The only inverses are those of the four diagonal entries of dF. The
Bianchi and Codazzi equations are imposed algebraically. Multiply the
calculation by 18 to work over the integers.
"""

from itertools import product


I = range(4)
PAIRS = tuple(product(I, repeat=2))
TRIPLES = tuple(product(I, repeat=3))
UNIT = (0, 0, 0, 0)


class Polynomial:
    """A Laurent monomial consists of four signed powers and a sorted word."""
    def __init__(self, terms):
        self.terms = terms

    def __add__(self, b):
        if isinstance(b, int):
            if not b:
                return self
            b = Polynomial({UNIT: b})
        out = self.terms.copy()
        for key, value in b.terms.items():
            v = out.get(key, 0) + value
            if v:
                out[key] = v
            else:
                out.pop(key, None)
        return Polynomial(out)

    __radd__ = __add__

    def __neg__(self):
        return Polynomial({k: -v for k, v in self.terms.items()})

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if isinstance(b, int):
            return Polynomial({k: b*v for k, v in self.terms.items()} if b else {})
        out = {}
        for u, c in self.terms.items():
            for v, d in b.terms.items():
                key = (u[0]+v[0], u[1]+v[1], u[2]+v[2], u[3]+v[3],
                       *sorted(u[4:]+v[4:]))
                out[key] = out.get(key, 0) + c*d
        return Polynomial({k: v for k, v in out.items() if v})

    __rmul__ = __mul__


def symbol(name, *indices):
    return Polynomial({UNIT+((name, *indices),): 1})


def check_zero(p, name):
    if isinstance(p, int):
        if p:
            raise ArithmeticError((name, p))
    elif p.terms:
        raise ArithmeticError((name, len(p.terms), next(iter(p.terms.items()))))


def curvature(a, b, c, d):
    """Free symmetric form on two-forms modulo the single Bianchi relation."""
    if a == b or c == d:
        return 0
    if a > b:
        return -curvature(b, a, c, d)
    if c > d:
        return -curvature(a, b, d, c)
    if (a, b) > (c, d):
        return curvature(c, d, a, b)
    if (a, b, c, d) == (0, 3, 1, 2):
        return curvature(0, 2, 1, 3) - curvature(0, 1, 2, 3)
    return symbol('K', a, b, c, d)


def vec(fn):
    return [fn(i) for i in I]


def mat(fn):
    return vec(lambda i: vec(lambda j: fn(i, j)))


def cube(fn):
    return vec(lambda i: mat(lambda j, k: fn(i, j, k)))


def dot(x, y):
    return sum(x[i]*y[i] for i in I)


def mv(a, x):
    return vec(lambda i: dot(a[i], x))


def contract(a, x, y):
    return sum(x[i]*a[i][j]*y[j] for i, j in PAIRS
               if x[i] != 0 and a[i][j] != 0 and y[j] != 0)


def C(g, h, a, b, c, d):
    def term(x, y):
        return (contract(g, x, c)*contract(h, y, d)
                + contract(g, x, d)*contract(h, y, c))
    return term(a, b) - term(b, a)


def target_jet(r, Y):
    """Return 18 times nabla Ric. Its free part is symmetric and trace free."""
    T = cube(lambda a, b, c: symbol('T', *sorted((a, b, c))))
    rY = mv(r, Y)
    remove = vec(lambda a: 3*sum(T[i][i][a] for i in I) + 4*rY[a])

    def component(a, b, c):
        return (18*T[a][b][c] - (a == b)*remove[c] - (b == c)*remove[a]
                - (a == c)*remove[b]
                + 6*sum((curvature(a, b, c, j)+curvature(a, c, b, j))*Y[j] for j in I))

    U = cube(component)
    for a, b, c in TRIPLES:
        check_zero(U[a][b][c]-U[a][c][b], 'symmetry')
        check_zero(U[a][b][c]-U[b][a][c]
                   - 18*sum(curvature(a, b, c, j)*Y[j] for j in I), 'Codazzi')
    for a in I:
        check_zero(sum(U[i][i][a] for i in I) + 18*rY[a], 'contracted Bianchi')
    return U


def verify():
    def power(i, n):
        return Polynomial({tuple(n if j == i else 0 for j in I): 1})

    l = vec(lambda i: power(i, 1))
    inv = vec(lambda i: power(i, -1))
    m = vec(lambda i: power(i, 2))
    s = vec(lambda i: 1-m[i])
    L = mat(lambda i, a: l[i] if i == a else 0)
    G = mat(lambda a, b: power(a, -2) if a == b else 0)
    K = curvature
    r = mat(lambda a, b: sum(K(a, c, b, c) for c in I))
    E = mat(lambda a, b: sum(s[c]*K(a, c, b, c) for c in I))
    A = cube(lambda i, j, a: symbol('A', min(i, j), max(i, j), a))
    Y = vec(lambda a: symbol('Y', a))
    U = target_jet(r, Y)
    # tr A = Y - LX eliminates X, without restricting Y or A.
    X = vec(lambda a: inv[a]*(Y[a]-sum(A[i][i][a] for i in I)))
    H = cube(lambda i, a, j: inv[a]*A[i][j][a])
    W = vec(lambda i: sum(H[i][j][j] for j in I))
    u = vec(lambda i: W[i] + inv[i]*Y[i] - X[i])
    D = sum(r[i][i]*s[i] for i in I)
    N = mat(lambda i, j: l[i]*l[j]*r[i][j])
    v = vec(lambda i: sum(l[j]*r[j][a]*A[i][j][a] for j, a in PAIRS))
    n = vec(lambda a: inv[a]*sum(N[i][j]*A[i][j][a] for i, j in PAIRS))
    w = vec(lambda i: inv[i]*sum((E[i][b]+r[i][b]*s[b])*Y[b] for b in I))
    dS = cube(lambda i, b, c: -l[b]*A[i][b][c]-l[c]*A[i][c][b])
    dG = cube(lambda i, b, c: G[b][b]*dS[i][b][c]*G[c][c])
    dr = cube(lambda i, b, c: l[i]*U[i][b][c])  # scaled by 18
    dV = vec(lambda i: l[i]*Y[i]-X[i])
    B = vec(lambda i: sum(C(G, r, L[i], L[j], L[k], A[j][k]) for j, k in PAIRS))
    c = vec(lambda i: -2*v[i]+B[i]-D*u[i]+w[i])
    for i in I:
        check_zero(c[i]-(-v[i]+n[i]-dot(N[i], u)-D*u[i]+w[i]), 'cofactor vector')

    # Weighted divergence divided by P. The first differentiated slot of B
    # includes the weight. Commuting the last slot removes source curvature.
    rAA = sum(contract(r, A[i][j], A[i][j]) for i, j in PAIRS)
    first = -2*rAA - 2*sum(r[a][b]*m[b]*E[b][a] for a, b in PAIRS)
    first += sum(C(G, r, Y, L[j], L[k], A[j][k]) for j, k in PAIRS)
    first += sum(C(G, r, L[i], A[i][j], L[k], A[j][k])
                 + C(G, r, L[i], L[j], A[i][k], A[j][k])
                 + C(dG[i], r, L[i], L[j], L[k], A[j][k])
                 for i, j, k in TRIPLES)
    basis = mat(lambda i, j: int(i == j))
    twice_last = sum(C(G, r, basis[a], basis[b], basis[j], basis[d])
                     * m[a]*m[b]*m[j]*K(d, j, a, b)
                     for a, b, j, d in product(I, repeat=4))
    deriv = sum(dr[i][a][b]*dS[i][a][b] for i, a, b in TRIPLES)
    deriv += sum(C(G, dr[i], L[i], L[j], L[k], A[j][k])
                 for i, j, k in TRIPLES)
    dD = vec(lambda i: sum(dr[i][b][b]*s[b] for b in I)
             + 18*sum(r[a][b]*dS[i][a][b] for a, b in PAIRS))

    # Use Piola, the weighted Bianchi identities and both steady normalizations.
    hs = sum(H[i][a][j]*H[i][j][a] for i, a, j in TRIPLES)
    div_u = (D - hs + 2*dot(W, W) - dot(Y, Y) - 2*dot(W, X)
             + sum((W[i]+X[i])*inv[i]*Y[i] for i in I))
    div_w = sum((E[a][b]+r[a][b]*s[b])*r[b][a] for a, b in PAIRS)
    div_w += sum((W[i]+X[i]-l[i]*Y[i])*w[i] for i in I)
    piola_ds = sum(inv[i]*sum(K(i, b, a, j)*Y[a] for a in I)*dS[i][b][j]
                   for i, b, j in TRIPLES)
    piola_ds += sum(inv[i]*r[i][b]*Y[j]*dS[i][b][j] for i, b, j in TRIPLES)
    direct = (18*(first + 2*dot(W, vec(lambda i: c[i]+D*u[i]-w[i]))
                  - D*div_u + div_w + piola_ds) + 9*twice_last
              + deriv - dot(u, dD))

    # Compare with the collected scalar, A and B expressions in the lemma.
    scalar = (sum(r[i][j]*s[j]*E[i][j]+s[i]*s[j]*r[i][j]*r[j][i]
                  for i, j in PAIRS) - D*D)
    f = -rAA + 2*dot(u, v)
    f += sum(2*W[i]*(-v[i]+n[i]-dot(N[i], u))
             + (X[i]-W[i])*(v[i]+n[i]) for i in I)
    f += sum(N[i][k]*H[i][a][j]*(2*H[a][k][j]+H[k][j][a])
             for i, k, a, j in product(I, repeat=4))
    f -= D*(-dot(Y, Y) + sum(u[i]*(X[i]+W[i])+(X[i]-W[i])*(X[i]-W[i])
                            for i in I) - hs)
    g = sum(l[i]*u[i]*dot(E[i], Y)+w[i]*(W[i]-dV[i]) for i in I)
    g += sum(l[i]*l[j]*K(a, i, j, b)*Y[b]*A[i][j][a]
             for i, j, a, b in product(I, repeat=4))
    g += sum(inv[i]*K(i, b, a, j)*Y[a]*dS[i][b][j]
             for i, b, j, a in product(I, repeat=4))
    g += sum(inv[i]*r[i][b]*Y[j]*dS[i][b][j] for i, b, j in TRIPLES)
    check_zero(direct-18*(scalar+f+g), 'weighted divergence')
    print('PASS  weighted Jacobian current,', len(direct.terms), 'Laurent monomials')


if __name__ == '__main__':
    verify()

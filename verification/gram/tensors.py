#!/usr/bin/env python3
"""Compare the scalar divergence formulas with compressed-array evaluations.

These exact regression checks use rational jets and non-aligned principal
frames. They exercise the reconstruction and both coordinate changes.
The exhaustive positivity proof is separate.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import sys

I = range(4)
PAIRS = list(combinations(I, 2))
ZERO = (0, 0, 0, 0)


class Jet:
    """A scalar with four directional derivatives."""
    def __init__(self, value, grad=ZERO):
        self.value = value
        self.grad = tuple(grad)

    def __add__(self, other):
        y = jet(other)
        return Jet(self.value + y.value, (x + z for x, z in zip(self.grad, y.grad)))

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.value, (-x for x in self.grad))

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        y = jet(other)
        return Jet(self.value*y.value,
                   (x*y.value + self.value*z for x, z in zip(self.grad, y.grad)))

    __rmul__ = __mul__


def jet(x):
    return x if isinstance(x, Jet) else Jet(x)


def vec(fn):
    return [fn(i) for i in I]


def matrix(fn):
    return [[fn(i, j) for j in I] for i in I]


def diag(values):
    return matrix(lambda i, j: values[i] if i == j else 0)


ID = diag([1]*4)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def norm2(x):
    return dot(x, x)


def inner(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def mv(a, x):
    return [dot(row, x) for row in a]


def mm(a, b):
    return matrix(lambda i, j: sum(a[i][k]*b[k][j] for k in I))


def msum(*args):
    return matrix(lambda i, j: sum(c*a[i][j] for c, a in args))


def value(a):
    return matrix(lambda i, j: jet(a[i][j]).value)


def derivative(a, direction):
    return matrix(lambda i, j: jet(a[i][j]).grad[direction])


def wedge(p, q):
    return [p[i]*q[j] - p[j]*q[i] for i, j in PAIRS]


def sample(tag, trial):
    z = Q(1, 2)
    R = 1 - z*z
    D0 = 2 + R
    rho = Q(5, 8) if tag == "midpoint" else Q(1, 4)
    l = vec(lambda i: 1 - rho*Q(4 - i, 4))
    lam = [x*x for x in l]
    P = lam[0]*lam[1]*lam[2]*lam[3]
    # A Householder frame, followed by a rotation of the horizontal vector.
    h = [[1, -2, 3, -4], [4, 7, -2, 1], [-2, 1, 1, 3]][trial]
    basis = matrix(lambda i, j: ID[i][j] - Q(2*h[i]*h[j], norm2(h)))
    assert mm(basis, basis) == ID
    p, q = basis[:2]
    Y0 = [(3*a + 4*b)/5 for a, b in zip(p, q)]
    Y = [z*y for y in Y0]
    X = [Q(x, 11) for x in [[2, -4, 3, 1], [-2, 1, 5, 6], [1, -2, 5, 7]][trial]]
    assert norm2(X) <= norm2(Y0) == 1
    # v = 3/4 and (h0,h1,h2) = (1/4,1/4,1/2).
    m = (R/D0 + 1)/4
    principal = [R*x/2 for x in (m/4, 3*m/4, 3*m/4, m/4, m/4, 1 - 9*m/4)]
    forms = [matrix(lambda i, j: basis[a][i]*basis[b][j] - basis[a][j]*basis[b][i])
             for a, b in PAIRS]
    curvature = {(a, b, c, d): sum(k*w[a][b]*w[c][d] for k, w in zip(principal, forms))
                 for a, b, c, d in product(I, repeat=4)}

    def rm(B):
        return matrix(lambda a, b: sum(curvature[a, i, b, j]*B[i][j]
                                       for i, j in product(I, repeat=2)))

    r = rm(ID)
    assert inner(r, ID) == R
    # Enter the trace-free Hessian in the same ordered 36-element basis.
    A = [[vec(lambda a: (Y[a] - l[a]*X[a])*ID[i][j]/4) for j in I] for i in I]
    scale = rho if tag == "centred" else 4 - sum(l)
    w = [Q(((i + 3)*(9 + 4*trial) + 3*i*i) % 23 - 11, 61)*rho/scale
         for i in range(44)]
    for a in I:
        off = 8*a
        for s, basis_row in enumerate(((1, 1, 1, -3), (1, -1, 0, 0), (1, 1, -2, 0))):
            for i in I:
                A[i][i][a] += scale*w[off+s]*basis_row[i]
        for k, i in enumerate(j for j in I if j != a):
            A[i][a][i] = A[a][i][i] = scale*w[off+3+k]
            j1, j2 = sorted(set(I) - {a, i})
            A[j1][j2][i] = A[j2][j1][i] = scale*w[32+3*a+k]
        if tag == "centred":
            w[off+6], w[off+7] = (X[a] - z*Y0[a])/rho, Y0[a]
        else:
            t = Q(4, 5)*z
            w[off+6] = (X[a] - t*Y0[a])/(scale*(1 - t*t))
            w[off+7] = (Y0[a] - t*X[a])/(scale*(1 - t*t))
    tr = vec(lambda a: sum(A[i][i][a] for i in I))
    assert tr == vec(lambda a: Y[a] - l[a]*X[a])
    # Keep curvature tensors fixed. The scalar R still differentiates.
    R = Jet(R, (-2*l[i]*dot(r[i], Y) for i in I))
    S = matrix(lambda a, b: Jet(ID[a][b]*(1 - lam[a]),
                                 (-l[b]*A[i][b][a] - l[a]*A[i][a][b] for i in I)))
    S2 = mm(S, S)
    T, U, V3 = inner(S, ID), inner(S2, ID), inner(S, S2)
    dS = [derivative(S, i) for i in I]
    S0 = value(S)
    D, E = inner(r, S0), rm(S0)
    Q0 = inner(E, S0)
    dV = vec(lambda i: l[i]*Y[i] - X[i])
    Z = vec(lambda i: dV[i] - T.grad[i]/2)
    H = [matrix(lambda a, j: A[i][j][a]/l[a]) for i in I]
    W = [inner(M, ID) for M in H]
    u = vec(lambda i: W[i] + tr[i]/l[i])
    N = matrix(lambda i, j: l[i]*l[j]*r[i][j])
    v = vec(lambda i: sum(l[j]*dot(r[j], A[i][j]) for j in I))
    n = vec(lambda a: sum(N[i][j]*A[i][j][a] for i, j in product(I, repeat=2))/l[a])
    rS = mm(r, S0)
    omega = vec(lambda i: (dot(E[i], Y) + dot(rS[i], Y))/l[i])
    current = vec(lambda i: -v[i] + n[i] - dot(N[i], u) - D*u[i] + omega[i])
    AA = matrix(lambda a, b: sum(A[i][j][a]*A[i][j][b] for i, j in product(I, repeat=2)))
    DA = -inner(r, AA) + 2*dot(W, vec(lambda i: -v[i] + n[i] - dot(N[i], u)))
    DA += dot(vec(lambda i: X[i] - W[i]), vec(lambda i: v[i] + n[i])) + 2*dot(u, v)
    DA += sum(N[i][k]*H[i][a][j]*(2*H[a][k][j] + H[k][j][a])
              for i, k, a, j in product(I, repeat=4))
    DA -= D*(-norm2(Y) + dot(u, vec(lambda i: X[i] + W[i]))
             + norm2(vec(lambda i: X[i] - W[i])) - sum(inner(mm(M, M), ID) for M in H))
    DB = dot(vec(lambda i: l[i]*u[i]), mv(E, Y)) + dot(omega, vec(lambda i: W[i] - dV[i]))
    DB += sum(l[i]*l[j]*curvature[a, i, j, b]*Y[b]*A[i][j][a]
              for i, j, a, b in product(I, repeat=4))
    DB += sum((sum(curvature[i, b, a, c]*Y[a] for a in I) + r[i][b]*Y[c])*dS[i][b][c]/l[i]
              for i, b, c in product(I, repeat=3))
    div_pc = P*(inner(rS, E) + inner(mm(rS, rS), ID) - D*D + DA + DB)
    LS = matrix(lambda a, b: -2*AA[a][b] - (lam[a] + lam[b])*E[a][b])

    def coeff(a, b=0):
        return Q(a, 10**7) + Q(b, 10**7)*R

    m0 = (1 + coeff(-2020133, 1887695)*T + coeff(0, -167354)*T*T
          + coeff(-454438, 2504517)*T*U + coeff(-142245, -129868)*T*T*T)
    alpha = 1 + coeff(3352951)*T
    B = msum((coeff(-478806, 870813)*T + coeff(-8798673, 7863669)*U
              + coeff(1937492, -823179)*T*T, ID),
             (coeff(-4832496, 5625295) + coeff(-1087589, -2316823)*T
              + coeff(2737059)*U + coeff(-555869)*T*T, S),
             (coeff(6003705), S2))
    eta = (coeff(0, -1129870)*U + coeff(-11952, 1952762)*T*T + coeff(-2148430)*V3
           + coeff(0, 4327890)*T*U + coeff(-122831, -885773)*T*T*T)
    zeta = (coeff(-346286)*T*T + coeff(1083684)*V3 + coeff(2222306)*T*U
            + coeff(-229739, -907284)*T*T*T)
    b = msum((coeff(397310, 5334230)*T + coeff(-3015999)*U + coeff(1958063)*T*T, S),
             (coeff(-4966511) + coeff(-4020163, 956566)*T, S2))
    rho1 = coeff(-3718090, 7433643) + coeff(-2653498)*T + coeff(-289157)*T*T
    rho2 = coeff(3853090, 1631499) + coeff(312217)*T
    J0 = coeff(1870744, 4340296)*U + coeff(-77858, -2936869)*T*T
    Ji = msum((coeff(0, -953167)*T, S), (coeff(0, 769985), S2))
    Jr = msum((coeff(2643683)*U + coeff(1336265)*T*T, ID), (coeff(-2775200)*T, S))
    Jk = msum((coeff(752629)*T, S))
    B0 = msum((coeff(1559326)*T + coeff(-1202361)*T*T, S), (coeff(-3814760), S2))
    e, j0 = coeff(-10130603)*T, coeff(21598830)*T

    def phi(M):
        return msum((inner(r, M), ID), (-1, mm(M, r)))

    G = msum((J0, ID), (1, Ji), (1, mm(r, Jr)), (1, rm(Jk)),
             (1, phi(B0)), (e, mm(phi(S), S)), (j0, mm(rm(S), S)))
    extra = msum((J0, ID), (1, Ji), (1, phi(B0)), (-1, rm(B0)),
                 (e, mm(msum((1, phi(S)), (-1, rm(S))), S)))

    def term(a, field, div):
        return a.value*div + dot(vec(lambda i: a.grad[i] + Q(2, 5)*a.value*dV[i]), field)

    ans = term(m0, Z, inner(AA, ID) - Q0)
    ans += term(alpha, [P*x for x in current], div_pc)
    ans += term(Jet(1), [inner(value(B), M) for M in dS],
                inner(value(B), LS) + sum(inner(derivative(B, i), dS[i]) for i in I))
    ans += term(eta, X, Q(1))
    ans += term(zeta, vec(lambda i: l[i]*Y[i]), 1 - D)
    ans += term(Jet(1), vec(lambda i: l[i]*dot(value(b)[i], Y)),
                dot(Y, mv(value(b), Y)) + inner(value(b), mm(diag(lam), r))
                + sum(l[i]*dot(derivative(b, i)[i], Y) for i in I))

    def C(M, a, b, c, d):
        return (dot(a, c)*dot(b, mv(M, d)) + dot(a, d)*dot(b, mv(M, c))
                - dot(b, c)*dot(a, mv(M, d)) - dot(b, d)*dot(a, mv(M, c)))

    L = diag(l)
    for scalar, M in [(rho1, S), (rho2, S2)]:
        M0 = value(M)
        field = vec(lambda i: sum(C(M0, L[i], L[j], L[k], A[j][k])
                                  for j, k in product(I, repeat=2)))
        div = sum(C(M0, Y, L[j], L[k], A[j][k]) for j, k in product(I, repeat=2))
        div += sum(C(M0, L[i], A[i][j], L[k], A[j][k])
                   + C(derivative(M, i), L[i], L[j], L[k], A[j][k])
                   for i, j, k in product(I, repeat=3))
        div += sum(C(M0, ID[a], ID[b1], ID[c], ID[d])*lam[a]*lam[b1]*lam[c]
                   *curvature[d, c, a, b1]/2 for a, b1, c, d in product(I, repeat=4))
        ans += term(scalar, field, div)

    field = vec(lambda i: P*dot(value(G)[i], Y)/l[i])
    div = P*inner(value(G), r) + dot(vec(lambda i: W[i] - dV[i]), field)
    div += sum(P*dot(derivative(G, i)[i], Y)/l[i] for i in I) + P*dot(Y, mv(value(extra), Y))
    ans += term(Jet(1), field, div)
    assert isinstance(ans, Q)
    return ans*D0*D0/(16*rho*rho), p + q + wedge(p, q), w + [Q(0)]


def check(path):
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    seam = []
    with path.open() as stream:
        for tag in ("centred", "boosted", "midpoint"):
            assert stream.readline().split() == [tag, "8750"]
            entries = [tuple(map(int, stream.readline().split())) for _ in range(8750)]
            for trial in range(3):
                exact, angular, w = sample(tag, trial)
                tensors = [[u*x for x in w] for u in angular]
                approx = bound = Q(0)
                for a, i, b, j, coeff in entries:
                    factor = 1 if (a, i) == (b, j) else 2
                    x = tensors[a][i]*tensors[b][j]*factor
                    approx += x*coeff
                    bound += abs(x)
                # One extra downward division in each of the two averaging steps.
                assert abs(exact*2**40 - approx) <= 4096*bound, (tag, trial)
                if tag == "centred":
                    seam.append(exact)
                elif tag == "boosted":
                    assert exact == seam[trial]
        assert not stream.read()
    print("Nine exact tensor comparisons passed, including three seam identities.")


if __name__ == "__main__":
    check(Path(sys.argv[1]))

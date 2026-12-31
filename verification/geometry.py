#!/usr/bin/env python3
"""Exact algebra in the asymptotic phase and comparison-curvature arguments.

All samples are rational. They form interpolation sets of size strictly
larger than the polynomial degree in each variable, after denominators
are cleared. These tests give polynomial identities on the full domain.
"""

from fractions import Fraction as Q
from itertools import combinations, product


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def phase():
    # k active directions. At d=1 the quadratic warp 1+b r^2/2 has
    # Q''(0) = -2 b^2 in the radial commutator, through order b^2.
    # The equalities below concern coefficients of the formal series.
    w4_cubic = -4 * (-2)
    for k in (1, 2):
        bdot3 = Q(k + 2, 3) * w4_cubic + Q(4 * (k - 1), 3)
        cubic = 2 * k - bdot3  # divide by -1+k b
        require(cubic == -2 * (k + 2), "normal form at scalar B")
        require(-cubic / 8 == Q(k + 2, 4), "coefficient of log l")
    # A stands for (3/4) log l + c_a. Compare through order 1/l^2.
    # The second-order residuals below have degree at most one in A.
    for a in map(Q, (0, 1)):
        h = Q(1, 2)
        scale2 = h - a
        scalar2 = -2 * a - scale2 - h * h
        require(scalar2 == -Q(3, 4) - a, "minimum scalar expansion")
        require(-2 * scale2 == 2 * a - 1, "equatorial phase")
    print("PASS  phase coefficients and change of normalization")


def parameters():
    # z_i=sqrt(2) w_i. Their equation has rational coefficients.
    # Multiply the reciprocal-difference identity by z_1^2 z_2^2.
    # Its degree in each variable is at most 4.
    grid = tuple(map(Q, range(1, 6)))
    for a, b in product(grid, repeat=2):
        half_sum = (a*a+b*b)/2
        da = -a*a-half_sum*a-a**3
        db = -b*b-half_sum*b-b**3
        require(-da/a**2+db/b**2 == (b-a)**2*(1/a-1/b)/2,
                "compact reciprocal difference")
    # Z=1/z for one direction. The first integral has derivative
    # (1-3/(2Z+3)) Z' - 1. Clearing denominators gives degree <=2.
    for z in grid:
        dz = -z*z-Q(3, 2)*z**3
        Z, dZ = 1/z, -dz/z**2
        require((1-3/(2*Z+3))*dZ == 1, "steady first integral")
    # Z = L + (3/2) log L + B + o(1). Compare the nonlogarithmic
    # coefficient at order L^-2 in 1/(2Z) - 1/(2Z^2), affine in B.
    for B in (Q(0), Q(1)):
        c_a = Q(1, 4)+B/2
        require(-B/2-Q(1, 2) == -c_a-Q(1, 4), "marked Ricci eigenvalue")
    print("PASS  compact and steady parameter conversions")


def shape():
    # By homogeneity set s=1. After clearing m in F_0, all residuals
    # have total degree at most four in m, k and d. No sign assumptions.
    grid = tuple(map(Q, range(5)))
    for m, k, d in product(grid, repeat=3):
        u, v = (m + d) / 2, (m - d) / 2
        b = 1 - k - 2 * m
        ric2 = (k + 2 * u)**2 + (k + 2 * v)**2 + 2 * (b + m)**2
        eta, a, c = 1 - 2 * m, 2 * (k + m) - 1, 1 - k - m
        plus, minus = (m * a + eta * d) / 2, (m * a - eta * d) / 2
        f = (m * (a**2 + 3 * m - 1) - eta * d**2) / 2
        require(-u**2 - v**2 - (k + b) * m + m * ric2 / 2 == f,
                "reaction of the mixed trace")
        require((u - b) + (v - k) == (u - k) + (v - b) == 3 * m - 1,
                "rotation of the mixed trace")
        require((m * k - eta * u, m * k - eta * v) == (minus, plus),
                "gradient at the maximum")
        mf0 = (3 * m - 1) * (m**2 - eta * d**2) / 2
        require(m * f == mf0 + plus * (m * a - eta * d), "F decomposition")
        require(a + c == k + m, "gradient contribution")
        raw = -k**2 - 2 * u * v + 2 * v**2 + 2 * u * k + 2 * v * b
        grouped = (k - 2 * v) * (-k + 2 * u) + 2 * v * (m + b - k)
        require(raw == grouped, "reaction of the horizontal test")
        # The coefficients of w_1^2 and w_2^2 come from the moving frame.
        corr12 = (2 * (k - v), 2 * (k - u))
        corr23 = (v - k, v - b)
        require(tuple(x - 2 * y for x, y in zip(corr12, corr23, strict=True))
                == (4 * (k - v), 2 * (k + b - m)), "horizontal frame terms")
        # Ordered planes 12, 13, 14, 23, 24, 34.
        weights = tuple(Q(3, 2) * e for e in (m - k - d, m - k + d, k, k))
        require(sum(weights) == 3 * m, "sum of curvature weights")
        pairs = combinations(range(4), 2)
        for pair, sectional in zip(pairs, (k, u, u, v, v, b), strict=True):
            rhs = sum(weights[i] for i in range(4) if i not in pair) / 6
            if pair == (2, 3):
                rhs += (1 - 3 * m) / 2
            require(rhs == sectional / 2, "curvature projection")
    print("PASS  shape reactions and six curvature projections")


def v0(r):
    return r**2 * (22 - 18 * r + 3 * r**2) / 10


def pruning():
    # m_0=N(R)/(2+R), deg N<=5. For a=m_0+R m_0' the denominator
    # divides (2+R)^2. B_0=(1-v_0)R/(2+R), so the bracket has
    # numerator degree <=11 over (2+R)^3. After R=x/(1+x) the
    # clearing factor below produces a polynomial of degree <=11.
    coeffs = (20, 3690, 25932, 68416, 89842, 64082, 24312, 4050, 81)
    require(min(coeffs) > 0, "positive coefficients")
    for x in map(Q, range(12)):
        r = x / (1 + x)
        v = v0(r)
        dv = (44 * r - 54 * r**2 + 12 * r**3) / 10
        require(dv == r * (1 + 15 * (1 - r) + 6 * (1 - r)**2) / 5,
                "monotonicity of v_0")
        lower = r / (2 + r)
        m = (1 - v) * lower + v / 3
        a = m + r * ((1 - v) * 2 / (2 + r)**2 + dv * (Q(1, 3) - lower))
        b = r * (1 - 3 * m) / (2 * (1 - r))
        require(b == (1 - v) * lower, "B_0 cancellation")
        bracket = (1 - m) * b - (1 - 2 * a) * m
        cleared = 150 * (1 + x)**8 * (3 * x + 2)**3 * bracket
        require(cleared == sum(c * x**(i + 2) for i, c in enumerate(coeffs)),
                "degree-eleven positivity identity")
    require((v0(Q(0)), v0(Q(1))) == (0, Q(7, 10)), "v_0 endpoints")
    for z, threshold in ((Q(1, 2), Q(1, 2)), (Q(3, 4), Q(1, 4))):
        value = v0(1 - z**2)
        require(value > threshold, "strict pruning threshold")
        print(f"PASS  v_0(1-({z})^2) = {value} > {threshold}")


if __name__ == "__main__":
    phase()
    parameters()
    shape()
    pruning()

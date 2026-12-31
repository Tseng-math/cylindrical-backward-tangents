#!/usr/bin/env python3
"""Check both the Bryant barriers and the complete interval cover for the flux estimate."""
from fractions import Fraction as F
from math import comb
import os
from pathlib import Path
import subprocess
import tempfile

# Last endpoint in sixty-fourths, then the coefficients in millionths.
ROWS = (
    (16, 266667, 275357, 284701, 294784, 305709, 317604, 330615),
    (32, 330615, 343625, 357747, 373137, 389907, 408282, 427986),
    (40, 427986, 437837, 448019, 458496, 469182, 479941, 490383),
    (44, 490383, 495603, 500745, 505757, 510575, 515108, 519221),
    (48, 519221, 523334, 527026, 530163, 532564, 533980, 534047),
    (52, 534047, 534115, 532835, 529838, 524665, 516641, 505055),
    (54, 505055, 499262, 492580, 484919, 476197, 466335, 455322),
    (56, 455322, 444309, 432143, 418815, 404367, 388983, 373042),
    (58, 373042, 357101, 340601, 323918, 307608, 292418, 278715),
    (60, 278715, 265012, 252793, 242447, 233984, 226755, 220392),
    (64, 220392, 207662, 198416, 189026, 181146, 173603, 166667),
)


class Poly:
    """Sparse rational polynomials. Monomials are sorted strings of variable names."""
    def __init__(self, coeff):
        self.c = {m: v for m, v in coeff.items() if v != 0}

    @staticmethod
    def coerce(value):
        return value if isinstance(value, Poly) else Poly({"": F(value)})

    def __add__(self, other):
        out = self.c.copy()
        for m, y in self.coerce(other).c.items():
            out[m] = out.get(m, 0)+y
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -x for m, x in self.c.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        rhs = self.coerce(other).c
        out = {}
        for a, x in self.c.items():
            for b, y in rhs.items():
                m = "".join(sorted(a+b))
                out[m] = out.get(m, 0)+x*y
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, degree):
        out = self.coerce(1)
        for _ in range(degree):
            out *= self
        return out

    def derivative(self):
        return Poly({m[1:]: len(m)*x for m, x in self.c.items() if m})

    def bernstein(self, degree):
        if any(set(m)-{"t"} or len(m) > degree for m in self.c):
            raise ValueError("invalid polynomial for the Bernstein basis")
        return [sum(x*comb(j, len(m))/comb(degree, len(m))
                    for m, x in self.c.items() if len(m) <= j)
                for j in range(degree+1)]


def symbols(names):
    return tuple(Poly({name: F(1)}) for name in names)


def profile_rhs(p, w):
    return (F(4, 9)-F(5, 18)*p
            + w*(-F(7, 3)*p**2+3*p-F(5, 3))
            + w**2*p*(-F(9, 2)*p**2+5*p-F(1, 2)))


def identities():
    # Check the change of dependent variable in the Bryant equation.
    p, w, dw = symbols("pwz")
    R = 1-p
    v = F(1, 3)+p*w
    b = R**2*v
    lam = F(1, 2)*(R-b)
    db = 2*b*(-2*R*v+R**2*(w+p*dw))
    model = b**2+2*lam**2-b
    residual = 2*p*R**2*v*dw-profile_rhs(p, w)
    if (p*db-model-p*R**2*residual).c:
        raise ValueError("Bryant ODE substitution failed")
    tv = w*(1+p*R)-F(1, 6)*p-F(3, 2)*p*(R*w)**2
    if (p*R**2*tv+model).c or (b-lam-F(1, 2)*p*R*(3*R*w-1)).c:
        raise ValueError("radial coefficients failed")

    # Expand the T-minimum before and after factorization with independent
    # indeterminates, X=x^2, u=ell Y_1, z=ell Y_2, G=G_0. Both sides omit
    # the identical explicit d and x^2 terms and have factor 12 p^2 R u z / ell.
    p, r, v, R, ell, V, C, G, E, X, Q = symbols("prvRlVCGEXQ")
    b = R**2*v
    gamma = r*G
    u = F(2, 3)*(R*v)**2+p*ell*V
    z = (R*v)**2+p*ell*V
    pn = p*Q-X
    square = b*(F(1, 3)*p+gamma*(X-F(1, 3)*pn))+p**2*R*C+p*X*r*E
    raw = (4*R**2*u*z*(-p**2+gamma*p*(3*p*Q-pn)-pn**2*gamma**2)
           -3*z*square**2-3*u*X*pn*(2*b*gamma+p*r*E)**2)
    w0 = 1-gamma*Q
    T0 = F(1, 3)*R*v*w0+p*C
    Ts = v*E-2*ell*V*G
    constant = -4*R**2*u*z*w0**2-3*R**2*z*T0**2
    linear = (-2*r*w0*R**2*Ts*z+12*Q*r**2*R**2*(ell*G**2*V-v*G*E)*u
              -r*C*R*(8*b*G+6*p*E)*z-3*Q*p*r**2*E**2*u)
    quadratic = -R**2*r**2*Ts**2
    if (raw-p**2*(constant+X*linear+X**2*quadratic)).c:
        raise ValueError("tensor minimum factorization failed")
    print("Bryant ODE, radial coefficients and tensor minimum: PASS", flush=True)


def barriers():
    t, = symbols("t")
    left = F(0)
    residuals = []
    for index, (edge, *values) in enumerate(ROWS):
        if index and ROWS[index-1][-1] != values[0]:
            raise ValueError("discontinuous barrier")
        if len(values) != 7 or not left < F(edge, 64) <= 1:
            raise ValueError("invalid Bernstein data")
        length = F(edge, 64) - left
        p = left + length*t
        for sign in (-1, 1):
            w = sum(F(x+sign*50, 10**6)*comb(6, i)*t**i*(1-t)**(6-i)
                    for i, x in enumerate(values))
            if index == 0 and sign*(w.c[""]-F(4, 15)) <= 0:
                raise ValueError("initial condition not bracketed")
            v = F(1, 3) + p*w
            lhs = (2/length)*p*(1-p)**2*v*w.derivative()
            rhs = profile_rhs(p, w)
            residuals.extend((sign*(lhs-rhs)).bernstein(15))
        left += length
    if left != 1 or len(residuals) != 352 or min(residuals) <= F(3, 10**6):
        raise ValueError("barrier certificate failed")
    print(f"Bryant barriers: {len(residuals)} signed coefficients, minimum {min(residuals)}",
          flush=True)


def main():
    identities()
    barriers()
    source = Path(__file__).resolve().with_suffix(".cpp")
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"divergence"
        subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", str(source),
                        "-o", str(exe)], check=True)
        data = "".join(" ".join(map(str, row))+"\n" for row in ROWS)
        subprocess.run([str(exe)], input=data, text=True, check=True)
    print("Divergence estimate: PASS")


if __name__ == "__main__":
    main()

// Regression diagnostics for the weighted comparison identity.
// Differentiate the current itself at stationary map jets of every rank.
// Compare with the two raw matrices in rcore.h before interpolation.
// These congruence tests check signs and transcription on specified data.
// The positivity proof uses the separate Bernstein and Gram calculations.
#include "rcore.h"

#include <algorithm>
#include <array>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>

namespace {

using Z = Mod<1>;  // residues modulo 2^61 - 1, with checked inverses
constexpr std::array<int, 4> axes{0, 1, 2, 3};
template<class T> using Four = std::array<T, 4>;
using SingularValues = Four<Z>;
using Coefficients = std::array<Z, 44>;

void equal(Z actual, Z expected, const char *identity) {
    if (actual.a != expected.a) {
        throw std::runtime_error(std::string(identity) + ", residues "
                                 + std::to_string(actual.a) + " and " + std::to_string(expected.a));
    }
}

// Every component is stored with its four covariant derivatives in the
// source directions. All frames are normal at the evaluation point.
struct Jet {
    Z value;
    Four<Z> d{};

    Jet(int v = 0) : value(v) {}
    Jet(Z v) : value(v) {}

    Jet& operator+=(const Jet &b) {
        value += b.value;
        for (int i : axes) d[i] += b.d[i];
        return *this;
    }
    Jet& operator-=(const Jet &b) {
        value -= b.value;
        for (int i : axes) d[i] -= b.d[i];
        return *this;
    }
    friend Jet operator+(Jet a, const Jet &b) { return a += b; }
    friend Jet operator-(Jet a, const Jet &b) { return a -= b; }
    friend Jet operator-(const Jet &a) { return Jet{} - a; }
    friend Jet operator*(Jet a, const Jet &b) {
        for (int i : axes) a.d[i] = a.value*b.d[i] + a.d[i]*b.value;
        a.value *= b.value;
        return a;
    }
};

void check_zero(const Jet &a, const char *identity) {
    equal(a.value, 0, identity);
    for (Z d : a.d) equal(d, 0, identity);
}

using Vector = Four<Jet>;
using Matrix = Four<Vector>;
using Tensor3 = Four<Matrix>;
using Curvature = Four<Tensor3>;

int delta(int i, int j) { return i == j; }

Matrix identity() {
    Matrix a{};
    for (int i : axes) a[i][i] = 1;
    return a;
}

Matrix operator+(Matrix a, const Matrix &b) {
    for (int i : axes) for (int j : axes) a[i][j] += b[i][j];
    return a;
}

Matrix operator-(Matrix a, const Matrix &b) {
    for (int i : axes) for (int j : axes) a[i][j] -= b[i][j];
    return a;
}

Matrix operator*(Jet s, Matrix a) {
    for (auto &row : a) for (auto &entry : row) entry = s*entry;
    return a;
}

Matrix operator*(const Matrix &a, const Matrix &b) {
    Matrix c{};
    for (int i : axes) for (int j : axes) for (int k : axes)
        c[i][j] += a[i][k]*b[k][j];
    return c;
}

Matrix transpose(const Matrix &a) {
    Matrix b{};
    for (int i : axes) for (int j : axes) b[i][j] = a[j][i];
    return b;
}

Jet dot(const Vector &a, const Vector &b) {
    Jet s;
    for (int i : axes) s += a[i]*b[i];
    return s;
}

Jet inner(const Matrix &a, const Matrix &b) {
    Jet s;
    for (int i : axes) s += dot(a[i], b[i]);
    return s;
}

Matrix action(const Curvature &R, const Matrix &a) {
    Matrix b{};
    for (int i : axes) for (int j : axes) for (int k : axes) for (int l : axes)
        b[i][j] += R[i][k][j][l]*a[k][l];
    return b;
}

// Fixed pseudorandom stream with an explicit integer-to-residue conversion.
// Each Householder matrix is the reduction of a rational orthogonal matrix.
Z sample(std::mt19937 &rng) {
    return Z::frac(int(rng() % 51) - 25, 29);
}

Four<Four<Z>> reflection(std::mt19937 &rng) {
    Four<Z> u{};
    Z norm = 0;
    for (auto &x : u) {
        x = sample(rng);
        norm += x*x;
    }
    const Z scale = 2*norm.inv();
    Four<Four<Z>> H{};
    for (int i : axes) for (int j : axes) H[i][j] = delta(i,j) - scale*u[i]*u[j];
    for (int i : axes) for (int j : axes) {
        Z s = 0;
        for (int k : axes) s += H[i][k]*H[j][k];
        equal(s, delta(i,j), "orthogonality");
    }
    return H;
}

// Formal steady data on a product of two surfaces. For each parallel
// plane projection B and sectional curvature K use dK = -K B grad(p).
// The source allows signed sectional curvatures. The target need not
// lie in the positivity region to test these differential identities.
struct Soliton {
    Vector gradient{};
    Curvature R{};
    Matrix ric{};
    Tensor3 dRic{};

    // Pull target derivatives back by the diagonal differential of F.
    // For the source itself the four pullback factors are all one.
    Soliton(std::mt19937 &rng, Z length, const Four<Z> &pull, Z first_fraction) {
        const auto basis = reflection(rng);
        const auto direction = reflection(rng)[0];
        for (int i : axes) gradient[i] = length*direction[i];
        const Z total = (1 - length*length)*Z::frac(1, 2);
        std::array<Matrix, 2> planes{};
        std::array<Jet, 2> sectional{};
        for (int b : {0, 1}) {
            auto &B = planes[b];
            for (int i : axes) for (int j : axes)
                for (int a = 2*b; a < 2*b + 2; ++a) B[i][j] += basis[a][i]*basis[a][j];
            auto &K = sectional[b];
            K = total*(b == 0 ? first_fraction : 1 - first_fraction);
            for (int i : axes) K.d[i] = -K.value*pull[i]*dot(B[i], gradient).value;
            for (int i : axes) for (int j : axes) for (int k : axes) for (int l : axes)
                R[i][j][k][l] += K*(B[i][k]*B[j][l] - B[i][l]*B[j][k]);
            ric = ric + K*B;
        }
        for (int i : axes) for (int j : axes) gradient[j].d[i] = ric[i][j].value*pull[i];
        // The unpulled first index of dRic is needed in the flux, even
        // in a direction killed by the differential.
        for (int i : axes) for (int b : {0, 1})
            dRic[i] = dRic[i] - sectional[b]*dot(planes[b][i], gradient)*planes[b];

        const Matrix I = identity();
        check_zero(inner(ric,I) + dot(gradient,gradient) - 1, "steady normalization");
        const auto error = ric - action(R,I);
        for (auto &row : error) for (auto &v : row) check_zero(v, "Ricci contraction");
        for (int i : axes) for (int j : axes) for (int k : axes) {
            equal(pull[i]*dRic[i][j][k].value, ric[j][k].d[i], "pullback of Ricci derivative");
            equal((dRic[i][j][k] - dRic[j][i][k]).value, dot(R[i][j][k],gradient).value,
                  "steady Codazzi identity");
        }
    }
};

// L[a][i] maps source index i to target index a. A[i][j][a] is the
// covariant Hessian of F. Its derivatives record the full third jet.
struct MapJet {
    Matrix L{};
    Tensor3 A{};
    Coefficients weights{};

    MapJet(std::mt19937 &rng, const SingularValues &l,
           const Soliton &source, const Soliton &target) {
        const auto &X = source.gradient;
        const auto &Y = target.gradient;
        for (Z &w : weights) w = sample(rng);
        constexpr int rows[3][4] = {{1,1,1,-3}, {1,-1,0,0}, {1,1,-2,0}};
        for (int a : axes) {
            L[a][a] = l[a];
            const int off = 8*a;
            for (int i : axes) {
                A[i][i][a] = (Y[a].value - l[a]*X[a].value)*Z::frac(1, 4);
                for (int k = 0; k < 3; ++k) A[i][i][a] += weights[off+k]*rows[k][i];
            }
            // Group the two types of off-diagonal variables by their
            // coordinate signs, as in the 44-variable basis of the paper.
            int slot = 0;
            for (int i : axes) if (i != a) {
                A[i][a][i] = A[a][i][i] = weights[off+3+slot];
                int pair[2]{}, count = 0;
                for (int j : axes) if (j != i && j != a) pair[count++] = j;
                const auto [j, k] = pair;
                A[j][k][i] = A[k][j][i] = weights[32+3*a+slot];
                ++slot;
            }
        }
        for (int i : axes) for (int j : axes) for (int a : axes)
            L[a][j].d[i] = A[i][j][a].value;

        // Start with a tensor symmetric in j,k having the required
        // commutator in i,j. Add a fully symmetric tensor to prescribe
        // its trace by differentiating tr(A) = Y - LX.
        auto comm = [&](int i, int j, int k, int a) {
            return target.R[a][k][i][j].value*l[k]*l[i]*l[j]
                   - l[a]*source.R[a][k][i][j].value;
        };
        Four<Four<Z>> residual{};
        for (int i : axes) for (int a : axes) {
            residual[i][a] = Y[a].d[i] - dot(L[a],X).d[i];
            for (int j : axes) for (int k : axes) {
                A[j][k][a].d[i] = (comm(i,j,k,a) + comm(i,k,j,a))*Z::frac(1, 3);
                if (j == k) residual[i][a] -= A[j][k][a].d[i];
            }
        }
        for (int i : axes) for (int j : axes) for (int k : axes) for (int a : axes)
            A[j][k][a].d[i] += Z::frac(1, 6)*(residual[i][a]*delta(j,k)
                                  + residual[j][a]*delta(i,k) + residual[k][a]*delta(i,j));
        for (int i : axes) for (int j : axes) for (int k : axes) for (int a : axes) {
            equal(A[j][k][a].d[i] - A[i][k][a].d[j], comm(i,j,k,a), "map commutator");
            equal(A[j][k][a].d[i], A[k][j][a].d[i], "Hessian symmetry");
        }
        for (int a : axes) {
            Jet error = Y[a] - dot(L[a],X);
            for (int j : axes) error -= A[j][j][a];
            check_zero(error, "stationary map equation and its first derivative");
        }
    }
};

// Differentiate the determinant and adjugate as polynomials. In particular,
// P times a product of two inverses can have a nonzero value at rank three.
struct Cofactors {
    Jet J, P;
    Matrix adj{}, Pi{};

    explicit Cofactors(const Matrix &L) {
        auto order = axes;
        do {
            int sign = 1;
            for (int i : axes) for (int j : axes)
                if (i < j && order[i] > order[j]) sign = -sign;
            Jet term(sign);
            for (int i : axes) term = term*L[i][order[i]];
            J += term;
            for (int a : axes) {
                Jet minor(sign);
                for (int i : axes) if (i != a) minor = minor*L[i][order[i]];
                adj[order[a]][a] += minor;
            }
        } while (std::next_permutation(order.begin(), order.end()));
        P = J*J;
        Pi = J*adj;
        for (auto &row : L*adj - J*identity())
            for (auto &v : row) check_zero(v, "adjugate identity");
    }
};

struct Point {
    SingularValues l;
    Z z;
    Soliton source, target;
    MapJet map;
    Cofactors cof;
    Matrix S, K, S2, E;
    Tensor3 dS{};
    Vector dV{}, Zf{};

    Point(std::mt19937 &rng, const SingularValues &values, Z y_length, Z x_length)
        : l(values), z(y_length),
          source(rng, x_length, {1,1,1,1}, Z::frac(-1, 3)),
          target(rng, y_length, l, Z::frac(2, 5)),
          map(rng, l, source, target), cof(map.L) {
        const auto &L = map.L;
        const auto &A = map.A;
        const Matrix I = identity();
        S = I - L*transpose(L);
        K = I - transpose(L)*L;
        S2 = S*S;
        E = action(target.R,S);
        for (int i : axes) {
            for (int a : axes) for (int b : axes) for (int j : axes)
                dS[i][a][b] -= A[i][j][a]*L[b][j] + L[a][j]*A[i][j][b];
            dV[i] = -source.gradient[i];
            for (int a : axes) dV[i] += L[a][i]*target.gradient[a];
            Zf[i] = dV[i] - Z::frac(1, 2)*inner(I,dS[i]);
        }
    }
};

// Evaluate P times the vector c in the Jacobian current, before taking
// its divergence. Every occurrence of P L^{-1} is evaluated as Pi.
Vector cofactor_current(const Point &p) {
    const auto &L = p.map.L;
    const auto &A = p.map.A;
    const auto &r = p.target.ric;
    const auto &Pi = p.cof.Pi;
    const auto N = transpose(L)*r*L;
    const auto omega = p.E + r*p.S;
    const Jet D = inner(r,p.S);
    Vector Pu{}, Pc{};
    for (int i : axes) for (int j : axes) for (int a : axes)
        Pu[i] += Pi[j][a]*A[i][j][a] + Pi[i][a]*A[j][j][a];
    for (int i : axes) {
        Pc[i] -= D*Pu[i] + dot(N[i],Pu);
        for (int a : axes) Pc[i] += Pi[i][a]*dot(omega[a],p.target.gradient);
        for (int a : axes) for (int j : axes) for (int k : axes) {
            Pc[i] += Pi[i][a]*N[j][k]*A[j][k][a];
            Pc[i] -= p.cof.P*r[a][k]*L[a][j]*A[i][j][k];
        }
    }
    return Pc;
}

Jet form(const Matrix &h, const Vector &x, const Vector &y) {
    Jet s;
    for (int i : axes) s += x[i]*dot(h[i],y);
    return s;
}

// This is C(I,h)(x,y,z,w), with the two skew slots first.
Jet alternating(const Matrix &h, const Vector &x, const Vector &y,
                const Vector &z, const Vector &w) {
    return dot(x,z)*form(h,y,w) + dot(x,w)*form(h,y,z)
           - dot(y,z)*form(h,x,w) - dot(y,w)*form(h,x,z);
}

// Enter the polynomial multipliers separately from Core::Coeff. The
// derivative here acts on the full field, including both curvature tensors.
Z differentiate_current(const Point &p) {
    const auto &X = p.source.gradient;
    const auto &Y = p.target.gradient;
    const auto &r = p.target.ric;
    const auto &S = p.S;
    const auto &S2 = p.S2;
    const Matrix I = identity();
    const Jet R = inner(r,I), T = inner(S,I), U = inner(S,S), V3 = inner(S2,S);
    auto c = [&](int a, int b = 0) { return Z::frac(1, 10000000)*(a + b*R); };

    const Jet m0 = 1 + c(-2020133,1887695)*T + c(0,-167354)*T*T
                   + c(-454438,2504517)*T*U + c(-142245,-129868)*T*T*T;
    const Jet alpha = 1 + c(3352951)*T;
    const Matrix h =
        (c(-478806,870813)*T + c(-8798673,7863669)*U + c(1937492,-823179)*T*T)*I
        + (c(-4832496,5625295) + c(-1087589,-2316823)*T + c(2737059)*U - c(555869)*T*T)*S
        + c(6003705)*S2;
    const Jet eta = c(0,-1129870)*U + c(-11952,1952762)*T*T - c(2148430)*V3
                    + c(0,4327890)*T*U + c(-122831,-885773)*T*T*T;
    const Jet zeta = c(-346286)*T*T + c(1083684)*V3 + c(2222306)*T*U
                     + c(-229739,-907284)*T*T*T;
    const Matrix b = (c(397310,5334230)*T - c(3015999)*U + c(1958063)*T*T)*S
                     + (c(-4966511) + c(-4020163,956566)*T)*S2;
    const Jet rho1 = c(-3718090,7433643) - c(2653498)*T - c(289157)*T*T;
    const Jet rho2 = c(3853090,1631499) + c(312217)*T;

    const Jet J0 = c(1870744,4340296)*U + c(-77858,-2936869)*T*T;
    const Matrix Ji = c(0,-953167)*T*S + c(0,769985)*S2;
    const Matrix Jr = (c(2643683)*U + c(1336265)*T*T)*I - c(2775200)*T*S;
    const Matrix Jk = c(752629)*T*S;
    const Matrix H = (c(1559326)*T - c(1202361)*T*T)*S - c(3814760)*S2;
    auto phi = [&](const Matrix &a) { return inner(r,a)*I - a*r; };
    const Matrix G = J0*I + Ji + r*Jr + action(p.target.R,Jk) + phi(H)
                     - c(10130603)*T*phi(S)*S + c(21598830)*T*p.E*S;

    const auto Pc = cofactor_current(p);
    const auto columns = transpose(p.map.L);
    const Matrix Y_factor = columns*(zeta*I + b) + p.cof.Pi*G;
    const Matrix argument = rho1*S + rho2*S2;
    Z result = 0;
    for (int i : axes) {
        Jet field = m0*p.Zf[i] + alpha*Pc[i] + inner(h,p.dS[i])
                    + eta*X[i] + dot(Y_factor[i],Y);
        for (int j : axes) for (int k : axes)
            field += alternating(argument, columns[i], columns[j], columns[k], p.map.A[j][k]);
        result += field.d[i] + (X[i].value + Z::frac(2, 5)*p.dV[i].value)*field.value;
    }
    return result;
}

// The regularized Jacobian flux has a separate cancellation at infinity.
// Directly differentiate m Z + h:dS + K L* dm - Pi (nabla h:S), then
// evaluate the remainder obtained after cancelling the linear terms.
void check_regularization(const Point &p, Z eps) {
    const auto &Y = p.target.gradient;
    const auto &r = p.target.ric;
    const auto &dr = p.target.dRic;
    const auto &A = p.map.A;
    const auto &L = p.map.L;
    const auto &S = p.S;
    const auto &E = p.E;
    const auto &cof = p.cof;

    // Normalize the common exponential to one at the point. Its derivative
    // remains -eps L*Y there. Target derivatives below have free target indices.
    Jet sigma(1);
    for (int i : axes) for (int a : axes) sigma.d[i] -= eps*Y[a].value*L[a][i].value;
    const Jet m = sigma*(1 - eps*dot(Y,Y));
    Matrix h = sigma*r;
    for (int a : axes) for (int b : axes) h[a][b] -= eps*sigma*Y[a]*Y[b];
    Vector dm{};
    Tensor3 dh{};
    for (int a : axes) {
        dm[a] = -eps*Y[a]*m - 2*eps*sigma*dot(r[a],Y);
        for (int b : axes) for (int c : axes)
            dh[a][b][c] = sigma*dr[a][b][c] - eps*Y[a]*h[b][c]
                          - eps*sigma*(r[a][b]*Y[c] + r[a][c]*Y[b]);
    }
    Matrix hess{};
    for (int a : axes) for (int b : axes) {
        hess[a][b] = -eps*(r[a][b]*m + Y[b]*dm[a]);
        for (int c : axes) {
            hess[a][b] -= 2*eps*sigma*(-eps*Y[a]*r[b][c]*Y[c]
                                       + dr[a][b][c]*Y[c] + r[b][c]*r[a][c]);
            equal(h[b][c].d[a], p.l[a]*dh[a][b][c].value, "regularizing Hessian derivative");
        }
        equal(dm[b].d[a], p.l[a]*hess[a][b].value, "regularizing scalar derivative");
    }
    // Use (L_b + 2 Rm) h = Hess(m) on the collected side only.
    const Matrix lap = hess - 2*action(p.target.R,h);
    const Matrix KL = p.K*transpose(L);
    Jet collected = -m*inner(E,S) - inner(hess,p.S2) + inner(h,E*S + S*E)
                    + (1 - cof.P)*inner(lap,S);
    Z direct = 0;
    for (int i : axes) {
        Jet field = m*p.Zf[i] + inner(h,p.dS[i]) + dot(KL[i],dm);
        // JW = J tr(L^{-1} A_i) is polynomial across all ranks.
        Jet JW;
        for (int a : axes) for (int j : axes) JW += cof.adj[j][a]*A[i][j][a];
        for (int a : axes) {
            const Jet theta = inner(dh[a],S);
            field -= cof.Pi[i][a]*theta;
            collected += (L[a][i] - cof.Pi[i][a])*inner(dh[a],p.dS[i]);
            collected -= (JW - cof.J*p.dV[i])*cof.adj[i][a]*theta;
            for (int j : axes) {
                collected += m*A[i][j][a]*A[i][j][a] + dm[a]*p.K[i][j]*A[i][j][a];
                collected -= 2*A[i][j][a]*dot(h[a],A[i][j]);
            }
        }
        direct += field.d[i] + p.source.gradient[i].value*field.value;
    }
    equal(direct, collected.value, eps ? "flux at epsilon = 13/29" : "flux at epsilon = 0");
}

using Raw = Core<Z>;

// Core::calc omits five curvature-square terms. Contract their weights
// with the corresponding operators in the singular frame. The target
// direction Y0 has unit length, so its homogenizing factor is one.
Z curvature_terms(const Point &p, const Raw::Input &input, const Raw::Coeff &coeff) {
    const auto &r = p.target.ric;
    const auto &R = p.target.R;
    const auto r_squared = r*r;
    const auto Rr = action(R,r);
    const Z scalar = inner(r,identity()).value;
    Z weights[24]{}, value = 0;
    Raw::quad(input, coeff, weights);
    for (int i : axes) {
        value += weights[i]*r_squared[i][i].value + weights[4+i]*Rr[i][i].value
                 + weights[8+i]*scalar*r[i][i].value;
    }
    for (int k = 0; k < 6; ++k) {
        const int i = bern::ii[k], j = bern::jj[k];
        for (int a : axes)
            value += weights[12+k]*(r[a][i]*R[a][j][i][j] + r[a][j]*R[i][a][i][j]).value;
        value += weights[18+k]*(r[i][i]*r[j][j] - r[i][j]*r[j][i]).value;
    }
    return value;
}

void check_matrices(const Point &p) {
    Raw::Input input{};
    Raw::Coeff coeff;
    input.z = p.z;
    for (int i : axes) {
        input.l[i] = p.l[i];
        input.s[i] = 1 - p.l[i]*p.l[i];
        for (int j : axes) for (int k : axes) for (int a : axes)
            input.K[i][j][k][a] = p.target.R[i][j][k][a].value;
    }
    const Z direct = differentiate_current(p);
    const Z correction = curvature_terms(p, input, coeff);
    for (bool diagonal : {false, true}) {
        const Z scale = diagonal ? 4 - p.l[0] - p.l[1] - p.l[2] - p.l[3] : 1 - p.l[0];
        const Z inv = scale.inv();
        Z matrix[44][44]{};
        Raw::calc(input, coeff, matrix, diagonal);
        Coefficients w = p.map.weights;
        for (auto &v : w) v *= inv;
        // Use the same physical jet in both coordinate systems. At z = 0
        // the gradient is zero and the homogenizing vector is arbitrary.
        for (int i : axes) {
            const Z X = p.source.gradient[i].value, Y = p.target.gradient[i].value;
            const Z Y0 = p.z ? Y*p.z.inv() : Z(i == 0);
            w[8*i + 6] = (diagonal ? X : X - Y)*inv;
            w[8*i + 7] = diagonal ? Y0*inv : Y0;
        }
        Z expanded = correction;
        for (int i = 0; i < 44; ++i) for (int j = 0; j < 44; ++j)
            expanded += w[i]*matrix[i][j]*w[j];
        equal(direct, expanded, diagonal ? "diagonal matrix" : "centred matrix");
    }
}

void run_trial(std::mt19937 &rng, int rank, int trial) {
    SingularValues l{};
    for (int k = 4 - rank; k < 4; ++k)
        l[k] = trial % 2 ? Z::frac(1, 3) : Z::frac(7 + k, 11);
    const Point point(rng, l, Z::frac(trial, 5), Z::frac((trial + rank) % 6, 5));
    if (rank == 3) {
        // At rank three Pi itself vanishes, but its first derivative can
        // still contribute. Make sure this case occurs in the diagnostics.
        const auto &entry = point.cof.Pi[0][0];
        equal(entry.value, 0, "rank-three cofactor field");
        if (std::none_of(entry.d.begin(), entry.d.end(), [](Z d) { return bool(d); }))
            throw std::runtime_error("rank-three cofactor derivative not exercised");
    }
    check_regularization(point, 0);
    check_regularization(point, Z::frac(13, 29));
    check_matrices(point);
}

} // namespace

int main() {
    std::mt19937 rng(374029);
    int count = 0;
    for (int rank = 0; rank <= 4; ++rank) for (int trial = 0; trial < 6; ++trial) {
        try {
            run_trial(rng, rank, trial);
            ++count;
        } catch (const std::exception &e) {
            std::cerr << "Jet diagnostics failed at rank " << rank << ", trial " << trial
                      << ": " << e.what() << '\n';
            return 1;
        }
    }
    std::cout << "Jet diagnostics passed for " << count << " stationary jets of ranks 0 through 4"
              << " (two fluxes and two matrix contractions per jet).\n";
}

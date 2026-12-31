// Local angular compression check. The Python driver compiles this file
// for each of the three modular calculations and once for the dyadic arrays.
#include <array>
#include <cassert>
#include <iostream>

// F / 5 is orthogonal. Its first two rows give the horizontal plane.
// All six bivector entries are nonzero.
constexpr int F[4][4] = {
    { 1,  2, -2,  4},
    { 2, -1,  4,  2},
    {-2, -4, -1,  2},
    { 4, -2, -2, -1},
};
// The singular values are l_i = 1 - lambda_i. These rows store 8 lambda_i.
constexpr int defects[][4] = {
    {2,1,1,0}, {1,1,1,1}, {7,5,3,1}, {8,6,4,3},
    {8,8,5,3}, {8,8,8,3}, {8,8,8,8},
};

#ifdef GAP
#include "local-plan.h"

void reference(const int *row, int mode, int z, const CoreT::Coeff &coeff) {
    CoreT::Input v{};
    for (int i = 0; i < 4; ++i) {
        v.l[i] = 1 - Z::frac(row[i], 8);
        v.s[i] = 1 - v.l[i]*v.l[i];
    }
    // z/2 in {0, 1/2, 1}, v = 3/4 and h = (1,1,2)/4.
    v.z = Z::frac(z, 2);
    Z R = 1 - v.z*v.z, D = 2 + R;
    Z m = Z::frac(1,4)*(1 + R*D.inv());
    Z k = R*m*Z::frac(1,8), u = 3*k, w = k;
    Z principal[] = {k, u, u, w, w, R*Z::frac(1,2) - k - 2*u - 2*w};
    // Insert the rotated curvature tensor directly via the six plane projections.
    int plane = 0;
    for (int r = 0; r < 4; ++r) for (int s = r+1; s < 4; ++s) {
        Z wedge[4][4]{};
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j)
            wedge[i][j] = Z::frac(F[r][i]*F[s][j] - F[r][j]*F[s][i], 25);
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j)
            for (int q = 0; q < 4; ++q) for (int h = 0; h < 4; ++h)
                v.K[i][j][q][h] += principal[plane]*wedge[i][j]*wedge[q][h];
        ++plane;
    }
    Z r[4][4]{}, E[4][4]{};
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j)
        for (int q = 0; q < 4; ++q) {
            r[i][j] += v.K[i][q][j][q];
            E[i][j] += v.K[i][q][j][q]*v.s[q];
        }
    assert((r[0][0]+r[1][1]+r[2][2]+r[3][3]).a == R.a);

    // Compute the missing curvature squares by ordinary matrix contractions,
    // without calling Core::quad or using the principal-frame decomposition.
    Z defect = 0, P = 1, T = 0, U = 0, RicS = 0;
    for (int i = 0; i < 4; ++i) {
        defect += 1 - v.l[i];
        P *= 1 - v.s[i];
        T += v.s[i];
        U += v.s[i]*v.s[i];
        RicS += r[i][i]*v.s[i];
    }
    Z e = coeff.DG11T*T, j0 = coeff.JK11T*T, alpha = 1 + coeff.cT*T;
    Z correction = (e-alpha)*RicS*RicS;
    for (int i = 0; i < 4; ++i) {
        Z H = (coeff.DG1 + coeff.DG1T*T)*T*v.s[i] + coeff.DG2*v.s[i]*v.s[i];
        Z Jr = coeff.JrU*U + coeff.JrTT*T*T + coeff.JrST*T*v.s[i];
        correction += R*r[i][i]*H;
        for (int j = 0; j < 4; ++j) {
            correction += r[i][j]*r[j][i]*(Jr-H + (alpha-e)*v.s[i]*v.s[j]);
            correction += r[i][j]*E[i][j]*(coeff.JkST*T + (alpha+j0)*v.s[j]);
        }
    }
    correction *= P*(mode ? defect*defect : Z(1));
    Mtx N{};
    CoreT::calc(v, coeff, N, bool(mode));
    for (int i = 0; i < 4; ++i) N[i*8+7][i*8+7] += correction;
    Z shift = v.z*Z::frac(4,5);
    for (int i = 0; i < 44; ++i) for (int j = 0; j <= i; ++j) {
        Z value = N[i][j];
        bool x = mode && i < 32 && i%8 >= 6, y = mode && j < 32 && j%8 >= 6;
        if (x) value += shift*N[i^1][j];
        if (y) value += shift*N[i][j^1];
        if (x && y) value += shift*shift*N[i^1][j^1];
        cout << (value*D*D).a << ' ';
    }
    cout << '\n';
}

int main() {
    for (int r = 0; r < 4; ++r) for (int s = 0; s < 4; ++s) {
        int dot = 0;
        for (int i = 0; i < 4; ++i) dot += F[r][i]*F[s][i];
        assert(dot == 25*(r == s));
        if (r < s) assert(F[0][r]*F[1][s] != F[0][s]*F[1][r]);
    }
    Plan plan;
    CoreT::Coeff coeff;
    for (auto &l : defects) {
        Node a{};
        for (int i = 0; i < 4; ++i) a.a[i] = l[i] - (i == 3 ? 0 : l[i+1]);
        vector<Z> A(L.stride), B(L.stride);
        plan.row(coeff, a, A.data(), B.data());
        for (int mode = 0; mode <= 1; ++mode) {
            for (auto x : (mode ? B : A)) cout << x.a << ' ';
            cout << '\n';
            for (int z = 0; z <= 2; ++z) reference(l, mode, z, coeff);
        }
    }
}
#else
#include "work.h"
using namespace proof;

void print_int(wide x) {
    if (x < 0) {
        cout << '-';
        x = -x;
    }
    if (x >= 10) print_int(x/10);
    cout << char('0'+x%10);
}

int main() {
    for (size_t row = 0; row < std::size(defects); ++row) for (int mode = 0; mode <= 1; ++mode) {
        Raw table;
        for (auto &x : table) {
            cin >> x;
            assert(cin);
        }
        bern::Table T(table.data());
        for (int z = 0; z <= 2; ++z) {
            IntVec Q;
            array<wide, NC> acc{};
            int norm = 0;
            for (int j = 0; j <= 10; ++j) for (int v = 0; v < 3; ++v) for (int h = 0; h < 6; ++h) {
                if ((z == 0 && j > 0) || (z == 2 && j < 10)) continue;
                int h0 = hp[h], h1 = kp[h];
                int weight = bern::binom(10,j)*bern::binom(2,v)*(v == 0 ? 1 : v == 1 ? 3 : 9)
                             *(h0 == 2 ? 2 : 1)*(h1 == 2 ? 2 : 1)*(h0 == h1 ? 1 : 2);
                if (mode) T.lorentz(0, j, v, h0, h1, Q.data(), C.pos, C.size);
                else T.emit(0, j, v, h0, h1, Q.data(), C.pos, C.size);
                for (int i = 0; i < C.size; ++i) acc[i] += wide(Q[i])*weight;
                norm += weight;
            }
            // The 14 angular coordinates are written with common denominator 25.
            int a[14]{};
            for (int i = 0; i < 8; ++i) a[i] = 5*F[i/4][i%4];
            int count = 8;
            for (int i = 0; i < 4; ++i) for (int j = i+1; j < 4; ++j)
                a[count++] = F[0][i]*F[1][j] - F[1][i]*F[0][j];
            assert(count == 14);
            cout << norm << ' ';
            for (int i = 0; i < 44; ++i) for (int j = 0; j <= i; ++j) {
                wide prod = 0;
                for (int r = 0; r < 14; ++r) for (int q = 0; q < 14; ++q) {
                    int off = C.pos[r][i][q][j];
                    if (off >= 0) prod += acc[off]*a[r]*a[q];
                }
                print_int(prod);
                cout << ' ';
            }
            cout << '\n';
        }
    }
}
#endif

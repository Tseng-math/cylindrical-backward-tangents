// Compute both raw coefficient tables modulo a single modulus. The
// singular-value interpolation grid is the simplex dilated by 16.
#include "rcore.h"
#include <fstream>
#include <iostream>
#include <string>
#include <algorithm>
#include <cassert>
#include <ctime>
#include <cstdlib>
#include <cstring>
using namespace std;
using namespace bern;
#ifndef GAP
#define GAP 1
#endif
using Z = Mod<GAP>;
using CoreT = Core<Z>;
using Mtx = Z[44][44];
static_assert(sizeof(Z) == 8);
constexpr Z h = Z::frac(1, 2), qt = Z::frac(1, 4), third = Z::frac(1, 3);
constexpr Z inv12 = Z::frac(1, 12);
// Unit tests of the angular response: the mean and five polarized
// perturbations. Responses with disjoint sign masks may share a sample.
struct Perturbation {
    Z D[6][6] = {};
    void t(int a, int b, Z w) {
        for (int i = 0; i < 4; i++) if (i != a && i != b)
            D[ix(a, i)][ix(b, i)] += ((a < i) == (b < i) ? h : -h)*w;
    }
    void w(int A, int B) {
        D[A][B] += h;
        D[B][A] += h;
        D[5 - A][5 - B] += h*(sg[A]*sg[B]);
        D[5 - B][5 - A] += h*(sg[A]*sg[B]);
        if (A == B) for (int i = 0; i < 6; i++) D[i][i] -= third;
        if (A + B == 5) for (int i = 0; i < 6; i++) D[i][5 - i] -= third*(sg[A]*sg[i]);
    }
    Perturbation(int n) {
        if (n > 0 && n < 4) for (int i = 0; i < 4; i++) t(i, i, Z(i == n - 1) - qt);
        if (n >= 4) w(n - 4, n - 4);
        if (n == 1) {
            for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) if (i != j) t(i, j, h);
            w(0, 5);
        }
        if (n == 2) {
            for (int a = 0; a < 4; a++) for (int b = a + 1; b < 4; b++) {
                int c = 0;
                while (c == a || c == b) c++;
                w(ix(a, c), ix(b, c));
            }
            w(1, 4);
        }
    }
    void set(CoreT::Input &v) const {
        Z base = inv12*(1 - v.z*v.z);
        for (int A = 0; A<6; A++) for (int B = 0; B<6; B++) {
            int i = ii[A], j = jj[A], k = ii[B], l = jj[B];
            Z x = D[A][B] + (A == B ? base : Z(0));
            v.K[i][j][k][l] = v.K[j][i][l][k] = x;
            v.K[i][j][l][k] = v.K[j][i][k][l] = -x;
        }
    }
};
static const Perturbation frames[6] = {0, 1, 2, 3, 4, 5};
// Split even and odd powers of z. Change centred to diagonal coordinates
// by x' = t(x - z y)/rho, y' = t y, A' = t A/rho.
struct Plan {
    Z zpower[2][2][4][4] = {};
    Plan() {
        for (int q = 0; q<2; q++) for (int odd = 0; odd<2; odd++) {
            int lo = q|odd, n = 4 - odd - q;
            for (int i = 0; i < n; i++) {
                int x = i + lo;
                Z num[4] = {1, 0, 0, 0}, den = odd ? x : 1;
                int k = 0;
                for (int j = 0; j < n; j++) if (i != j) {
                    int y = j + lo;
                    den *= x*x - y*y;
                    for (int a = k + 1; a > 0; a--) num[a] = num[a - 1] - num[a]*(y*y);
                    num[0] *= -y*y;
                    k++;
                }
                for (int j = 0; j < n; j++) zpower[q][odd][j][i] = num[j]*den.inv();
            }
        }
    }
    void row(const CoreT::Coeff &c, const Node& a, Z *out, Z *dir) const {
        CoreT::Input v = {};
        int sum = 0;
        for (int i = 3; i >= 0; i--) {
            sum += a.a[i];
            v.l[i] = 1 - sum;
            v.s[i] = 1 - v.l[i]*v.l[i];
        }
        CoreT::quad(v, c, out + L.quad);
        Z r = 1 - v.l[0], t = 4;
        for (auto x : v.l) t -= x;
        Z sc = r ? t*r.inv() : Z(0);
        sc *= sc;
        if (!r) assert(!t);
        for (int k = 0; k < 24; k++) dir[L.quad + k] = t*t*out[L.quad + k];
        Mtx M[6];
        for (int z = 0; z < 4; z++) {
            v.z = z;
            for (int i = 0; i < (z ? 6 : 1); i++) {
                frames[i].set(v);
                CoreT::calc(v, c, M[i]);
            }
            for (int mode = 0; mode<2; mode++) for (auto &s : L.slots) {
                Z *t = (mode ? dir : out) + s.offset;
                if (z < s.odd) continue;
                auto eval = [&](int slot) {
                    auto &N = M[slot];
                    int i = s.i, j = s.j;
                    if (!mode) return N[i][j];
                    bool x = i < 32 && i % 8 == 7, y = j < 32 && j % 8 == 7;
                    if (x && y) return sc*(r*r*N[i][j] - z*r*(N[i - 1][j] + N[i][j - 1]) + Z(z*z)*N[i - 1][j - 1]);
                    if (x || y) return sc*(r*N[i][j] - z*N[i - x][j - y]);
                    return sc*N[i][j];
                };
                Z b = eval(0);
                if (s.code == 0) {
                    t[z - s.odd] = b;
                    t += s.len + 1;
                } else assert(!b);
                if (z && z <= s.len)
                    for (int k = 0; k < s.n; k++) t[s.len*k + z - 1] = eval(k + 1) - b;
            }
        }
        for (auto dest : {out, dir}) for (auto &s : L.slots) {
            Z *a0 = dest + s.offset;
            for (int k = s.code ? 0 : -1; k < s.n; k++) {
                int nx = s.len + (k < 0);
                const auto& op = zpower[k >= 0][s.odd];
                Z r[4] = {};
                for (int i = 0; i < nx; i++) for (int j = 0; j < nx; j++) r[i] += op[i][j]*a0[j];
                for (int i = 0; i < nx; i++) a0[i] = r[i];
                a0 += nx;
            }
        }
    }
};
static void logt(const char* label) {
    fprintf(stderr, "%d %s time %.4f\n", GAP, label, double(clock())/CLOCKS_PER_SEC);
}
// Forward differences give Newton coefficients. Convert to powers,
// multiply by the factorial weights and perform the binomial transforms.
struct Convert {
    Z fact[DL + 1], inv[DL + 1];
    struct Line {
        int len;
        int idx[DL + 1];
    };
    vector<Line> lines;
    Convert() {
        fact[0] = 1;
        for (int i = 1; i <= DL; i++) fact[i] = fact[i - 1]*i;
        for (int i = 0; i <= DL; i++) inv[i] = fact[i].inv();
        for (int h = 0; h < 4; h++) for (auto a : nodes) if (a.a[h] == 0 && a.a[4]) {
            int n = a.a[4];
            Line l;
            l.len = n;
            for (int j = 0; j <= n; j++) {
                a.a[h] = j;
                a.a[4] = n - j;
                l.idx[j] = locate(a);
            }
            lines.push_back(l);
        }
    }
    void run(Z *out, Z scale) const {
        constexpr int PART = 256;
        const int st = L.stride;
        for (int part = 0; part<st; part += PART) {
            int count = min(st - part, PART);
            Z *v = out + part;
            for (const Line&l : lines) {
                int n = l.len;
                Z *p[DL + 1];
                for (int i = 0; i <= n; i++) p[i] = v + l.idx[i]*st;
                for (int i = 1; i <= n; i++) for (int j = n; j >= i; j--)
                    for (int k = 0; k < count; k++) p[j][k] -= p[j - 1][k];
                for (int i = 2; i <= n; i++) for (int k = 0; k < count; k++) p[i][k] *= inv[i];
            }
            for (const Line&l : lines) {
                int n = l.len;
                Z *p[DL + 1];
                for (int i = 0; i <= n; i++) p[i] = v + l.idx[i]*st;
                for (int i = n - 1; i >= 1; i--) for (int j = i; j < n; j++)
                    for (int k = 0; k < count; k++) p[j][k] -= p[j + 1][k]*i;
            }
            for (int i = 0; i < NL; i++) {
                Z f = scale;
                for (int k = 0; k < 5; k++) f *= fact[nodes[i].a[k]];
                for (int k = 0; k < count; k++) v[i*st + k] *= f;
            }
            for (const Line&l : lines) {
                int n = l.len;
                Z *p[DL + 1];
                for (int i = 0; i <= n; i++) p[i] = v + l.idx[i]*st;
                for (int i = 1; i <= n; i++) for (int j = n; j >= i; j--)
                    for (int k = 0; k < count; k++) p[j][k] += p[j - 1][k];
            }
        }
    }
};
int main(int argc, char **argv) {
    assert(argc == 3);
    CoreT::Coeff c;
    const int cap = NL;
    Plan plan;
    vector<Z> out(cap*L.stride), direct(cap*L.stride);
    for (int i = 0; i < cap; i++) {
        plan.row(c, nodes[i], out.data() + i*L.stride, direct.data() + i*L.stride);
        if (i == 99 || i % 1000 == 999) logt("sample");
    }
    logt("sampled");
    for (int mode = 0; mode<2; mode++) {
        if (mode) out.swap(direct);
        {
            Convert convert;
            convert.run(out.data(), Z(3072)*10000000*5);
            logt("converted");
            // The redundant highest power of each parity must vanish identically.
            // shape.py assigns the corresponding angular factors zero.
            vector<int> spare;
            for (auto s : L.slots) {
                int t = s.offset;
                if (s.code == 0) {
                    t += s.len + 1;
                    spare.push_back(t - 1);
                }
                for (int k = 0; k < s.n; ++k) {
                    t += s.len;
                    spare.push_back(t - 1);
                }
                assert(t == s.offset + s.step);
            }
            assert(spare.size() == 2652);
            for (int i = 0; i < NL; ++i)
                for (int j : spare) assert(!out[i*L.stride+j]);
            // Division by rho squared requires zero radial orders zero and one.
            for (int i = 0; i < NL; i++) if (nodes[i].a[4] >= 15)
                for (int j = 0; j < L.stride; j++) assert(!out[i*L.stride+j]);
        }
        ofstream stream(argv[1 + mode], ios::binary);
        stream.write((char*) out.data(), out.size()*sizeof(Z));
        stream.close();
        assert(stream);
    }
}

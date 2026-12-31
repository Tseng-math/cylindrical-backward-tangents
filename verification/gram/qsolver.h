// Choi enumerates the triangular sign blocks and their linear identities.
// Solvers over double propose changes for the integer tests in checker.h.
#ifdef HOUSE
#include "house.h"
#endif
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>
#include <array>
#include <cmath>
#include <cstring>
#include <numeric>
#include <map>
using namespace std;
extern "C" void dsyev_(char*, char*, int*, double*, int*, double*, double*, int*, int*);

struct Group {
    int i, j;
    unsigned n = 0;
    bool diag;
    int u[14], sgn[14], swap[14];
};

struct Block {
    int n, o;
};

struct Choi {
    static constexpr int N = 45;
    int pp[N], rp[14]{1, 2, 4, 8, 1, 2, 4, 8, 3, 5, 9, 6, 10, 12};
    vector<Group> G;
    vector<Block> B;
    int pos[14][N][14][N];
    int size = 0;
    static int fam(int i) {
        return min(2, i/4);
    }
    Choi() {
        for (int i = 0; i < N; ++i) pp[i] = i < 32 ? 1<<(i/8) : (i < 44 ? 15^(1<<((i - 32)/3)) : 0);
        memset(pos, -1, sizeof(pos));
        for (int f = 0; f < 3; f++) for (int p = 0; p < 16; p++) {
            vector<pair<int, int>> v;
            for (int a = 0; a < 14; a++)
                if (fam(a) == f) for (int i = 0; i < N; i++) if ((pp[i]^rp[a]) == p) v.emplace_back(a, i);
            if (v.empty()) continue;
            int n = v.size();
            B.push_back(Block{n, size});
            for (int r = 0; r < n; r++) for (int s = 0; s <= r; s++) {
                auto [a, i] = v[r];
                auto [b, j] = v[s];
                pos[a][i][b][j] = pos[b][j][a][i] = size++;
            }
        }
        assert(size == 8750);
        for (const auto &b : B) assert(b.n <= 33);
        for (int i = 0; i < N; i++) for (int j = 0; j <= i; j++) {
            Group g;
            g.i = i;
            g.j = j;
            g.diag = (i == j);
            for (int a = 0; a < 14; a++) for (int b = 0; b < 14; b++) if (pos[a][i][b][j] != -1) {
                assert(g.n < 14);
                int k = g.n++;
                g.u[k] = pos[a][i][b][j];
                g.sgn[k] = 1;
                g.swap[k] = pos[b][i][a][j];
                if (a != b) {
                    if (a < 8) g.sgn[k] = -1;
                    else if ((rp[a]&rp[b]) != 0) {
                        int c = __builtin_ctz(rp[a]&rp[b]);
                        int x = __builtin_ctz(rp[a]^(1<<c)), y = __builtin_ctz(rp[b]^(1<<c));
                        g.sgn[k] = (c > x) == (c > y) ? 1 : -1;
                    } else g.sgn[k] = (a == 9 || a == 12) ? -1 : 1;
                }
            }
            if (g.n) {
                assert(g.n == 14 || g.n == 6 || g.n == 8);
                G.push_back(g);
            }
        }
    }
    void project(double *u, const double *mu) const {
        double S[14] = {0.}, v = 0;
        for (const Group& g : G) {
            if (g.n == 14) {
                double a = 0, r[4], b = 0;
                for (int i = 0; i < 4; i++) {
                    a += u[g.u[i]] - u[g.u[i + 4]];
                    r[i] = u[g.u[i]] + u[g.u[i + 4]];
                }
                for (int i = 0; i < 4; i++) for (int j = 8; j < 14; j++) if (rp[j]&(1<<i)) r[i] -= u[g.u[j]];
                b = (r[0] + r[1] + r[2] + r[3])/32.;
                a /= 8.;
                double t[14] = {0};
                for (int i = 0; i < 4; i++) {
                    double w = r[i]/4.-b;
                    t[i] = a + w;
                    t[i + 4] = w - a;
                    for (int j = 8; j < 14; j++) if (rp[j]&(1<<i)) t[j] -= w;
                }
                double m = mu[g.i*N + g.j];
                if (m) {
                    double d = (g.diag ? 1. : 2.)*m;
                    v += m*d;
                    for (int i = 0; i < 14; i++) S[i] += d*(u[g.u[i]] - t[i]);
                }
                for (int i = 0; i < 14; i++) u[g.u[i]] = t[i];
            } else {
                double r = 0;
                for (unsigned k = 0; k < g.n; k++) r += g.sgn[k]*u[g.u[k]];
                r /= g.n;
                for (unsigned k = 0; k < g.n; k++) {
                    int i = g.u[k], j = g.swap[k];
                    if (i >= j) continue;
                    double d = .5*(u[i] - u[j]);
                    u[i] = d + g.sgn[k]*r;
                    u[j] = -d + g.sgn[k]*r;
                }
            }
        }
        if (v > 0) {
            for (auto &z : S) z /= v;
            for (const Group& g : G) if (g.n == 14 && mu[g.i*N + g.j]) {
                double m = mu[g.i*N + g.j];
                for (int k = 0; k < 14; k++) u[g.u[k]] += m*S[k];
            }
        }
    }
    bool chol(double *M, int n, double t) const {
        double L[48][48];
        for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
            double a = M[j*n + i] - (i == j ? t : 0.);
            for (int k = 0; k < j; k++) a -= L[i][k]*L[j][k];
            if (i == j) {
                if (!(a > 0.)) return false;
                L[i][i] = 1/sqrt(a);
            }  else L[i][j] = a*L[j][j];
        }
        return true;
    }
    double correct(const double *X, double *Z, double t, bool strict = false) const {
        double M[48*48], d[48], W[48*64], lo = 1.e9;
        char job = 'V', u = 'L';
        int lwork = 48*64, info;
        memset(Z, 0, size*sizeof(double));
        for (auto blk : B) {
            int n = blk.n, idx = blk.o;
            for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) M[j*n + i] = X[idx++];
            if (!strict && chol(M, n, t*.25)) continue;
            dsyev_(&job, &u, &n, M, &n, d, W, &lwork, &info);
            assert(!info);
            lo = min(lo, d[0]);
            for (int k = 0; k < n && d[k] < t; k++) {
                const double *v = M + k*n;
                int q = blk.o;
                for (int i = 0; i < n; i++) {
                    double a = v[i]*(t - d[k]);
                    for (int j = 0; j <= i; j++) Z[q++] += v[j]*a;
                }
            }
        }
        return lo;
    }
    double newspec(const double *X, double *Z, double t) const {
#ifdef HOUSE
        eigen44::Spec V;
        memset(Z, 0, size*sizeof(double));
        double a = 1.e9;
        for (auto b : B) a = min(a, V.project(b.n, X + b.o, Z + b.o, t));
        if (a>-1.e80) return a;
#endif
        return correct(X, Z, t);
    }
    int solve(double *X, const double *mu, double t, int n, double *hist, double alpha) const {
        vector<double>Old(X, X + size), D(size);
        for (int i = 0; i < n; i++) {
            double lo = newspec(X, D.data(), t);
            hist[i] = lo;
            if (lo >= t*.25) return i + 1;
            double step = alpha;
#ifdef PACE
            double a0 = 0., a1 = 0.;
            for (int j = 0; j < size; j++) a0 += D[j]*D[j];
#endif
            project(D.data(), mu);
#ifdef PACE
            for (int j = 0; j < size; j++) a1 += D[j]*D[j];
            step = .94*min(6., a0/max(1.e-70, a1));
#endif
            double w = i/(i + 3.);
            for (int j = 0; j < size; j++) {
                double u = X[j] + step*D[j];
                X[j] = u + w*(u - Old[j]);
                Old[j] = u;
            }
        }
        return - n;
    }
};
static Choi C;

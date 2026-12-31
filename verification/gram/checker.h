// PC proposes a change of basis using floating point. Exact projects
// a rounded proposal onto allowable identities in the original coordinates
// and checks the fallback integer Gram residual.
#pragma once
#include "qsolver.h"
#include <cstdint>
namespace qproof {
    constexpr int N = 45;
    constexpr int NB = 9;
    constexpr int start[NB]{0, 8, 16, 24, 32, 35, 38, 41, 44};
    constexpr int len[NB]{8, 8, 8, 8, 3, 3, 3, 3, 1};
    constexpr int NC = 9500;
    using Vec = array<double, NC>;
    using IntVec = array<int64_t, NC>;
    using Block9 = array<array<array<double, 8>, 8>, 9>;
    struct Bound {
        double u = 1., v = 0., w = 1.;
        bool active() const {
            return u > 0.;
        }
    };
    struct Layout {
        int of[45], offset[45];
        struct Bij {
            int p, q, a, b;
            int loc[8][8];
        };
        vector<Bij> groups;
        int mpos[14][45][45];
        Layout() {
            assert(C.size <= NC);
            for (int g = 0; g < NB; g++) for (int j = 0; j < len[g]; j++) {
                of[start[g] + j] = g;
                offset[start[g] + j] = j;
            }
            for (int a = 0; a < 14; a++) for (int b = 0; b <= a; b++) if (C.fam(a) == C.fam(b)) {
                for (int p = 0; p < NB; p++) for (int q = 0; q<NB; q++) {
                    if (C.pos[a][start[p]][b][start[q]] < 0) continue;
                    if (p == q) assert(a == b);
                    Bij G{};
                    G.p = p;
                    G.q = q;
                    G.a = a;
                    G.b = b;
                    for (int i = 0; i < len[p]; i++) for (int j = 0; j < len[q]; j++) {
                        G.loc[i][j] = C.pos[a][start[p] + i][b][start[q] + j];
                        assert(G.loc[i][j] >= 0);
                    }
                    groups.push_back(G);
                }
            }
        }
    };
    static Layout L0;
    struct PC {
        Block9 L{}, W{}, M{}, Bu{};
        Vec data0, data, X, dd;
        array<double, 14> S{};
        double Bw[2025] = {};
        Bound cond;
        double lo, hi, mu, margin;
        double weight[3]{};
        double chol0 = 0., tmin = 0.;
        void setup(const double *H, Bound constraint) {
            cond = constraint;
            memcpy(data0.data(), H, C.size*sizeof(double));
            for (const Group& g : C.G) if (g.n == 14) {
                int p = L0.of[g.i];
                assert(p == L0.of[g.j]);
                double s = 0.;
                for (int i = 0; i < 8; i++) s += data0[g.u[i]]*.25;
                for (int i = 8; i < 14; i++) s += data0[g.u[i]]/6.;
                int ii = L0.offset[g.i], jj = L0.offset[g.j];
                M[p][ii][jj] = M[p][jj][ii] = s;
            }
            for (int p = 0; p < 8; p++) if (p < 4) {
                Bu[p][6][6] = cond.u;
                Bu[p][6][7] = Bu[p][7][6] = cond.v;
                Bu[p][7][7] = -cond.w;
            }
            Bu[8][0][0] = 1.;
        }
        bool chol(int p, int k, double shift = 0., double ub = 0.) {
            auto &A = M[p];
            auto &F = L[p];
            auto &G = Bu[p];
            for (int i = 0; i < k; i++) for (int j = 0; j <= i; j++) {
                double d = A[i][j] + ub*G[i][j] - (i == j ? shift : 0.);
                for (int s = 0; s < j; s++) d -= F[i][s]*F[j][s];
                if (i == j) {
                    if (!(d > 0.)) return false;
                    F[i][i] = sqrt(d);
                } else F[i][j] = d/F[j][j];
            }
            return true;
        }
        bool prepare(double shift = 0.) {
            lo = 0.;
            hi = 1.e20;
            for (int p = 0; p < 4; p++) {
                if (!chol(p, 6, shift)) return false;
                auto &A = M[p];
                auto &F = L[p];
                for (int i = 6; i < 8; i++) for (int j = 0; j < 6; j++) {
                    double d = A[i][j];
                    for (int k = 0; k < j; k++) d -= F[i][k]*F[j][k];
                    F[i][j] = d/F[j][j];
                }
                double a = A[6][6] - shift, b = A[6][7], c = A[7][7] - shift;
                for (int i = 0; i < 6; i++) {
                    a -= F[6][i]*F[6][i];
                    b -= F[6][i]*F[7][i];
                    c -= F[7][i]*F[7][i];
                }
                auto [u, v, w] = cond;
                if (!cond.active()) {
                    if (!(a > 0. && c*a > b*b)) return false;
                    continue;
                }
                double r = u*w + v*v;
                double s = u*c - w*a - 2*b*v;
                double disc = s*s + 4*r*(a*c - b*b);
                if (!(disc>0.)) return false;
                double h = sqrt(disc);
                lo = max({lo, (s - h)/2/r, -a/u});
                hi = min(hi, (s + h)/2/r);
                if (!(hi>lo)) return false;
            }
            mu = cond.active() ? lo+.2*(hi - lo) : 0.;
            double bnorm = 0.;
            memset(Bw, 0, sizeof(Bw));
            for (int p = 0; p < 8; p++) {
                int n = len[p];
                if (!chol(p, n, 0., mu)) return false;
                auto &F = L[p];
                auto &G = W[p];
                for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
                    double t = (i == j ? 1. : 0.);
                    for (int k = j; k < i; k++) t -= F[i][k]*G[k][j];
                    G[i][j] = t/F[i][i];
                }
                if (p < 4 && cond.active()) {
                    int a = start[p];
                    for (int i = 6; i < 8; i++) for (int j = 6; j < 8; j++) {
                        double w = 0.;
                        for (int r = 6; r < 8; r++) for (int q = 6; q<8; q++) w += G[i][r]*Bu[p][r][q]*G[j][q];
                        Bw[45*(a + i) + a + j] = w;
                        bnorm += w*w;
                    }
                }
            }
            if (cond.active()) {
                double q = .12*sqrt(bnorm);
                Bw[45*44 + 44] = q;
                L[8][0][0] = 1./sqrt(q);
                W[8][0][0] = sqrt(q);
            } else {
                W[8][0][0] = L[8][0][0] = 1.;
            }
            return true;
        }

        template<bool INITIAL> void transform(const Vec &src, Vec &dst, const Block9 &matrix) {
            double wg[3] = {};
            double peak[3] = {};
            for (const auto &G : L0.groups) {
                int p = G.p, q = G.q, a = G.a, b = G.b, F = C.fam(a);
                int n = len[p], m = len[q];
                const auto &A = matrix[p];
                const auto &B = matrix[q];
                double T[8][8];
                double rho = F == 2 ? .5 : .25;
                for (int i = 0; i < n; i++) for (int k = 0; k < m; k++) {
                    double z = 0.;
                    for (int j = 0; j <= i; j++)
                        z += A[i][j]*(src[G.loc[j][k]] - ((INITIAL && a == b) ? rho*M[p][j][k] : 0.));
                    T[i][k] = z;
                }
                for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) {
                    double z = 0.;
                    for (int k = 0; k <= j; k++) z += T[i][k]*B[j][k];
                    dst[G.loc[i][j]] = z;
                    if constexpr(INITIAL) {
                        wg[F] += z*z*(a == b ? 1. : 2.);
                        peak[F] = max(peak[F], abs(z));
                    }
                }
            }
            if constexpr(INITIAL) {
                double h = 0.;
                for (double &u : wg) {
                    u = sqrt(u);
                    h += u;
                }
                for (int k = 0; k < 3; k++) wg[k] = .93*wg[k]/max(h, 1.e-30)+.07/3;
                h = wg[0] + wg[1] + wg[2];
                for (double &u : wg) u /= h;
                copy(wg, wg + 3, weight);
                for (int a = 0; a < 14; a++) {
                    double w = wg[C.fam(a)];
                    for (int i = 0; i < 44; i++) dst[C.pos[a][i][a][i]] += w;
                    dst[C.pos[a][44][a][44]] = w*(cond.active() ? mu*Bw[45*44 + 44] : 1.);
                }
            }
        }
    };
    using i64 = int64_t;
    using wide = __int128_t;
    static constexpr int FIX = 40;
    static constexpr int MAXM = 45;
    struct Exact {
        IntVec B;
        // Input Q in units 2^-40, error per entry <=err units.
        // Exactly project the displacement, in units of 2^-40/96.
        bool kernel(const i64 *Q, const PC &pc, int err = 16) {
            long double units = ldexpl(1., 40);
            const auto& H = pc.data;
            wide r[NC];
            auto set = [&](int j, wide v) {
                if (v >= ((wide) 1<<62) || v <= -((wide) 1<<62)) return false;
                B[j] = i64(v);
                return true;
            };
            for (int i = 0; i < C.size; i++) {
                if (!(abs(H[i]) < 20000.) || Q[i] > ((i64) 1<<55) || Q[i]<-((i64) 1<<55)) return false;
                r[i] = llround(H[i]*units) - Q[i];
            }
            if (pc.cond.active()) {
                for (int a = 0; a < 14; a++) {
                    int s = C.pos[a][44][a][44];
                    if (Q[s] != 0) return false;
                    wide mv = r[s];
                    r[s] = 0;
                    if (!set(s, 96*mv)) return false;
                    for (int p = 0; p < 4; p++) for (int i = 6; i < 8; i++) for (int j = 6; j <= i; j++) {
                        int h = C.pos[a][start[p] + i][a][start[p] + j];
                        double f = ldexp(pc.Bu[p][i][j], 40);
                        if (!(abs(f) < 1.e15)) return false;
                        wide k = mv*wide(llround(f))/(wide(1)<<40);
                        r[h] -= k;
                        if (!set(h, 96*k)) return false;
                    }
                }
            } else for (int a = 0; a < 14; a++) B[C.pos[a][44][a][44]] = 96LL<<40;
            for (const Group& g : C.G) {
                if (g.n == 14) {
                    if (g.i == 44) continue;
                    wide a = 0, w[4] = {};
                    for (int j = 0; j < 4; j++) {
                        a += r[g.u[j]] - r[g.u[j + 4]];
                        w[j] = r[g.u[j]] + r[g.u[j + 4]];
                        for (int k = 8; k < 14; k++) if (C.rp[k]&(1<<j)) w[j] -= r[g.u[k]];
                    }
                    wide b = 3*(w[0] + w[1] + w[2] + w[3]);
                    wide z[14] = {};
                    for (int j = 0; j < 4; j++) {
                        wide h = 24*w[j] - b;
                        z[j] = 12*a + h;
                        z[j + 4] = h - 12*a;
                        for (int k = 8; k < 14; k++) if (C.rp[k]&(1<<j)) z[k] -= h;
                    }
                    bool active = pc.cond.active() && g.i < 32 && g.i % 8 >= 6 && g.j % 8 >= 6;
                    for (int k = 0; k < 14; k++) {
                        int u = g.u[k];
                        if (!set(u, 96*wide(Q[u]) + z[k] + (active ? B[u] : 0))) return false;
                    }
                } else {
                    wide a = 0;
                    for (unsigned k = 0; k < g.n; k++) a += g.sgn[k]*r[g.u[k]];
                    a *= 96/g.n;
                    for (unsigned k = 0; k < g.n; k++) {
                        int i = g.u[k];
                        if (!set(i, 96*wide(Q[i]) + 48*(r[i] - r[g.swap[k]]) + a*g.sgn[k])) return false;
                    }
                }
            }
            return true;
        }
        bool verify(int err = 16) {
            // Exact check of strict diagonal dominance after subtracting L Lᵀ.
            // B has units 2^-40/96. Factor entries are rounded to 2^-47.
            for (auto blk : C.B) {
                assert(blk.n <= 33);
                int n = blk.n;
                auto *v = B.data() + blk.o;
                double L[MAXM][MAXM];
                i64 F[MAXM][MAXM];
                wide resid[MAXM] = {};
                double margin = ldexp(double(n)*(err + 14), -40);
                for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
                    int p = i*(i + 1)/2 + j;
                    double a = ldexp(double(v[p])/96., -40) - (i == j ? margin : 0.);
                    for (int k = 0; k < j; k++) a -= L[i][k]*L[j][k];
                    if (i == j) {
                        if (!(a > 0.)) return false;
                        L[i][i] = sqrt(a);
                    }
                    else L[i][j] = a/L[j][j];
                    if (!(abs(L[i][j]) < 120.)) return false;
                    F[i][j] = llround(ldexp(L[i][j], 47));
                }
                for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
                    int p = i*(i + 1)/2 + j;
                    wide sum = 0;
                    for (int k = 0; k <= j; k++) sum += wide(F[i][k])*F[j][k];
                    wide d = wide(v[p])*(wide(1)<<54) - 96*sum;
                    if (i == j) resid[i] += d;
                    else {
                        if (d < 0) d = -d;
                        resid[i] -= d;
                        resid[j] -= d;
                    }
                }
                wide tol = wide(n)*(err + 2)*96*(wide(1)<<54);
                for (int i = 0; i < n; i++) if (resid[i] <= tol) return false;
            }
            return true;
        }
    };
}

// Centred chart. The four horizontal constraints lie in separate blocks.
// HorFamily::exact changes only multiples of the associated linear form.
#pragma once
#include "work.h"
namespace proof {
    struct HorPivot {
        int axisA, axisB;
        int idx[8][8][8][3];
        HorPivot(int a, int b, int c) : axisA(a), axisB(b - 4) {
            for (int p = 0; p < 8; p++) for (int i = 0; i < len[p]; i++) for (int j = 0; j <= i; j++) {
                int s = start[p] + i, t = start[p] + j;
                auto q = idx[p][i][j];
                q[0] = C.pos[a][s][a][t];
                q[1] = C.pos[b][s][b][t];
                q[2] = C.pos[c][s][c][t];
            }
        }
        double eval(const i64 *Q, bool center) const {
            double a[4], b[4], c[4], r = impossible;
            for (int p = 0; p < 8; p++) {
                double U[8][8], inv[8];
                int n = len[p] - int(p < 4 && p != axisA && p != axisB);
                for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
                    auto *h = idx[p][i][j];
                    double s = double(Q[h[0]] + Q[h[1]] + Q[h[2]])*0x1p-40;
                    for (int t = 0; t < min(j, 6); t++) s -= U[i][t]*U[j][t];
                    if (j >= 6) U[i][j] = s;
                    else if (i != j) U[i][j] = s*inv[j];
                    else {
                        if (s <= 0.) return impossible;
                        inv[j] = 1./sqrt(s);
                    }
                }
                if (p < 4) {
                    a[p] = U[6][6];
                    b[p] = n == 7 ? 0. : U[7][6]*U[7][6];
                    c[p] = n == 7 ? 1.e5 : U[7][7];
                    if (center && a[p] <= 0) return impossible;
                }
            }
            double low = 0., hi = 0.;
            if (!center) for (int i = 0; i < 4; i++) {
                low = max(low, -a[i]);
                hi = max(hi, sqrt(b[i]) - a[i]);
            }
            for (int i = 0; i < 18; i++) {
                double x = (low + hi)*.5;
                double q = 1.e20;
                bool up = false;
                for (int p = 0; p < 4; p++) {
                    double s = a[p] + x+1.e-13;
                    if (s <= 0) {
                        up = true;
                        q = impossible;
                        break;
                    }
                    double d = c[p] - x - b[p]/s;
                    if (d < q) {
                        q = d;
                        up = b[p] > s*s;
                    }
                }
                r = max(r, q);
                if (up) low = x;
                else hi = x;
                if (hi - low<1.e-8) break;
            }
            return r;
        }
    };
    static const vector<HorPivot> axesH = []() {
        vector<HorPivot>v;
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) if (i != j) v.emplace_back(i, 4 + j, wedge(i, j));
        return v;
    }();
    double probeH(const i64 *Q, bool center) {
        double ans = 1.e30;
        for (auto &v : axesH) ans = min(ans, v.eval(Q, center));
        return ans;
    }

    struct HorFamily {
        int n = 0, s[3], v[3], r[3];
        Block block;
        explicit HorFamily(int k) {
            for (int i = 0; i < 4; i++) if (i != k) {
                int a = wedge(i, k) - 8, u = 13 - a, h = i*8 + 7;
                int g = C.pos[u][h][u][h];
                bool located = false;
                assert(g >= 0);
                for (auto b : C.B) if (b.o <= g && g < b.o + b.n*(b.n + 1)/2) {
                    int j = 0;
                    while (j*(j + 3)/2<g - b.o) j++;
                    assert(j*(j + 3)/2 == g - b.o);
                    if (n == 0) block = b;
                    else assert(block.o == b.o);
                    s[n] = (i < k ? 1 : -1)*bern::sg[a];
                    v[n] = i;
                    r[n] = j;
                    located = true;
                }
                assert(located);
                n++;
            }
            assert(n == 3);
        }
        inline int pos(int i, int j) const {
            if (i < j) swap(i, j);
            return block.o + i*(i + 1)/2 + j;
        }
        bool exact(IntVec &B, int den) const {
            assert(den == 96 || den == 1);
            wide t[48]{}, h = 0;
            for (int i = 0; i < block.n; i++) for (int j = 0; j < n; j++) t[i] += s[j]*wide(B[pos(i, r[j])]);
            for (int j = 0; j < n; j++) h += s[j]*t[r[j]];
            for (int i = 0; i < block.n; i++) t[i] *= -6;
            for (int j = 0; j < n; j++) t[r[j]] += s[j]*(h + 18*den*(wide(1)<<37));
            for (int i = 0; i < block.n; i++) t[i] /= 18;
            for (int j = 0; j < n; j++) for (int i = 0; i < block.n; i++) {
                auto &b = B[pos(i, r[j])];
                wide x = wide(b) + s[j]*t[i]*(i == r[j] ? 2 : 1);
                if (x<-(wide(1)<<62) || x > (wide(1)<<62)) return false;
                b = i64(x);
            }
            return true;
        }
        void weight(const PC &p, double *u) const {
            double x = 0;
            for (int j = 0; j < n; j++) {
                u[j] = s[j]*p.W[v[j]][7][7];
                x += u[j]*u[j];
            }
            x = 1./sqrt(x);
            for (int j = 0; j < n; j++) u[j] *= x;
        }
        void adjust(double *X, const double *u) const {
            double t[48] = {}, h = 0;
            for (int j = 0; j < n; j++) for (int i = 0; i < block.n; i++) t[i] -= u[j]*X[pos(r[j], i)];
            for (int j = 0; j < n; j++) h -= u[j]*t[r[j]];
            for (int j = 0; j < n; j++) t[r[j]] += .5*(h+.25)*u[j];
            for (int j = 0; j < n; j++)
                for (int i = 0; i < block.n; i++) X[pos(i, r[j])] += u[j]*t[i]*(i == r[j] ? 2 : 1);
        }
    };
    inline const array<HorFamily, 4> Hset = {HorFamily(0), HorFamily(1), HorFamily(2), HorFamily(3)};
    struct HorSolve {
        double U[4][3];
        Vec buf, d, old;
        bool exact(IntVec &v, int den) const {
            for (auto &h : Hset) if (!h.exact(v, den)) return false;
            return true;
        }
        void adjust(const Vec &src) {
            memcpy(buf.data(), src.data(), C.size*sizeof(double));
            for (int k = 0; k < 4; k++) Hset[k].adjust(buf.data(), U[k]);
        }
        int run(PC &p, int n, double t) {
            for (int k = 0; k < 4; k++) Hset[k].weight(p, U[k]);
            memcpy(old.data(), p.X.data(), C.size*sizeof(double));
            for (int i = 0; i < n; i++) {
                adjust(p.X);
                double lo = C.newspec(buf.data(), d.data(), t);
                if (lo >= t*.25) return i + 1;
                double step = 1.2;
#ifdef PACE
                double a0 = 0., a1 = 0.;
                for (int j = 0; j < C.size; j++) a0 += d[j]*d[j];
#endif
                C.project(d.data(), p.Bw);
#ifdef PACE
                for (int j = 0; j < C.size; j++) a1 += d[j]*d[j];
                step = .94*min(6., a0/max(1.e-70, a1));
#endif
                double w = i/(i + 3.);
                for (int j = 0; j < C.size; j++) {
                    double v = p.X[j] + step*d[j];
                    p.X[j] = v + w*(v - old[j]);
                    old[j] = v;
                }
            }
            return - n;
        }
    };
    struct HorWorker : Worker {
        HorSolve R;
        IntVec Q0;
        int attemptH(const i64 *Q, int err, int n, bool retry = false) {
            for (int j = 0; j < C.size; j++) {
                assert(abs(Q[j]) < (i64(1)<<55));
                H[j] = double(Q[j])*0x1p-40;
            }
            P.setup(H.data(), Bound{0, 0, 0});
            if (!P.prepare()) return 2;
            P.transform<true>(P.data0, P.X, P.W);
            if (F.direct(Q, P) && R.exact(F.B, 1) && verifycol(F.B, err, 1)) return 1;
            if (!n) return 5;
            if (probeH(Q, true)<-1.e-10) return 3;
            memcpy(base.data(), P.X.data(), C.size*sizeof(double));
            if (warm)
                for (int i = 0; i < C.size; i++) P.X[i] += .98*(warm == 2 ? delta[i]+.4*(delta[i] - prev[i]) : delta[i]);
            int k = R.run(P, n, retry ? .00001 : .00006);
            if (k <= 0) {
                reset();
                return 5;
            }
            stats.its[min(15, k/4)]++;
            store();
            P.transform<false>(P.X, P.data, P.L);
            if (!E.kernel(Q, P, err) || !R.exact(E.B, 96)) {
                reset();
                return 6;
            }
            if (verifycol(E.B, err, 96)) return k == 1 ? 9 : 10;
            if (E.verify(err)) return 11;
            reset();
            return 7;
        }
        int checkH(const i64 *Q, int err, int n, bool retry = false) {
            int p = attemptH(Q, err, n, retry);
            stats.counters[p]++;
            stats.total++;
            return p;
        }
    };
}

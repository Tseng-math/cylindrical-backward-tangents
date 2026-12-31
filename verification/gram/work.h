// A proposal is accepted only via verifycol or Exact::verify.
// Status codes 1, 9, 10 and 11 indicate success. Every other code
// produced by the search leaves the corresponding label unresolved.
#pragma once
#include "ray.h"
#include "rapid.h"
#include "schur.h"
#include "verifycol.h"
#include <fstream>
#include <string>
#include <memory>
namespace proof {
    constexpr int MAXERR = 4096, MAINERR = 1024;
    inline int pairIndex(int h, int k) {
        if (h > k) swap(h, k);
        return 3*h - h*(h - 1)/2 + k - h;
    }
    constexpr int hp[6] = {0, 0, 0, 1, 1, 2}, kp[6] = {0, 1, 2, 1, 2, 2};
    template<int n, int sz>
    void bisect(const array<array<i64, sz>, n + 1> &X,
                array<array<i64, sz>, n + 1> &A,
                array<array<i64, sz>, n + 1> &B, int d = 1) {
        auto V = X;
        for (int s = 0; s <= n; s++) {
            A[s] = V[0];
            B[n - s] = V[n - s];
            for (int k = 0; k < n - s; k++) {
                auto x = V[k].data();
                auto y = V[k + 1].data();
                for (int p = 0; p < sz; p++) x[p] = ((x[p]*((1LL<<d) - 1) + y[p]) >> d);
            }
        }
    }
    struct Evidence {
        unsigned long counters[16]{}, its[16]{}, total = 0;
        void report(ostream &o) const {
            o<<"samples="<<total;
            for (int i = 0; i < 16; i++) if (counters[i]) o<<" status"<<i<<'='<<counters[i];
            for (int i = 0; i < 16; i++) if (its[i]) o<<" n"<<i*4<<'='<<its[i];
        }
    };
    struct Worker {
        PC P;
        Rapid F;
        Exact E;
        Vec H, base, delta, prev, buf;
        int warm = 0;
        Evidence stats;
        void reset() {
            warm = 0;
        }
        void store() {
            if (warm) memcpy(prev.data(), delta.data(), C.size*sizeof(double));
            for (int j = 0; j < C.size; j++) delta[j] = P.X[j] - base[j];
            warm = 1 + (warm>0);
        }
        int attempt(const i64 *Q, bool center, int err, int n = 50, int retry = 0) {
            assert(err <= MAXERR && n <= 1000);
            for (int i = 0; i < C.size; i++) {
                if (Q[i] > (i64(1)<<55) || Q[i]<-(i64(1)<<55)) abort();
                H[i] = double(Q[i])*0x1p-40;
            }
            Bound cone = center ? Bound{0, 0, 0} : Bound{1, 0, 1};
            P.setup(H.data(), cone);
            if (!P.prepare()) return 2;
            P.transform<true>(P.data0, P.X, P.W);
            if (F.direct(Q, P) && verifycol(F.B, err, 1)) return 1;
            if (!n) return 5;
            if (probe(Q, center)<-1.e-10) return 3;
            memcpy(base.data(), P.X.data(), C.size*sizeof(double));
            if (warm) {
                if (warm == 2) {
                    for (int i = 0; i < C.size; i++) buf[i] = delta[i]+.4*(delta[i] - prev[i]);
                } else memcpy(buf.data(), delta.data(), C.size*sizeof(double));
                if (!center) C.project(buf.data(), P.Bw);
                for (int i = 0; i < C.size; i++) P.X[i] += .98*buf[i];
            }
            double history[1000];
            int h = C.solve(P.X.data(), P.Bw, retry ? .00001 : .00005, n, history, 1.2);
            if (h <= 0) {
                reset();
                return 5;
            }
            stats.its[min(15, h/4)]++;
            store();
            P.transform<false>(P.X, P.data, P.L);
            if (!E.kernel(Q, P, err)) {
                reset();
                return 6;
            }
            if (verifycol(E.B, err, 96)) return h == 1 ? 9 : 10;
            if (E.verify(err)) return 11;
            reset();
            return 7;
        }
        int check(const i64 *Q, bool center, int err, int n = 50, int retry = 0) {
            int s = attempt(Q, center, err, n, retry);
            stats.counters[s]++;
            stats.total++;
            return s;
        }
    };
    inline bool ok(int s) {
        return s == 1 || s == 9 || s == 10 || s == 11;
    }
    struct Chart {
        bool center, boost;
        bern::Table source;
        Family all, discard;
        Chart(const char *file, int code) : center(code == 1), boost(code == 2), source(file) {
            for (int i = 0; i < bern::NL*NRAW; i++) {
                i64 q = source.source()[i];
                assert(abs(q) < (1LL<<56));
            }
        }
        void init(int a, Family &R) {
            domain.init(source, a, all);
            if (center) bisect<DR, NRAW>(all, R, discard, 2);
            else bisect<DR, NRAW>(all, discard, R, 2);
        }
        void emit(const Raw &a, int j, int u, int ht, IntVec &Q) const {
            bern::Table p(a.data());
            if (boost) p.lorentz(0, j, u, hp[ht], kp[ht], Q.data(), C.pos, C.size);
            else p.emit(0, j, u, hp[ht], kp[ht], Q.data(), C.pos, C.size);
        }
    };
}

// First attempt: redistribute the mean with zero total change and add
// nonnegative cone multipliers. The resulting dyadic matrix still needs
// the integer test in verifycol.h.
#pragma once
#include "checker.h"
namespace qproof {
    struct Rapid {
        IntVec B;
        bool direct(const i64 *Q, const PC &pc) {
            memcpy(B.data(), Q, C.size*sizeof(i64));
            i64 mu[3], du[3][3] = {};
            auto wt = pc.weight;
            i64 v[3];
            auto cond = pc.cond;
            double f[3] = {cond.u, cond.v, -cond.w};
            for (int i = 0; i < 3; i++) {
                double x = f[i]*0x1p40;
                if (!(abs(x) <= 0x1p48)) return false;
                v[i] = llround(x);
                if (v[i] != x) return false;
            }
            for (int g = 0; g < 3; g++) {
                double x = wt[g]*pc.mu*0x1p40;
                if (!(x >= 0. && x < 0x1p54)) return false;
                mu[g] = llround(x);
                for (int i = 0; i < 3; i++) du[g][i] = i64(wide(mu[g])*v[i]/(wide(1)<<40));
            }
            for (const Group &g : C.G) if (g.n == 14) {
                if (g.i == 44) {
                    for (int a = 0; a < 14; a++) B[g.u[a]] = 1LL<<28;
                    continue;
                }
                int p = L0.of[g.i], i = L0.offset[g.i], j = L0.offset[g.j];
                i64 d[3] = {};
                for (int a = 0; a < 2; a++) {
                    double x = (wt[a]-.25)*pc.M[p][i][j]*0x1p40;
                    if (!(abs(x) < 0x1p54)) return false;
                    d[a] = llround(x);
                    d[2] -= d[a];
                }
                if (p < 4 && i >= 6 && j >= 6) for (int a = 0; a < 3; a++) d[a] += du[a][i + j - 12];
                for (int a = 0; a < 14; a++) B[g.u[a]] += d[C.fam(a)];
            }
            return true;
        }
    };
}

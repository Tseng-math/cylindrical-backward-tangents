// Integer diagonal scaling and successive subtraction of rank-one forms.
// The two floating-point guesses must satisfy all integer inequalities.
#pragma once
#include "checker.h"
namespace qproof {
    // Non-pivoted Cholesky witness for 2^-40/den integer blocks.
    // Input entries absolute <=2^62 and error <=err*2^-40.
    inline bool verifycol(const IntVec &B, int err = 16, int den = 96) {
        constexpr int N = 48;
        constexpr int64_t L = int64_t(1)<<28;
        alignas(64) int64_t E[N], Q[N], A[N][N];
        for (auto blk : C.B) {
            int n = blk.n;
            auto *v = B.data() + blk.o;
            assert(n <= N);
            int64_t shift = int64_t(n)*den*(err + 2);
            int64_t margin = int64_t(n)*(L + 1) + L;
            for (int i = 0; i < n; i++) {
                int64_t a = v[i*(i + 3)/2] - shift;
                if (a <= 0 || a > int64_t(1)<<62) return false;
                E[i] = (65 - __builtin_clzll(uint64_t(a - 1)|1))/2;
                for (int j = 0; j <= i; j++) {
                    int64_t b;
                    b = v[i*(i + 1)/2 + j] - (i == j ? shift : 0);
                    int64_t d = E[i] + E[j], cap = int64_t(1)<<d;
                    if (b< -cap || b > cap) return false;
                    A[j][i] = (b*(int64_t(1)<<(62 - d)))>>6;
                }
            }
            for (int k = 0; k < n; k++) {
                int64_t a = A[k][k];
                if (a <= margin) return false;
                int64_t p = int64_t(std::sqrt(double(a - margin)));
                if (p < 1 || p > L || a - p*p < n*(L + 1)) return false;
                double inv = 1./double(p);
                for (int j = k + 1; j < n; j++) {
                    int64_t x = A[k][j];
                    int64_t w = int64_t(std::nearbyint(x*inv));
                    if (w< -L || w>L || std::abs(x - w*p) > L) return false;
                    Q[j] = w;
                }
                for (int i = k + 1; i < n; i++) {
                    int64_t x = Q[i];
#pragma GCC ivdep
                    for (int j = i; j < n; j++) A[i][j] -= x*Q[j];
                }
            }
        }
        return true;
    }
}

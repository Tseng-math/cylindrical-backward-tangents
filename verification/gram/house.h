// Floating-point search only. Householder reduction and low eigenvectors
// accelerate the projected iteration. No test in this file certifies a label.
#pragma once
#include <algorithm>
#include <cmath>
namespace eigen44 {
    constexpr int N = 48;
    struct Spec {
        alignas(64) double A[N][N], P[N][N], D[N], E[N], z[N], y[N];
        int n, k;
        bool chol(const double *v, double m) {
            for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) A[j][i] = *v++;
            for (int i = 0; i < n; i++) {
                double a = A[i][i] - m;
                if (!(a > 0.)) return false;
                double iv = 1./std::sqrt(a);
                for (int j = i + 1; j < n; j++) A[i][j] *= iv;
                for (int j = i + 1; j < n; j++) {
                    double b = A[i][j];
                    for (int r = j; r < n; r++) A[j][r] -= b*A[i][r];
                }
            }
            return true;
        }
        void reduce(const double *v) {
            for (int i = 0; i < n; i++) {
                for (int j = 0; j <= i; j++) A[i][j] = A[j][i] = *v++;
                std::fill(P[i], P[i] + n, 0.);
                P[i][i] = 1.;
            }
            for (int i = 0; i < n - 2; i++) {
                D[i] = A[i][i];
                double *u = A[i];
                double d = 0.;
                int r = i + 1;
#pragma omp simd reduction(+:d)
                for (int j = r; j < n; j++) d += u[j]*u[j];
                double a = std::copysign(std::sqrt(d), u[r]);
                E[i] = -a;
                if (!(d > 1.e-60)) {
                    std::fill(u + r, u + n, 0.);
                    continue;
                }
                double b = 1./std::sqrt(d + a*u[r]);
                u[r] += a;
                for (int j = r; j < n; j++) u[j] *= b;
                double c = 0.;
                for (int j = r; j < n; j++) {
                    double h = 0.;
#pragma omp simd reduction(+:h)
                    for (int l = r; l < n; l++) h += A[j][l]*u[l];
                    z[j] = h;
                    c += h*u[j];
                }
                c *= .5;
                for (int j = r; j < n; j++) z[j] -= c*u[j];
                for (int j = r; j < n; j++) {
                    double w = z[j], v = u[j];
                    for (int l = r; l < n; l++) A[j][l] -= v*z[l] + w*u[l];
                }
            }
            if (n > 1) {
                D[n - 2] = A[n - 2][n - 2];
                E[n - 2] = A[n - 2][n - 1];
            }
            D[n - 1] = A[n - 1][n - 1];
            E[n - 1] = 0.;
        }
#include "sturm.inc"
        bool ql() {
            for (int l = 0; l < n; l++) {
                for (int iter = 0; ; iter++) {
                    if (iter>60) return false;
                    int m = l;
                    while (m + 1<n && std::abs(E[m]) > 1.e-11) m++;
                    if (m == l) break;
                    double g = (D[l + 1] - D[l])/(2.*E[l]), r = std::sqrt(1.+g*g);
                    g = D[m] - D[l] + E[l]/(g + std::copysign(r, g));
                    double s = 1., c = 1., p = 0.;
                    for (int i = m - 1; i >= l; i--) {
                        double f = s*E[i], b = c*E[i];
                        r = std::sqrt(f*f + g*g);
                        E[i + 1] = r;
                        if (!(r > 1.e-80)) return false;
                        double t = 1./r;
                        s = f*t;
                        c = g*t;
                        g = D[i + 1] - p;
                        r = (D[i] - g)*s + 2.*c*b;
                        p = s*r;
                        D[i + 1] = g + p;
                        g = c*r - b;
                        for (int j = 0; j < n; j++) {
                            double x = P[i][j], y = P[i + 1][j];
                            P[i + 1][j] = s*x + c*y;
                            P[i][j] = c*x - s*y;
                        }
                    }
                    D[l] -= p;
                    E[l] = g;
                    E[m] = 0.;
                }
            }
            return true;
        }
        double project(int size, const double *X, double *Z, double t) {
            n = size;
            if (chol(X, t*.25)) return 1.e9;
            reduce(X);
            if (!small(t)) {
                reduce(X);
                if (!ql()) return - 1.e90;
            }
            double lo = 1.e9;
            for (int i = 0; i < n; i++) {
                lo = std::min(lo, D[i]);
                if (!(D[i] < t)) continue;
                auto u = P[i];
                for (int j = n - 3; j >= 0; j--) {
                    auto w = A[j];
                    double a = 0.;
#pragma omp simd reduction(+:a)
                    for (int l = j + 1; l < n; l++) a += u[l]*w[l];
                    for (int l = j + 1; l < n; l++) u[l] -= a*w[l];
                }
                int ix = 0;
                for (int j = 0; j < n; j++) {
                    double a = (t - D[i])*u[j];
                    for (int l = 0; l <= j; l++) Z[ix + l] += a*u[l];
                    ix += j + 1;
                }
            }
            return lo;
        }
    };
}

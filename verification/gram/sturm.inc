// Search for up to eight low eigenvectors of the reduced tridiagonal form.
// A failed approximation falls back to the full orthogonal iteration.
bool small(double t) {
    alignas(64) double L[8], U[8], B[8], X[8], W[8], Y[8];
    alignas(64) long long num[8];
    double lo = 1.e60;
    double E2[48];
    for (int i = 0; i < n; i++) {
        lo = std::min(lo, D[i] - std::abs(E[i]) - (i ? std::abs(E[i - 1]) : 0.));
        E2[i] = E[i]*E[i];
    }
    int size = 0;
    for (int step = -1; step<31; step++) {
        for (int j = 0; j < 8; j++) {
            if (step<0) {
                L[j] = lo-1.e-10;
                U[j] = t;
            }
            B[j] = (step<0 ? t : (L[j] + U[j])*.5);
            X[j] = 1.;
            Y[j] = D[0] - B[j];
            num[j] = Y[j] < 0.;
        }
        for (int i = 1; i < n; i++) {
#pragma omp simd
            for (int j = 0; j < 8; j++) {
                double w = (D[i] - B[j])*Y[j] - E2[i - 1]*X[j];
                num[j] += ((w<0.) != (Y[j] < 0.));
                X[j] = Y[j];
                Y[j] = w;
            }
        }
        if (step<0) {
            size = int(num[0]);
            if (size<1 || size>8) return false;
        }
        for (int j = 0; j < 8; j++) {
            if (num[j] > j) U[j] = B[j];
            else L[j] = B[j];
        }
    }
    for (int j = 0; j < size; j++) {
        double lam = (L[j] + U[j])*.5;
        if (j && lam - U[j - 1] < 1.e-7) return false;
        auto u = P[j];
        double b = 1.;
        for (int i = 0; i < n; i++) {
            y[i] = b = (D[i] - lam - (i ? E2[i - 1]/b : 0.));
            if (std::abs(b) < 1.e-20) return false;
        }
        double best = 1.e20;
        int k = -1;
        for (int i = n - 1; i >= 0; i--) {
            double h = (i == n - 1 ? 0. : E2[i]/b);
            z[i] = b = D[i] - lam - h;
            if (std::abs(b) < 1.e-20) return false;
            if (std::abs(y[i] - h) < best) {
                best = std::abs(y[i] - h);
                k = i;
            }
        }
        if (k < 0) return false;
        u[k] = 1.;
        for (int i = k - 1; i >= 0; i--) u[i] = -E[i]/y[i]*u[i + 1];
        for (int i = k + 1; i < n; i++) u[i] = -E[i - 1]/z[i]*u[i - 1];
        double a = 0.;
        for (int i = 0; i < n; i++) a += u[i]*u[i];
        if (!(a < 1.e30)) return false;
        a = 1./std::sqrt(a);
        for (int i = 0; i < n; i++) u[i] *= a;
        if (best*a > 1.e-6) return false;
        for (int k = 0; k < j; k++) {
            double h = 0.;
            for (int i = 0; i < n; i++) h += P[k][i]*u[i];
            if (std::abs(h) > 1.e-5) return false;
        }
    }
    for (int j = 0; j < n; j++) D[j] = j < size ? (L[j] + U[j])*.5 : t + 1.;
    return true;
}

// Floating-point probes of coordinate frames can terminate an unsuccessful
// search early. No probe proves positivity or removes a retained label.
#pragma once
#include "ray.h"
namespace proof {
    using Axis = std::pair<int, int>;
    constexpr double impossible = -1.e7;
    struct Pivot {
        int idx[8][8][8][3];
        Pivot(int a, int b, int c) {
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
                int n = len[p];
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
                    b[p] = U[7][6]*U[7][6];
                    c[p] = U[7][7];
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
    static const vector<Pivot> axes0 = []() {
        vector<Pivot>v;
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) if (i != j) v.emplace_back(i, 4 + j, wedge(i, j));
        return v;
    }();
    double probe(const i64 *Q, bool center) {
        double ans = 1.e30;
        for (auto &v : axes0) ans = min(ans, v.eval(Q, center));
        return ans;
    }
}

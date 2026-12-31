// Directional elevation to degree 16 and exact division by 16 rho^2
// followed by a single rounded integer division.
#pragma once
#include "clock.h"
#include "layout.h"
namespace proof {
    constexpr int D = 16, DR = D - 2, DZ = 10, NRAW = 7716;
    using Node = bern::Node;
    using Dirs = array<int, 4>;
    using Raw = array<i64, NRAW>;
    using Family = array<Raw, DR + 1>;
    struct Angle {
        Dirs direction;
        vector<pair<int, int>> data[DR + 1];
    };
    struct Domain {
        vector<Angle> dirs;
        Domain() {
            assert(NRAW == bern::L.stride);
            for (auto &v : bern::nodes) if (v.a[4] == 0) {
                Angle G;
                for (int i = 0; i < 4; i++) G.direction[i] = v.a[i];
                for (int k = 0; k < bern::NL; k++) {
                    auto &w = bern::nodes[k];
                    if (w.a[4] > DR) continue;
                    int x = 1;
                    for (int i = 0; i < 4; i++) {
                        if (w.a[i] > v.a[i]) {
                            x = 0;
                            break;
                        }
                        x *= bern::binom(v.a[i], w.a[i]);
                    }
                    if (x) G.data[DR - w.a[4]].emplace_back(k, x);
                }
                for (int d = 0; d <= DR; ++d) {
                    int sum = 0;
                    for (auto [index, c] : G.data[d]) sum += c;
                    assert(sum == bern::binom(D, d + 2));
                }
                assert((dirs.size() < 153) == (G.direction[0] == 0));
                dirs.emplace_back(std::move(G));
            }
            assert(dirs.size() == 969);
        }
        void init(const bern::Table &T, int row, Family &U) const {
            auto raw = T.source();
            auto ang = dirs.data() + row;
            for (int d = 0; d <= DR; d++) {
                auto& terms = ang->data[d];
                // Angular degree elevation, radial division by 16 r².
                int denom = bern::binom(D, d + 2)*(d + 2)*(d + 1);
                wide sum[NRAW] = {};
                for (auto [k, c] : terms) {
                    auto *p = raw + k*NRAW;
                    for (int i = 0; i < NRAW; i++) sum[i] += wide(c)*p[i];
                }
                for (int i = 0; i < NRAW; i++) {
                    wide h = (sum[i]*15 + denom/2)/denom;
                    if (h >= (wide(1)<<58) || h <= -(wide(1)<<58)) abort();
                    U[d][i] = i64(h);
                }
            }
        }
    };
    inline const Domain domain;
}

// Compression by simultaneous coordinate signs. Each slot stores the
// permitted responses to perturbations of the principal curvature frame.
#pragma once
#include "bern.h"
#include <vector>
#include <cstdio>
#include <cstdlib>
namespace bern {
    static constexpr int EX = 46, EXG = 59;
    static constexpr int M = 44;
    static constexpr int ii[6] = {0, 0, 0, 1, 1, 2};
    static constexpr int jj[6] = {1, 2, 3, 2, 3, 3};
    static constexpr int sg[6] = {1, -1, 1, 1, -1, 1};
    inline int ix(int a, int b) {
        if (a > b) return ix(b, a);
        return a == 0 ? b - 1 : (a == 1 ? b + 1 : 5);
    }
    inline int par(int a) {
        return a < 32 ? (1<<(a/8)) : (15^(1<<((a - 32)/3)));
    }
    struct Slot {
        int i, j; // physical rows, i>=j
        int code; // 0: aligned parity, 2: mask2, 4: mask4
        int odd; // odd z powers iff y index exactly once
        int len; // z powers per T/W derivative
        int n; // count T,W components
        int offset, step;
        int a, b, A, B; // T and W direction indices (code=2)
    };
    struct Layout {
        std::vector<Slot> slots;
        int stride = 0, quad = 0;
        Layout() {
            for (int i = 0; i < M; i++) for (int j = 0; j <= i; j++) {
                int mask = par(i)^par(j);
                Slot s = {};
                s.i = i;
                s.j = j;
                s.code = __builtin_popcount(mask);
                s.odd = (i < 32 && i % 8 == 7)^(j < 32 && j % 8 == 7);
                s.n = (s.code == 0 ? 5 : 2);
                s.len = 3 - s.odd;
                s.offset = stride;
                s.step = (s.code == 0 ? s.len + 1 : 0) + s.n*s.len;
                stride += s.step;
                if (s.code == 2) {
                    s.a = __builtin_ctz(mask);
                    s.b = __builtin_ctz(mask^(1<<s.a));
                    int c = __builtin_ctz(15^mask);
                    s.A = ix(c, s.a);
                    s.B = ix(c, s.b);
                }
                slots.push_back(s);
            }
            quad = stride;
            stride += 24;
            assert(slots.size() == 990);
        }
    };
    inline const Layout L;
}

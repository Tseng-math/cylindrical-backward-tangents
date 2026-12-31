// Optional extra centred-chart correction by a sum of squares of the
// four vanishing horizontal constraints.
#pragma once
#include "work.h"
namespace proof {
    inline void transverse(IntVec &Y, const i64 *Q, int scale, bool dual) {
        memcpy(Y.data(), Q, C.size*sizeof(i64));
        assert(scale >= 18 && scale <= 45);
        i64 a = i64(1)<<scale;
        if (dual) {
            for (int k = 0; k < 4; k++) {
                for (int i = 0; i < 4; i++) if (i != k) for (int j = 0; j <= i; j++) if (j != k) {
                    int x = wedge(i, k) - 8, y = wedge(j, k) - 8;
                    int s = (i < k ? 1 : -1)*(j < k ? 1 : -1)*bern::sg[x]*bern::sg[y];
                    int q = C.pos[13 - x][i*8 + 7][13 - y][j*8 + 7];
                    assert(q >= 0);
                    Y[q] += s*a;
                }
            }
        }
    }
}

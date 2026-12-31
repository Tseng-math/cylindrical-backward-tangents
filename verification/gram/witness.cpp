// Unit tests for the two integer residual checks and the allowed Gram changes.
#include "nullhor.h"
#include "transverse.h"

using namespace proof;

namespace {

void margins() {
    Exact witness;
    for (int d : {1, 96}) {
        auto &u = witness.B;
        u.fill(0);
        for (auto block : C.B)
            for (int i = 0; i < block.n; ++i)
                u[block.o + i*(i + 3)/2] = i64(d) << 40;
        assert(verifycol(u, MAXERR, d));
        if (d == 96) assert(witness.verify(MAXERR));
        const auto block = C.B.front();
        assert(block.n > 1);
        // Exactly at the tolerance, strict positivity must fail.
        u[block.o] = i64(block.n)*d*(MAXERR + 2);
        assert(!verifycol(u, MAXERR, d));
        if (d == 96) assert(!witness.verify(MAXERR));
        u[block.o] = i64(d) << 40;
        u[block.o + 1] = i64(d) << 41;
        assert(!verifycol(u, MAXERR, d));
        if (d == 96) assert(!witness.verify(MAXERR));
    }
}

// Test the difference on the three tensor products. Both vectors have
// length 5 and are orthogonal, so the common denominator is 25.
wide difference(const IntVec &u, const IntVec &base, int d, bool slack) {
    int p[4] = {1, 2, -2, 4}, q[4] = {2, -1, 4, 2};
    int a[14], w[45];
    for (int i = 0; i < 44; ++i) w[i] = (17*i + 5) % 19 - 9;
    for (int i = 0; i < 4; ++i) {
        a[i] = 5*p[i];
        a[i + 4] = 5*q[i];
        w[8*i + 6] = i == 0 ? (slack ? 3 : 5) : 0;
        w[8*i + 7] = p[i];
    }
    w[44] = slack ? 4 : 0;
    int n = 8;
    for (int i = 0; i < 4; ++i)
        for (int j = i + 1; j < 4; ++j)
            a[n++] = p[i]*q[j] - p[j]*q[i];
    wide sum = 0;
    for (int i = 0; i < 14; ++i) for (int j = 0; j < 14; ++j) {
        for (int r = 0; r < 45; ++r) for (int s = 0; s < 45; ++s) {
            int k = C.pos[i][r][j][s];
            if (k >= 0)
                sum += (wide(u[k]) - wide(d)*base[k])*a[i]*w[r]*a[j]*w[s];
        }
    }
    return sum;
}

void corrections(bool centred) {
    IntVec base;
    PC proposal;
    Vec input;
    for (int i = 0; i < C.size; ++i) {
        base[i] = (17*i + 3) % 31 - 15;
        proposal.data[i] = ldexp(double((41*i + 9) % 47 - 23), -10);
    }
    for (int a = 0; a < 14; ++a)
        base[C.pos[a][44][a][44]] = 0;
    for (int i = 0; i < C.size; ++i) input[i] = ldexp(double(base[i]), -40);
    proposal.setup(input.data(), centred ? Bound{0, 0, 0} : Bound{1, 0, 1});
    proposal.mu = centred ? 0 : 0.375;
    proposal.weight[0] = proposal.weight[2] = 0.25;
    proposal.weight[1] = 0.5;
    Exact exact;
    Rapid rapid;
    assert(exact.kernel(base.data(), proposal));
    assert(rapid.direct(base.data(), proposal));
    if (centred) {
        HorSolve horizontal;
        assert(horizontal.exact(exact.B, 96));
        assert(horizontal.exact(rapid.B, 1));
        IntVec shifted;
        transverse(shifted, base.data(), 35, true);
        assert(difference(shifted, base, 1, false) == 0);
    }
    assert(difference(exact.B, base, 96, !centred) == 0);
    assert(difference(rapid.B, base, 1, false) == 0);
}

} // namespace

int main() {
    margins();
    corrections(true);
    corrections(false);
    cout << "Integer tolerance and Gram correction tests passed." << endl;
}

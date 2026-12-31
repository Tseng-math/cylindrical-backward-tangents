// Evaluate stored Bernstein data at three dyadic interior or seam points.
// This diagnostic exports matrices to an independent tensor calculation.
#include "work.h"
#include <fstream>

using namespace proof;

namespace {

using WideRow = array<wide, NRAW>;
constexpr int radial_bits = 14;
constexpr int angular_bits = 32;

// theta = (1,1,1,1)/4. At the chart seam take the appropriate
// endpoint of the radial interval. Also test the upper interval midpoint.
void rows(Chart &chart, Raw &seam, Raw &middle) {
    WideRow first{}, second{};
    Family values;
    wide norm = 0;
    assert(domain.dirs.size() == 969);
    for (int a = 0; a < 969; ++a) {
        chart.init(a, values);
        int left = 16;
        wide weight = 1;
        for (int count : domain.dirs[a].direction) {
            weight *= bern::binom(left, count);
            left -= count;
        }
        assert(left == 0 && weight > 0 && weight <= (wide(1) << angular_bits));
        norm += weight;
        for (int j = 0; j < NRAW; ++j)
            first[j] += weight * values[chart.center ? DR : 0][j];
        if (!chart.center) {
            for (int r = 0; r <= DR; ++r) {
                wide factor = weight * bern::binom(DR, r);
                for (int j = 0; j < NRAW; ++j)
                    second[j] += factor * values[r][j];
            }
        }
    }
    assert(norm == (wide(1) << angular_bits));
    for (int j = 0; j < NRAW; ++j) {
        seam[j] = i64(first[j] >> angular_bits);
        middle[j] = i64(second[j] >> (angular_bits + radial_bits));
    }
}

// z = 1/2, v = 3/4 and h = (1,1,2)/4. Sum the emitted array entries with
// exact multinomial weights, with one final downward rounding.
void evaluate(Chart &chart, const Raw &row, ostream &out, const char *tag) {
    IntVec Q;
    array<wide, NC> total{};
    int norm = 0;
    constexpr int bary[3] = {1, 1, 2};
    for (int z = 0; z <= 10; ++z) {
        for (int v = 0; v < 3; ++v) {
            for (int h = 0; h < 6; ++h) {
                int weight = bern::binom(10, z) * bern::binom(2, v);
                for (int k = 0; k < v; ++k) weight *= 3;
                int i = hp[h], j = kp[h];
                weight *= bary[i] * bary[j] * (i == j ? 1 : 2);
                norm += weight;
                chart.emit(row, z, v, h, Q);
                for (int k = 0; k < C.size; ++k)
                    total[k] += wide(weight) * Q[k];
            }
        }
    }
    assert(norm == (1 << 18) && C.size == 8750);
    out << tag << ' ' << C.size << '\n';
    vector<int> seen(C.size);
    for (int a = 0; a < 14; ++a) {
        for (int i = 0; i < 45; ++i) {
            for (int b = 0; b <= a; ++b) {
                for (int j = 0; j < (a == b ? i + 1 : 45); ++j) {
                    int k = C.pos[a][i][b][j];
                    if (k < 0) continue;
                    assert(k < C.size && seen[k] == 0);
                    seen[k] = 1;
                    out << a << ' ' << i << ' ' << b << ' ' << j << ' '
                        << i64(total[k] >> 18) << '\n';
                }
            }
        }
    }
    assert(accumulate(seen.begin(), seen.end(), 0) == C.size && out);
}

} // namespace

int main(int argc, char **argv) {
    assert(argc == 4);
    ofstream out(argv[3]);
    assert(out);
    Raw seam, middle;
    for (int code : {1, 2}) {
        Chart chart(argv[code], code);
        rows(chart, seam, middle);
        evaluate(chart, seam, out, code == 1 ? "centred" : "boosted");
        if (code == 2) evaluate(chart, middle, out, "midpoint");
    }
    out.close();
    assert(out);
}

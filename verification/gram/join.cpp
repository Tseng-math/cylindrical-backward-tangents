// Recover a signed numerator from two residues, verify the third, then
// round to 2^-46. The moduli, coefficient and denominator bounds in
// limits.py and bounds.cpp imply uniqueness before rounding.
#include "arith.h"
#include "layout.h"
#include <fstream>
#include <iostream>
#include <string>
#include <cmath>
#include <vector>
#include <iomanip>
using namespace std;
using namespace bern;
static constexpr u64 p = Mod<1>::Q, q = Mod<31>::Q, r = Mod<45>::Q;
static constexpr u128 PQ = u128(p)*q;
static constexpr Mod<31> inv = Mod<31>(p%q).inv();
int main(int argc, char **argv) {
    assert(argc == 2);
    string name(argv[1]);
    u128 A = u128(3072)*5*10000000;
    for (int k = 1; k <= DL; k++) A *= k;
    assert(A<(u128(1)<<103));
    ifstream f1(name+".1", ios::binary), f2(name+".31", ios::binary), f3(name+".45", ios::binary);
    assert(f1 && f2 && f3);
    ofstream target(name+".bern", ios::binary);
    assert(target);
    u64 peak = 0;
    int mi = 0, mj = 0;
    vector<u64>a(L.stride), b(L.stride), c(L.stride);
    vector<int64_t>out(L.stride);
    for (int i = 0; i < NL; i++) {
        f1.read((char*) a.data(), L.stride*8);
        f2.read((char*) b.data(), L.stride*8);
        f3.read((char*) c.data(), L.stride*8);
        assert(f1 && f2 && f3);
        for (int j = 0; j < L.stride; j++) {
            u64 x = a[j], y = b[j];
            Mod<31> t = Mod<31>(y) - Mod<31>(x%q);
            t *= inv;
            u128 v = u128(x) + u128(p)*t.a;
            bool neg = v > PQ/2;
            if (neg) v = PQ - v;
            if (v%r != (neg ? (r - c[j])%r : c[j])) {
                cerr<<"CRT range or denominator failure "<<i<<" "<<j<<endl;
                return 2;
            }
            if (v > 424*A) {
                cerr<<"Exact coefficient out of range at "<<i<<","<<j<<endl;
                return 3;
            }
            u128 w = v/A;
            v %= A;
            for (int k = 0; k < 2; k++) {
                v<<=EX/2;
                w = (w<<(EX/2)) + v/A;
                v %= A;
            }
            if (2*v >= A) w++;
            if (w>peak) {
                mi = i;
                mj = j;
                peak = w;
            }
            if (w>(u128(424)<<EX)) {
                cerr<<"range at "<<i<<" "<<j<<endl;
                return 3;
            }
            out[j] = neg ? -int64_t(w) : int64_t(w);
        }
        target.write((char*) out.data(), L.stride*8);
    }
    target.close();
    assert(target);
    cerr<<"peak "<<ldexp(double(peak), -EX)<<" at "<<mi<<","<<mj<<endl;
}

// Evaluate the same expression tree as combo.cpp in a majorant arithmetic.
// l,z,r track degrees, with weight 2 in z per curvature input. The denominator
// divides 2^p 3^q (10^7)^m 5^d. c bounds the summed coefficient norm.
#include "rcore.h"
#include <iostream>
using namespace std;

// Upper bounds on degrees, coefficients and denominators.
struct B {
    int l = 0, z = 0, r = 0, p = 0, q = 0, m = 0, d = 0;
    u128 c = 0;
    static constexpr u128 cap = u128(1)<<62;
    B(int a = 0) : c(abs(a)) {}
    B(int i, int j, int k, int C) : l(i), z(j), r(k), p(k ? 2 : 0), q(k ? 1 : 0), c(C) {}
    static B frac(int x, int y) {
        assert(y == 2 || y == 4 || y == 5 || y == 10000000);
        B b((abs(x) + y - 1)/y);
        if (y == 2) b.p = 1;
        if (y == 4) b.p = 2;
        if (y == 10000000) b.m = 1;
        if (y == 5) b.d = 1;
        return b;
    }
    explicit operator bool() const {
        return c != 0;
    }
    B operator-() const {
        return *this;
    }
    B&operator+=(const B &b) {
        if (!b.c) return *this;
        l = max(l, b.l);
        z = max(z, b.z);
        r = max(r, b.r);
        p = max(p, b.p);
        q = max(q, b.q);
        m = max(m, b.m);
        d = max(d, b.d);
        c += b.c;
        assert(c < cap);
        return *this;
    }
    B&operator-=(const B &b) {
        return *this += b;
    }
    B&operator*=(const B &b) {
        if (!c || !b.c) {
            *this = 0;
            return *this;
        }
        l += b.l;
        z += b.z;
        r += b.r;
        p += b.p;
        q += b.q;
        m += b.m;
        d += b.d;
        c *= b.c;
        assert(c < cap);
        return *this;
    }
    friend B operator+(B a, const B &b) {
        return a += b;
    }
    friend B operator-(B a, const B &b) {
        return a += b;
    }
    friend B operator*(B a, const B &b) {
        return a *= b;
    }
    void check(int L, int Z, int R) const {
        assert(l <= L && z <= Z && r <= R && p <= 10 && q <= 1 && d <= 1 && m <= 1);
        assert(c <= 1000000000000LL);
    }
};
int main() {
    Core<B>::Input x;
    x.z = B(0, 1, 0, 1);
    for (int i = 0; i < 4; i++) {
        x.l[i] = B(1, 0, 0, 1);
        x.s[i] = B(2, 0, 0, 1);
        for (auto &a : x.K[i]) for (auto &b : a) for (auto &k : b) k = B(0, 2, 1, 3);
    }
    Core<B>::Coeff c;
    B V[44][44], T[24], t = 4;
    for (auto a : x.l) t -= a;
    Core<B>::quad(x, c, T);
    for (auto a : T) {
        a.check(14, 0, 0);
        (t*t*a).check(16, 0, 0);
    }
    for (int i = 0; i < 2; i++) {
        Core<B>::calc(x, c, V, i == 1);
        for (auto &a : V) for (auto b : a)(b + b).check(i ? 16 : 14, 4, 1);
    }
    cout<<"Degree and coefficient bounds verified."<<endl;
}

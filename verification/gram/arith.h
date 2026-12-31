// Reduction modulo 2^61 - G by folding the high limb. The only moduli
// instantiated have G in {1,31,45}. Every inverse is checked by multiplication.
#pragma once
#include <cstdint>
#include <cassert>
#ifdef NDEBUG
#error "Assertions are part of the verification."
#endif

using u64 = uint64_t;
using u128 = unsigned __int128;
using i128 = __int128;
template<int G> struct Mod {
    static constexpr u64 Q = (u64(1)<<61) - G;
    static constexpr u64 MASK = (u64(1)<<61) - 1;
    u64 a;
    constexpr Mod() : a(0) {}
    constexpr Mod(long long v) : a(v >= 0 ? v : Q + v) {}
    static constexpr Mod raw(u64 v) {
        Mod x;
        x.a = v;
        return x;
    }
    explicit operator bool() const {
        return a != 0;
    }
    constexpr Mod operator-() const {
        return raw(a ? Q - a : 0);
    }
    constexpr Mod&operator+=(Mod x) {
        a += x.a;
        if (a >= Q) a -= Q;
        return *this;
    }
    constexpr Mod&operator-=(Mod x) {
        if (a < x.a) a += Q;
        a -= x.a;
        return *this;
    }
    constexpr Mod&operator*=(Mod x) {
        u128 m = u128(a)*x.a;
        if constexpr(G == 1) {
            a = u64(m>>61) + (u64(m)&MASK);
        }
        else {
            u128 v = (u64(m)&MASK) + u128(u64(m>>61))*G;
            a = (u64(v)&MASK) + u64(v>>61)*G;
        }
        if (a >= Q) a -= Q;
        return *this;
    }
    friend constexpr Mod operator+(Mod x, Mod y) {
        return x += y;
    }
    friend constexpr Mod operator-(Mod x, Mod y) {
        return x -= y;
    }
    friend constexpr Mod operator*(Mod x, Mod y) {
        return x *= y;
    }
    constexpr Mod pow(u64 n) const {
        Mod r = 1, s = *this;
        for (; n; n>>=1, s *= s) if (n &1) r *= s;
        return r;
    }
    constexpr Mod inv() const {
        assert(a);
        Mod b = pow(Q - 2);
        assert((b*(*this)).a == 1);
        return b;
    }
    static constexpr Mod frac(long long x, long long y) {
        return Mod(x)*Mod(y).inv();
    }
};

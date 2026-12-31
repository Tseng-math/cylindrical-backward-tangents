// Degree-16 simplex nodes and interfaces for the three angular arrays.
#pragma once
#include <array>
#include <cstdint>
#include <memory>
#include <cassert>
#ifdef NDEBUG
#error "Assertions are part of the verification."
#endif

namespace bern {
    static constexpr int DL = 16, DZ = 10, NL = 4845, FRAC = 40;
    struct Node {
        int a[5];
    };
    inline const std::array<Node, NL> nodes = []() {
        std::array<Node, NL> v{};
        int n = 0;
        for (int a = 0; a <= DL; a++) for (int b = 0; b <= DL - a; b++)
            for (int c = 0; c <= DL - a - b; c++) for (int d = 0; d <= DL - a - b - c; d++)
                v[n++] = {{a, b, c, d, DL - a - b - c - d}};
        assert(n == NL);
        return v;
    }();
    constexpr int binom(int n, int k) {
        int b = 1;
        for (int i = 1; i <= k; i++) b = b*(n + 1 - i)/i;
        return b;
    }
    inline int locate(Node v) {
        int n = DL, t = 0;
        for (int i = 0; i < 4; i++) {
            t += binom(n + 4 - i, 4 - i) - binom(n - v.a[i] + 4 - i, 4 - i);
            n -= v.a[i];
        }
        assert(n == v.a[4]);
        return t;
    }
    using Pos = const int (*)[45][14][45];
    struct Shape {
        int64_t t[4][2][4], q[5][4];
    };
    const Shape& theta(int j, int u, int ht, int shift);
    extern thread_local const Shape* override_;
    class Table {
        struct Impl;
        std::shared_ptr<Impl> p;
        void base(int r, int j, int u, int h, int k, int64_t *out, Pos pos, int size, int64_t *mean, int shift) const;
    public:
        void lorentz(int r, int j, int u, int h, int k, int64_t *out, Pos pos, int size) const;
        explicit Table(const char *path);
        explicit Table(const int64_t *raw);
        const int64_t *source() const;
        void emit(int r, int j, int u, int h, int k, int64_t *out, Pos pos, int size, int64_t *mean = nullptr) const;
    };
}

// Join separately interpolated singular-value and angular factors.
// The product scale is 2^-105. Round to 2^-40 only after contraction.
#include "layout.h"
#include <stdexcept>
#include <cstring>
#include <sys/mman.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/stat.h>
namespace bern {
    using B = int64_t;
    using A = __int128;
    thread_local const Shape* override_ = nullptr;
    static constexpr Shape sh[] = {
#include "shape.inc"
        ,
#include "boost.inc"
    };
    static_assert(sizeof(sh)/sizeof(Shape) == 594);
    const Shape& theta(int j, int u, int ht, int shift) {
        return sh[shift*198 + (u*6 + ht)*(DZ + 1) + j];
    }
    struct Table::Impl {
        const B *a;
        size_t len;
        explicit Impl(const B *raw) : a(raw), len(0) {}
        explicit Impl(const char *file) : len(size_t(NL)*L.stride*sizeof(B)) {
            int f = open(file, O_RDONLY);
            if (f < 0) throw std::runtime_error("unable to open Bernstein file");
            struct stat st{};
            if (fstat(f, &st) || st.st_size != off_t(len)) {
                close(f);
                throw std::runtime_error("wrong Bernstein file size");
            }
            void*v = mmap(nullptr, len, PROT_READ, MAP_SHARED, f, 0);
            close(f);
            if (v == MAP_FAILED) throw std::runtime_error("mmap failed");
            a = (const B*) v;
        }
        ~Impl() {
            if (len) munmap((void*) a, len);
        }
    };
    Table::Table(const B *raw) : p(std::make_shared<Impl>(raw)) {}
    const B *Table::source() const {
        return p->a;
    }
    Table::Table(const char *file) : p(std::make_shared<Impl>(file)) {}
    static inline A dot(const B *a, const B *b, int n) {
        A r = A(a[0])*b[0] + A(a[1])*b[1];
        if (n > 2) r += A(a[2])*b[2];
        if (n == 4) r += A(a[3])*b[3];
        return r;
    }
    static inline B fixed(A a) {
        constexpr int D = EX + EXG - FRAC;
        return B((a + (A(1)<<(D - 1)))>>D);
    }
    // The five scalar weights pair with the Ricci-square, curvature-Ricci,
    // scalar-times-Ricci and the two exterior-square operators.
    struct Corr {
        A avg = 0, x[4] = {}, y[4] = {}, w[6] = {};
        Corr(const B *b, const Shape &h) {
            for (int n = 0; n < 5; n++) {
                const B *v = b + (n < 3 ? n*4 : 12 + (n - 3)*6);
                int count = n < 3 ? 4 : 6;
                B sum = 0;
                for (int i = 0; i < count; i++) sum += v[i];
                avg += A(sum)*h.q[n][0];
                B a[4] = {};
                if (n < 3) for (int i = 0; i < 4; i++) a[i] = 4*v[i] - sum;
                else {
                    for (int i = 0; i < 6; i++) {
                        a[ii[i]] += v[i];
                        a[jj[i]] += v[i];
                        w[i] += A(3*(v[i] + v[5 - i]) - sum)*h.q[n][3]/3;
                    }
                    for (auto &d : a) d = 4*d - 2*sum;
                }
                for (int i = 0; i < 4; i++) {
                    x[i] += A(a[i])*h.q[n][1]/4;
                    y[i] += A(a[i])*h.q[n][2]/4;
                }
            }
        }
    };
    void Table::base(int r, int j, int u, int h, int k, B *out, Pos pos, int size, B *mean, int shift) const {
        assert(0 <= r && r < NL && 0 <= j && j <= DZ && 0 <= u && u <= 2 && 0 <= h && h <= k && k <= 2);
        const B *ptr = p->a + size_t(r)*L.stride;
        const Shape &q = override_ ? override_[shift] : sh[shift*198 + (u*6 + 3*h - h*(h - 1)/2 + k - h)*(DZ + 1) + j];
        const Corr corr(ptr + L.quad, q);
        std::memset(out, 0, size*sizeof(B));
        if (mean) std::memset(mean, 0, 45*45*sizeof(B));
        for (const auto &e : L.slots) {
            if (shift && int(e.i < 32 && e.i % 8 >= 6) + int(e.j < 32 && e.j % 8 >= 6) < shift) continue;
            const B *a = ptr + e.offset;
            int i = e.i, v = e.j, o = e.odd, z = e.len;
            auto d = [&](int row, const B *p) {
                return dot(p, q.t[row][o], z);
            };
            auto put = [&](int f, int g, B val) {
                out[pos[f][i][g][v]] = val;
                if (f != g) out[pos[g][i][f][v]] = val;
            };
            if (e.code == 0) {
                bool plus = i == v && i < 32 && i % 8 == 7;
                A base = dot(a, q.t[0][o], z + 1);
                a += z + 1;
                if (plus) base += corr.avg;
                B av = fixed(base);
                if (mean) mean[45*i + v] = mean[45*v + i] = av;
                B h0 = av/4, h1 = av - 2*h0;
                B bx = 0, by = 0, bw = 0;
                for (int t = 0; t < 3; t++) {
                    B x = fixed(d(1, a + t*z) + (plus ? corr.x[t] : 0));
                    B y = fixed(d(2, a + t*z) + (plus ? corr.y[t] : 0));
                    bx += x;
                    by += y;
                    put(t, t, h0 + x);
                    put(t + 4, t + 4, h0 + y);
                }
                put(3, 3, h0 - bx);
                put(7, 7, h0 - by);
                for (int t = 0; t < 3; t++) {
                    B w = t < 2 ? fixed(d(3, a + (t + 3)*z) + (plus ? corr.w[t] : 0)) : -bw;
                    bw += w;
                    put(t + 8, t + 8, h1 + w);
                    put(13 - t, 13 - t, h1 + w);
                }
            } else if (e.code == 2) {
                put(e.a, e.b, fixed(d(1, a)));
                put(4 + e.a, 4 + e.b, fixed(d(2, a)));
                B w = fixed(d(3, a + z));
                put(8 + e.A, 8 + e.B, w);
                put(13 - e.A, 13 - e.B, w*sg[e.A]*sg[e.B]);
            } else {
                B x = fixed(d(3, a)), y = fixed(d(3, a + z));
                put(8, 13, x);
                put(9, 12, y);
                put(10, 11, y - x);
            }
        }
    }
    void Table::emit(int r, int j, int u, int h, int k, B *out, Pos pos, int size, B *mean) const {
        base(r, j, u, h, k, out, pos, size, mean, 0);
    }
    // Congruence in the x,y slots. The once and twice tables already
    // include the factors 4z/5 and (4z/5)^2 in Bernstein form.
    struct Boost {
        struct Add {
            int dst, a, b, c;
        };
        std::vector<Add> ops;
        Pos key;
        Boost(Pos p) : key(p) {
            for (int a = 0; a < 14; a++)
                for (int b = 0; b <= a; b++) for (int i = 0; i < 44; i++) for (int v = 0; v <= (a == b ? i : 43); v++) {
                    int k = p[a][i][b][v];
                    if (k < 0) continue;
                    bool x = i < 32 && i % 8 >= 6, y = v < 32 && v % 8 >= 6;
                    if (x && y) ops.push_back({k, p[a][i^1][b][v], p[a][i][b][v^1], p[a][i^1][b][v^1]});
                    else if (x || y) ops.push_back({k, p[a][i^int(x)][b][v^int(y)], -1, -1});
                }
        }
        void run(B *dst, const B *once, const B *twice) const {
            for (auto &v : ops) dst[v.dst] += once[v.a] + (v.b < 0 ? 0 : once[v.b] + twice[v.c]);
        }
    };
    void Table::lorentz(int r, int j, int u, int h, int k, B *out, Pos pos, int size) const {
        static thread_local Boost c(pos);
        if (c.key != pos) c = Boost(pos);
        static thread_local std::vector<B> extra;
        extra.resize(2*size);
        base(r, j, u, h, k, out, pos, size, nullptr, 0);
        base(r, j, u, h, k, extra.data(), pos, size, nullptr, 1);
        base(r, j, u, h, k, extra.data() + size, pos, size, nullptr, 2);
        c.run(out, extra.data(), extra.data() + size);
    }
}

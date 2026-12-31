// Lazy subdivision of the two types of coefficient tables.
// Rounding is downward, once for each binomial average of a new multiset.
#pragma once
#include "mesh.h"
#include "transverse.h"
#include "nullhor.h"
#include <unordered_map>
namespace proof {
    constexpr int SH = 52;
    using Signal = array<bern::Shape, 3>;
    using ShapeKey = array<int, 3>;
    using Packed = array<i64, SH*3>;
    static_assert(sizeof(Signal) == sizeof(Packed));
    template<class X> void blend(const vector<const X*>&input, X &output) {
        int k = int(input.size()) - 1;
        assert(1 <= k && k <= 16);
        constexpr int M = tuple_size_v<X>;
        alignas(64) wide acc[M] = {};
        for (int j = 0; j <= k; j++) {
            auto x = input[j]->data();
            int n = bern::binom(k, j);
            for (int i = 0; i < M; i++) acc[i] += wide(n)*x[i];
        }
        for (int i = 0; i < M; i++) output[i] = i64(acc[i]>>k);
    }
    struct Engine {
        Chart &chart;
        Grid &grid;
        unordered_map<int, shared_ptr<Family>> families;
        map<int, Raw> radial;
        map<ShapeKey, Packed> designs;
        int row = -1;
        shared_ptr<Family> active;
        Engine(Chart &c, Grid &g) : chart(c), grid(g) {}
        shared_ptr<Family> init(int a) {
            if (auto x = families.find(a); x != families.end()) return x->second;
            auto q = make_shared<Family>();
            auto &N = grid.net[Angle];
            if (a < N.seed) chart.init(a, *q);
            else {
                auto &parents = N.nodes[a].parent;
                vector<shared_ptr<Family>> x;
                for (int i : parents) x.push_back(init(i));
                for (int d = 0; d <= DR; d++) {
                    vector<const Raw*> data;
                    for (auto p : x) data.push_back(&(*p)[d]);
                    blend(data, (*q)[d]);
                }
            }
            if (families.size() > 1850) {
                for (auto it = families.begin(); it != families.end(); ) {
                    if (it->second.use_count() == 1 && it->first >= N.seed) it = families.erase(it);
                    else ++it;
                }
            }
            families[a] = q;
            return q;
        }
        void focus(int a) {
            if (a == row) return;
            radial.clear();
            active = init(a);
            row = a;
        }
        const Raw& get(int d) {
            if (d <= DR) return (*active)[d];
            if (auto z = radial.find(d); z != radial.end()) return z->second;
            auto &p = grid.net[Raxis].nodes[d].parent;
            vector<const Raw*> data;
            for (int i : p) data.push_back(&get(i));
            auto &v = radial[d];
            blend(data, v);
            return v;
        }
        const Packed& rule(ShapeKey v) {
            if (auto z = designs.find(v); z != designs.end()) return z->second;
            Packed &out = designs[v];
            for (int i = 2; i >= 0; i--) {
                auto &N = grid.net[i + 1];
                if (v[i] < N.seed) continue;
                vector<const Packed*>all;
                for (int j : N.nodes[v[i]].parent) {
                    auto h = v;
                    h[i] = j;
                    all.push_back(&rule(h));
                }
                blend(all, out);
                return out;
            }
            Signal p;
            for (int j = 0; j < 3; j++) p[j] = bern::theta(v[0], v[1], v[2], j);
            memcpy(out.data(), p.data(), sizeof(p));
            return out;
        }
        void emit(Coord c, IntVec &Q) {
            auto &N = grid.net;
            assert(grid.valid(c));
            int dep0 = N[0].nodes[c[0]].depth + N[4].nodes[c[4]].depth;
            int dep1 = N[1].nodes[c[1]].depth + N[2].nodes[c[2]].depth + N[3].nodes[c[3]].depth;
            assert(dep0 <= 100 && dep1 <= 100);
            focus(c[0]);
            const Raw &v = get(c[4]);
            Signal g;
            auto &D = rule({c[1], c[2], c[3]});
            memcpy(g.data(), D.data(), sizeof(g));
            bern::override_ = g.data();
            chart.emit(v, 0, 0, 0, Q);
            bern::override_ = nullptr;
        }
    };
    struct Sprint {
        Engine &e;
        HorWorker w;
        int nsave = 0;
        IntVec Q;
        State remaining, candidates;
        int tries = 0;
        Sprint(Engine &z, int n = 0) : e(z), tries(n) {}
        void sortPhysical() {
            auto &N = e.grid.net[Raxis];
            vector<double> q(N.nodes.size());
            for (int i = 0; i < int(q.size()); i++) {
                if (i < N.seed) q[i] = i;
                else {
                    auto &a = N.nodes[i].parent;
                    q[i] = .5*(q[a.front()] + q[a.back()]);
                }
            }
            sort(candidates.begin(), candidates.end(), [&](auto &x, auto &y) {
                for (int i = 0; i < 4; i++) if (x[i] != y[i]) return x[i] < y[i];
                if (q[x[4]] != q[y[4]]) return q[x[4]] < q[y[4]];
                return x[4] < y[4];
            });
        }
        int run(int rescue = 0) {
            sortPhysical();
            Coord old = {-1, -1, -1, -1, -1};
            int count = 0;
#ifdef CACHEONE
            // At z=1 every shape gives the same exact coefficient.
            map<pair<int, int>, bool> equal_one;
#endif
            for (auto c : candidates) {
                if (!equal(c.begin(), c.begin() + 4, old.begin())) w.reset();
                old = c;
#ifdef CACHEONE
                if (c[Zaxis] == 10) {
                    auto h = equal_one.find({c[Angle], c[Raxis]});
                    if (h != equal_one.end()) {
                        if (!h->second) {
                            remaining.push_back(c);
                            count++;
                        }
                        w.reset();
                        continue;
                    }
                }
#endif
                e.emit(c, Q);
                bool pass;
                assert(tries>0);
                if (e.chart.center) {
                    int first = w.checkH(Q.data(), MAXERR, rescue == 2 ? 430 : tries, rescue == 2);
                    if (!ok(first) && first != 3 && (rescue == 2 || first == 2)) {
                        transverse(w.Q0, Q.data(), 35, true);
                        int s = w.checkH(w.Q0.data(), MAXERR, rescue == 2 ? 600 : tries, rescue == 2);
                        if (ok(s)) nsave++;
                        first = s;
                    }
                    pass = ok(first);
                } else pass = ok(w.check(Q.data(), false, MAXERR, rescue == 2 ? 500 : tries, rescue == 2));
#ifdef CACHEONE
                if (c[Zaxis] == 10) equal_one[{c[Angle], c[Raxis]}] = pass;
#endif
                if (!pass) {
                    remaining.push_back(c);
                    count++;
                }
            }
            Grid::unique1(remaining);
            return count;
        }
        int split(Split s) {
            if (s.axis == 5) {
                candidates.clear();
                candidates.swap(remaining);
                return run(s.a);
            }
            e.grid.step(remaining, candidates, s);
            return run();
        }
    };
    inline void printcoord(const Grid &g, Coord c, ostream &o = cout) {
        for (int i = 0; i < 5; i++) {
            auto &L = g.net[i].nodes[c[i]].id;
            for (size_t k = 0; k < L.size(); ) {
                size_t j = k + 1;
                while (j < L.size() && L[j] == L[k]) j++;
                if (k) o<<'+';
                o<<j - k<<'*'<<L[k];
                k = j;
            }
            o<<' ';
        }
    }
}

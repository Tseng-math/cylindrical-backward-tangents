// Exact coverage bookkeeping. Multisets of vertex IDs label polarized
// Bernstein coefficients. Each split keeps all uncut cells and records
// every parent of each new midpoint multiset.
#pragma once
#include "work.h"
#include <set>
#include <fstream>
#include <tuple>
namespace proof {
    using Label = vector<int>;
    struct Def {
        Label id;
        vector<int> parent;
        int depth = 0;
        bool live = true;
    };
    struct Net {
        int size = 0, nv = 0, seed = 0;
        vector<Def> nodes;
        vector<int> pos;
        vector<Label> cells;
        map<Label, int> locate;
        int add(Label v, vector<int>p = {}) {
            assert(v.size() == size);
            sort(v.begin(), v.end());
            int idx = nodes.size();
            assert(!locate.count(v));
            locate[v] = idx;
            int dep = 0;
            for (int k : p) {
                assert(nodes[k].live);
                dep = max(dep, nodes[k].depth + 1);
            }
            nodes.push_back({v, p, dep, true});
            return idx;
        }
        void base(int verts, int n) {
            nv = verts;
            size = n;
            Label f(nv);
            iota(f.begin(), f.end(), 0);
            cells = {f};
            if (nv == 2) {
                pos = {0, 65536};
                for (int i = 0; i <= n; i++) {
                    Label v(n);
                    fill(v.begin(), v.begin() + i, 1);
                    add(v);
                }
            } else if (nv == 3) {
                assert(n == 2);
                for (int i = 0; i < 6; i++) add({hp[i], kp[i]});
            } else {
                assert(nv == 4 && n == 16);
                for (auto &z : domain.dirs) {
                    Label v;
                    for (int i = 0; i < 4; i++) v.insert(v.end(), z.direction[i], i);
                    add(v);
                }
            }
            seed = nodes.size();
        }
        static bool has(const Label &v, int i) {
            return binary_search(v.begin(), v.end(), i);
        }
        static bool adjacent(const Label &v, const Label &u) {
            for (int i : v) if (!has(u, i)) return false;
            return true;
        }
        vector<vector<int>> refine(int a, int b) {
            assert(a != b && min(a, b) >= 0 && max(a, b) < nv);
            int m = nv++;
            if (!pos.empty()) {
                assert((pos[a] + pos[b])%2 == 0);
                pos.push_back((pos[a] + pos[b])/2);
            }
            vector<Label> affected, w;
            for (auto v : cells) if (has(v, a) && has(v, b)) {
                affected.push_back(v);
                auto u = v;
                replace(v.begin(), v.end(), a, m);
                sort(v.begin(), v.end());
                replace(u.begin(), u.end(), b, m);
                sort(u.begin(), u.end());
                w.push_back(v);
                w.push_back(u);
            } else w.push_back(v);
            assert(!affected.empty());
            cells.swap(w);
            int n = nodes.size();
            vector<vector<int>> out(n);
            // For every admissible fixed set of arguments away from the edge,
            // start from the label supported at a on the edge.
            for (int i = 0; i < n; i++) {
                if (!nodes[i].live) continue;
                auto v = nodes[i].id;
                if (!has(v, a) || has(v, b)) continue;
                bool valid = false;
                for (auto &f : affected) valid |= adjacent(v, f);
                if (!valid) continue;
                int count0 = count(v.begin(), v.end(), a);
                v.erase(remove(v.begin(), v.end(), a), v.end());
                for (int k = 1; k <= count0; k++) for (int e = 0; e<(k == count0 ? 1 : 2); e++) {
                    Label u = v;
                    u.insert(u.end(), count0 - k, e ? b : a);
                    vector<int> p;
                    for (int x = 0; x <= k; x++) {
                        Label v0 = u;
                        v0.insert(v0.end(), k - x, a);
                        v0.insert(v0.end(), x, b);
                        sort(v0.begin(), v0.end());
                        int idx = locate.at(v0);
                        assert(nodes[idx].live && idx<n);
                        p.push_back(idx);
                    }
                    u.insert(u.end(), k, m);
                    int j = add(u, p);
                    for (int s : p) out[s].push_back(j);
                }
            }
            for (int i = 0; i < n; i++)
                if (nodes[i].live && has(nodes[i].id, a) && has(nodes[i].id, b)) nodes[i].live = false;
            return out;
        }
        int live() const {
            int n = 0;
            for (auto &v : nodes) n += v.live;
            return n;
        }
    };
    enum {Angle = 0, Zaxis = 1, Vaxis = 2, Haxis = 3, Raxis = 4};
    using Coord = array<int, 5>;
    using State = vector<Coord>;
    struct Split {
        int axis, a, b;
    };
    struct Grid {
        Net net[5];
        Grid() {
            net[Angle].base(4, 16);
            net[Zaxis].base(2, 10);
            net[Vaxis].base(2, 2);
            net[Haxis].base(3, 2);
            net[Raxis].base(2, 14);
        }
        static void unique1(State &M) {
            sort(M.begin(), M.end());
            M.erase(unique(M.begin(), M.end()), M.end());
        }
        vector<int> maxima(int axis) const {
            const auto &n = net[axis];
            vector<int> a(n.nodes.size(), -1);
            for (int i = 0; i < a.size(); i++) if (n.nodes[i].live) {
                for (auto &s : n.cells) if (Net::adjacent(n.nodes[i].id, s)) {
                    for (int j : s) a[i] = max(a[i], n.pos[j]);
                }
                assert(a[i] >= 0);
            }
            return a;
        }
        void prune(State& list) const {
            auto Z = maxima(Zaxis), V = maxima(Vaxis);
            list.erase(remove_if(list.begin(), list.end(), [&](const Coord &c) {
                int z = Z[c[Zaxis]], v = V[c[Vaxis]];
                assert(min(z, v) >= 0);
                return (z <= 32768 && v <= 32768) || (z <= 49152 && v <= 16384);
            }), list.end());
        }
        void step(State& failed, State& candidates, Split s) {
            auto &N = net[s.axis];
            auto edges = N.refine(s.a, s.b);
            State old;
            old.swap(failed);
            candidates.clear();
            for (auto x : old) {
                int k = x[s.axis];
                if (N.nodes[k].live) failed.push_back(x);
                for (int c : edges[k]) {
                    x[s.axis] = c;
                    candidates.push_back(x);
                }
            }
            unique1(candidates);
            prune(failed);
            prune(candidates);
        }
        bool valid(const Coord& x) const {
            for (int i = 0; i < 5; i++)
                if (x[i] < 0 || x[i] >= net[i].nodes.size() || !net[i].nodes[x[i]].live) return false;
            return true;
        }
    };
    inline void insertseed(int a, const string &d, State& f) {
        assert(d.size() == 2970);
        for (int j = 0; j <= 10; j++)
            for (int u = 0; u < 3; u++) for (int p = 0; p < 6; p++) for (int r = 0; r <= 14; r++) {
                int b = (j == 10 || j == 0 ? 0 : u), c = (j == 10 ? 0 : p);
                char s = d[((j*3 + b)*6 + c)*15 + r];
                assert(string("1235679AB").find(s) != string::npos);
                if (string("19AB").find(s) == string::npos) f.push_back({a, j, u, p, r});
            }
    }
}

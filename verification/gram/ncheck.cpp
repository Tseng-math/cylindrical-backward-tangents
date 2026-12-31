// Apply a prescribed sequence of bisections and retests. The checkpoint
// carries the completed prefix and the full list still requiring proof.
#include "ndomain.h"
#include <sstream>
using namespace proof;

struct Script {
    vector<Split> s;
    static Split read(string v) {
        size_t k = string("azvhrt").find(v.at(0));
        assert(k != string::npos && v.find('-') != string::npos);
        auto i = v.find('-');
        return {int(k), stoi(v.substr(1, i - 1)), stoi(v.substr(i + 1))};
    }
    void parse(istream &f) {
        string u;
        while (f>>u) s.push_back(read(u));
    }
};
void printtag(Split s) {
    cout<<"azvhrt"[s.axis]<<s.a<<"-"<<s.b;
}

void loadseed(istream& f, int lo, int hi, State &remaining) {
    int count = 0;
    set<int>seen;
    string a, d;
    while (f>>a>>d) {
        int t = stoi(a);
        if (t < lo || t >= hi) continue;
        assert(seen.insert(t).second);
        insertseed(t, d, remaining);
        count++;
    }
    assert(count == hi - lo);
    Grid::unique1(remaining);
}

void save(string path, const Script &script, int stage, const State &remaining) {
    ofstream f(path);
    assert(f);
    f<<stage<<" "<<remaining.size()<<"\n";
    for (int i = 0; i < stage; i++) {
        auto q = script.s[i];
        f<<q.axis<<" "<<q.a<<" "<<q.b<<"\n";
    }
    for (auto c : remaining) {
        for (auto k : c) f<<k<<" ";
        f<<"\n";
    }
    f.close();
    assert(f);
}

int resume(string path, const Script &script, Grid &grid, State &remaining) {
    ifstream f(path);
    if (!f) return 0;
    int n, m;
    f>>n>>m;
    assert(f && n >= 0 && n <= script.s.size() && m >= 0);
    for (int i = 0; i < n; i++) {
        auto q = script.s[i];
        int k, a, b;
        f>>k>>a>>b;
        assert(f && q.axis == k && q.a == a && q.b == b);
        if (k != 5) grid.net[k].refine(a, b);
    }
    remaining.resize(m);
    for (auto &c : remaining) {
        for (auto &k : c) f>>k;
        assert(f && grid.valid(c));
    }
    return n;
}

int main(int argc, char **argv) {
    if (argc<8) {
        cerr<<"ncheck table chart iterations seed script checkpoint detail [start end]\n";
        return 1;
    }
    int code = atoi(argv[2]), n = atoi(argv[3]);
    assert(n > 0 && (code == 1 || code == 2));
    Chart chart(argv[1], code);
    Grid grid;
    Engine E(chart, grid);
    Sprint S(E, n);
    ifstream stream(argv[4]);
    assert(stream);
    ifstream cmds(argv[5]);
    assert(cmds);
    Script script;
    script.parse(cmds);
    string path = argv[6];
    int m = atoi(argv[7]);
    int lo = argc>8 ? atoi(argv[8]) : 0, hi = argc>9 ? atoi(argv[9]) : 969;
    int start = path != "-" ? resume(path, script, grid, S.remaining) : 0;
    if (start == 0) loadseed(stream, lo, hi, S.remaining);
    auto t0 = elapsed();
    cout<<"base "<<S.remaining.size()<<" starting "<<start<<endl;
    for (int i = start; i < int(script.s.size()) && !S.remaining.empty(); i++) {
        auto a = script.s[i];
        int f0 = S.remaining.size();
        double t = elapsed();
        int p = S.split(a);
        printtag(a);
        cout << " newV=" << (a.axis < 5 ? grid.net[a.axis].nv - 1 : 0)
             << " time=" << elapsed() - t
             << " mixed=" << f0 + p - S.remaining.size()
             << " eval=" << S.candidates.size() << " fail=" << p
             << " now=" << S.remaining.size() << " totalT=" << elapsed() - t0 << endl;
        if (n) S.w.stats.report(cout), cout<<" hi="<<S.nsave<<endl;
        if (path != "-") {
            auto tmp = path+".temp";
            save(tmp, script, i + 1, S.remaining);
            if (rename(tmp.c_str(), path.c_str())) return 3;
        }
    }
    int j = 0;
    for (auto c : S.remaining) {
        if (j++>=m) break;
        printcoord(grid, c);
        cout<<'\n';
    }
    return S.remaining.empty() ? 0 : 2;
}

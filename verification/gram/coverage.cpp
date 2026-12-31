// Check subdivision tables independently of the positivity search.
// Enumerate all multisets in every current simplex. For each new label,
// expand the midpoint slots and compare both directions of the parent map.
#include "mesh.h"
#include <sstream>

using namespace proof;

namespace {

void enumerate(const Label &cell, int degree, size_t first,
               Label &v, set<Label> &all) {
    if (int(v.size()) == degree) {
        all.insert(v);
        return;
    }
    for (size_t j = first; j < cell.size(); ++j) {
        v.push_back(cell[j]);
        enumerate(cell, degree, j, v, all);
        v.pop_back();
    }
}

void check_support(const Net &net) {
    set<Label> expected;
    Label v;
    for (const auto &cell : net.cells)
        enumerate(cell, net.size, 0, v, expected);
    assert(int(expected.size()) == net.live());
    for (const auto &id : expected) {
        auto index = net.locate.at(id);
        assert(net.nodes[index].live && net.nodes[index].id == id);
    }
}

void check_split(Net &net, int a, int b) {
    int midpoint = net.nv;
    int first = net.nodes.size();
    auto reverse = net.refine(a, b);
    check_support(net);
    vector<vector<int>> expected(first);
    for (int j = first; j < int(net.nodes.size()); ++j) {
        const auto &child = net.nodes[j];
        Label fixed;
        for (int x : child.id)
            if (x != midpoint) fixed.push_back(x);
        int k = net.size - int(fixed.size());
        assert(k > 0 && int(child.parent.size()) == k + 1);
        for (int i = 0; i <= k; ++i) {
            auto parent = fixed;
            parent.insert(parent.end(), i, b);
            parent.insert(parent.end(), k - i, a);
            sort(parent.begin(), parent.end());
            int index = net.locate.at(parent);
            assert(index < first && child.parent[i] == index);
            expected[index].push_back(j);
        }
    }
    assert(reverse == expected);
}

// Compare pruning by coordinate maxima with all actual products of intervals.
vector<int> upper_ends(const Net &net, int j) {
    vector<int> ends;
    for (const auto &cell : net.cells) {
        bool inside = true;
        for (int v : net.nodes[j].id)
            if (find(cell.begin(), cell.end(), v) == cell.end()) inside = false;
        if (inside) ends.push_back(max(net.pos[cell[0]], net.pos[cell[1]]));
    }
    assert(!ends.empty());
    return ends;
}

void check_pruning(const Grid &grid) {
    const auto &z = grid.net[Zaxis];
    const auto &v = grid.net[Vaxis];
    State input, expected;
    for (int i = 0; i < int(z.nodes.size()); ++i) {
        if (!z.nodes[i].live) continue;
        for (int j = 0; j < int(v.nodes.size()); ++j) {
            if (!v.nodes[j].live) continue;
            Coord c{0, i, j, 0, 0};
            input.push_back(c);
            bool keep = false;
            for (int x : upper_ends(z, i))
                for (int y : upper_ends(v, j))
                    if ((2*x > 65536 || 2*y > 65536) &&
                        (4*x > 3*65536 || 4*y > 65536)) keep = true;
            if (keep) expected.push_back(c);
        }
    }
    grid.prune(input);
    assert(input == expected);
}

} // namespace

int main(int argc, char **argv) {
    assert(argc == 3);
    for (int code = 1; code <= 2; ++code) {
        Grid grid;
        for (const auto &net : grid.net) check_support(net);
        check_pruning(grid);
        istringstream script(argv[code]);
        string token;
        int count = 0;
        while (script >> token) {
            if (token == "t2-0") continue;
            auto cut = token.find('-');
            auto axis = string("azvhr").find(token[0]);
            assert(axis < 5 && cut != string::npos);
            int a = stoi(token.substr(1, cut - 1));
            int b = stoi(token.substr(cut + 1));
            check_split(grid.net[axis], a, b);
            check_pruning(grid);
            ++count;
        }
        assert(count == (code == 1 ? 12 : 21));
        cout << "Chart " << code << ": " << count
             << " splits, parent maps and interval pruning verified." << endl;
    }
}

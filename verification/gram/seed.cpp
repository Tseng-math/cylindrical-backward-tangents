// Independent initial tests for a range of angular rows.
// A dash marks a copy at an endpoint. mesh.h restores every such label.
#include "work.h"
using namespace proof;
int main(int argc, char **argv) {
    if (argc<8) return 1;
    int code = atoi(argv[2]);
    Chart chart(argv[1], code);
    int first = atoi(argv[3]), end = atoi(argv[4]), stride = atoi(argv[5]), n = atoi(argv[6]);
    ofstream f(argv[7]);
    assert(f);
    auto w = make_unique<Worker>();
    assert((code == 1 || code == 2) && 0 <= first && first<end && end <= 969 && stride>0 && n > 0 && n <= 1000);
    Family R;
    IntVec Q;
    auto t0 = elapsed();
    double tt = 0.;
    for (int a = first; a < end; a += stride) {
        double t = elapsed();
        chart.init(a, R);
        string data(18*165, '-');
        for (int j = 0; j <= 10; j++) for (int u = 0; u < 3; u++) for (int ht = 0; ht<6; ht++) {
            // At z=1 all shape data agree. At z=0 the variable v drops out.
            if (j == 10 && (u != 0 || ht != 0)) continue;
            if (j == 0 && u != 0) continue;
            w->reset();
            for (int d = 0; d <= 14; d++) {
                auto ts = elapsed();
                chart.emit(R[d], j, u, ht, Q);
                tt += elapsed() - ts;
                int s = w->check(Q.data(), chart.center, MAINERR, n);
                data[((j*3 + u)*6 + ht)*15 + d] = "0123456789ABCDEF"[s];
            }
        }
        f<<a<<' '<<data<<endl;
        assert(f);
        cout<<a<<" time="<<elapsed() - t<<" total="<<elapsed() - t0<<" emit="<<tt<<' ';
        w->stats.report(cout);
        cout<<endl;
    }
    f.close();
    assert(f);
}

// Dyadic interval certificate for the weighted divergence inequality.
// The input consists of the eleven checked Bryant barriers from divergence.py.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>

namespace {
using Int = std::int64_t;
using Wide = __int128;
constexpr Int scale = Int{1} << 38;
constexpr int max_depth = 29;

// Operands of every product are signed 64-bit. The only larger
// multipliers are scale and 10000, applied to one 64-bit endpoint.
// Do all sums, products and endpoint negations in a signed 128-bit type.
Int narrow(Wide n) {
    if (n < std::numeric_limits<Int>::min() || n > std::numeric_limits<Int>::max())
        throw std::overflow_error("fixed point endpoint out of range");
    return static_cast<Int>(n);
}
Int down(Wide n, Int d = scale) {
    if (d <= 0) throw std::logic_error("nonpositive divisor");
    return narrow(n / d - (n % d < 0));
}
Int up(Wide n, Int d = scale) {
    if (d <= 0) throw std::logic_error("nonpositive divisor");
    return narrow(n / d + (n % d > 0));
}
struct I {
    Int lo, hi;
    I(Int n = 0) : lo(narrow(Wide(n) * scale)), hi(lo) {}
    I(Int a, Int b) : lo(a), hi(b) {
        if (lo > hi) throw std::logic_error("empty interval");
    }
    Int width() const { return narrow(Wide(hi) - lo); }
};
I operator+(I x, I y) { return {narrow(Wide(x.lo)+y.lo), narrow(Wide(x.hi)+y.hi)}; }
I operator-(I x, I y) { return {narrow(Wide(x.lo)-y.hi), narrow(Wide(x.hi)-y.lo)}; }
I operator-(I x) { return {narrow(-Wide(x.hi)), narrow(-Wide(x.lo))}; }
I operator*(I x, I y) {
    const auto [a,b] = std::minmax({Wide(x.lo)*y.lo, Wide(x.lo)*y.hi,
                                    Wide(x.hi)*y.lo, Wide(x.hi)*y.hi});
    return {down(a), up(b)};
}
I operator/(I x, I y) {
    if (y.lo <= 0) throw std::logic_error("nonpositive interval denominator");
    return {down(Wide(x.lo)*scale, x.lo < 0 ? y.lo : y.hi),
            up(Wide(x.hi)*scale, x.hi < 0 ? y.hi : y.lo)};
}
I sq(I x) {
    const Wide a = Wide(x.lo)*x.lo, b = Wide(x.hi)*x.hi;
    return {x.lo <= 0 && x.hi >= 0 ? 0 : down(std::min(a,b)), up(std::max(a,b))};
}

// The arrays specify 100 times each polynomial in (p,r/2).
std::tuple<I,I,I> polynomial(I p, I r, int a, int b, int c, int d, int e, int f) {
    const I x=2*a+r*(b-a), y=2*c+r*(d-c), z=2*e+r*(f-e), R=1-p;
    const I i=R*x+p*y, j=R*y+p*z;
    return {(R*i+p*j)/200, (j-i)/100,
            (R*(R*(b-a)+p*(d-c))+p*(R*(d-c)+p*(f-e)))/200};
}
using Row = std::array<I,7>;
std::pair<Row,Row> halves(Row row) {
    Row left, right;
    for (int j=0; j<=6; ++j) {
        left[j]=row[0];
        right[6-j]=row[6-j];
        for (int i=0; i<6-j; ++i) row[i]=(row[i]+row[i+1])/2;
    }
    return {left,right};
}
I hull(const Row& row) {
    I w = row[0];
    for (const I q : row) {
        w.lo=std::min(w.lo,q.lo);
        w.hi=std::max(w.hi,q.hi);
    }
    return w;
}

// 0 requests a split. 1 and 2 identify the two lower bounds in the paper.
int test(I p, I r, I tau, I w) {
    const I R=1-p, h=r-1, v=I(1)/3+p*w, ell=(1-R*v)/2;
    if (ell.lo<=0 || v.lo<=0) return 0;
    const I k=R*(3*R*w-1)/2, t=(w*(1+p*R)-p/6-3*p*sq(R*w)/2)/v;
    const I kappa=I(4)/5, eta=I(999)/1000, eps=I(1)/1000;
    const I B=-t-2*k+R*v*(t/2-1)/ell, V=v*(kappa-2*k-t)/(2*ell);
    const I Wb=R*sq(ell)+(ell-R*v/2)*p;
    if (V.lo<=0 || Wb.lo<=0) return 0;
    const I betab=4*v*ell/Wb, Y1=2*sq(R*v)/(3*ell)+p*V, Y2=sq(R*v)/ell+p*V;
    if (betab.lo<=0 || Y1.lo<=0 || Y2.lo<=0) return 0;
    const auto [A,Ap,Ar]=polynomial(p,r,21,128,39,47,228,242);
    const auto [G,Gp,Gr]=polynomial(p,r,173,-1,165,-31,-190,-78);
    const auto [L,Lp,Lr]=polynomial(p,r,128,-120,83,-93,-38,-49);
    const auto [D,Dp,Dr]=polynomial(p,r,8,41,67,6,364,-11);
    const I b=sq(R)*v, G0=1+h*G, gamma=r*G0, F=I(1)/2+h*L+tau*D;
    const I Fp=h*Lp+tau*Dp, Fr=L+h*Lr+tau*Dr;
    const I E=(B+kappa)*G0+2*b*h*Gp-(2-r)*(G0+r*(G+h*Gr))/5;
    const I As=2*b*Ap-2*R*v*A, Fs=2*b*Fp+2*R*v*tau*((1-tau)*D-F);
    const I Zh=(1+p*B)*A+p*As-eps, Zt=r*((1+p*B)*F+p*Fs)-eps;
    const I Ch=h*((B+kappa)*A+As)-r*(2-r)*(2*A+h*Ar)/5;
    const I Ct=r*((B+kappa)*F+Fs-(2-r)*(F+r*Fr)/5);
    const I jh=G/2-sq(1-p*tau)*L, jt=p*(1-p*tau/2)-2*sq(1-p*tau)*D;
    const I C=h*Ch+tau*Ct, j=h*jh+tau*jt;

    // H0 decreases in p and increases in tau. Neither corner used
    // below is the indeterminate point (1,1), even on boundary boxes.
    const I p0(p.lo,p.lo), p1(p.hi,p.hi), t0(tau.lo,tau.lo), t1(tau.hi,tau.hi);
    const I dlo=1-p1*t0, dhi=1-p0*t1;
    if (dlo.lo<=0 || dhi.lo<=0) return 0;
    const I H0(std::max<Int>(0,((1-p1)/dlo).lo), std::min(scale,((1-p0)/dhi).hi));
    const I rho=tau*H0, Q=1-rho, pQ=p*Q;
    I chi(0,rho.hi);
    if (pQ.hi < R.lo) chi.hi = std::min(chi.hi,(pQ/R).hi);
    const I wh=-(1+r*G), wt=gamma*H0, w0=h*wh+tau*wt;
    const I Th=R*v*wh/3+p*Ch, Tt=R*v*wt/3+p*Ct, T0=h*Th+tau*Tt;
    const I M=R*betab*sq(2-r)*p*Q/(4*eta), Ts=v*E-2*ell*V*G0;
    const I Js=(k+B)*G0+2*b*h*Gp-j/2-w0*R*Ts/(6*Y1)
        +Q*r*R*(ell*sq(G0)*V-v*G0*E)/Y2-C*(2*sq(R)*v*G0/3+p*E/2)/Y1;
    const I N=eta/(2*betab)-Q*R*p*sq(E*(2-r))/(4*Y2), d=sq(R*(2-r));
    const Int d0=N.lo<0 ? d.lo : d.hi;
    if (d0<=0 || N.lo < -Wide(10000)*d0) return 0;
    // A one-sided scalar bound, used only with nonnegative multipliers.
    const I q0 = N.lo>=Wide(10000)*d0 ? I(10000) :
        I(down(Wide(N.lo)*scale,d0),down(Wide(N.lo)*scale,d0));
    const I M1=r*Js-sq(R)*betab*sq((2-r)*j)/(8*eta)
        -chi*(sq(R*r*Ts)/(12*ell*Y1*Y2))+sq(r)*q0;
    const I first=sq(h)*Zh+tau*Zt-ell*sq(w0)/3-sq(T0)/(4*Y1)-M*sq(j)+chi*M1;
    if (first.lo>=0) return 1;
    const I second=sq(h)*(Zh-ell*sq(wh)/3-sq(Th)/(4*Y1)-M*sq(jh))
        +tau*(Zt-ell*wt*(w0+h*wh)/3-Tt*(T0+h*Th)/(4*Y1)
              -M*jt*(j+h*jh)+I(0,H0.hi)*M1);
    return second.lo>=0 ? 2 : 0;
}

struct Count {
    Int visits=0, first=0, second=0;
    int depth=0;
};
std::pair<I,I> split(I a) {
    if (a.width()<=0 || a.width()%2) throw std::logic_error("invalid dyadic bisection");
    const Int mid = narrow(Wide(a.lo)+a.width()/2);
    return {I(a.lo,mid),I(mid,a.hi)};
}
void visit(I p, I r, I tau, const Row& row, int depth, Count& count) {
    ++count.visits;
    count.depth=std::max(count.depth,depth);
    switch (test(p,r,tau,hull(row))) {
    case 1: ++count.first; return;
    case 2: ++count.second; return;
    }
    if (depth>=max_depth) throw std::runtime_error("unproved box at depth limit");
    if (3*p.width()>=std::max(r.width(),tau.width())) {
        const auto [a,b]=split(p);
        const auto [left,right]=halves(row);
        visit(a,r,tau,left,depth+1,count);
        visit(b,r,tau,right,depth+1,count);
    } else if (r.width()>=tau.width()) {
        const auto [a,b]=split(r);
        visit(p,a,tau,row,depth+1,count);
        visit(p,b,tau,row,depth+1,count);
    } else {
        const auto [a,b]=split(tau);
        visit(p,r,a,row,depth+1,count);
        visit(p,r,b,row,depth+1,count);
    }
}
}  // namespace

int main() try {
    Int last=0, total=0, first=0, second=0;
    std::cout << "row visits depth form_A form_B\n";
    for (int i=1; i<=11; ++i) {
        Int edge;
        if (!(std::cin>>edge) || edge<=last || edge>64) throw std::runtime_error("invalid edge");
        Row row;
        for (auto& cell : row) {
            Int q;
            if (!(std::cin>>q) || q<100000 || q>600000) throw std::runtime_error("invalid coefficient");
            cell=I((q-50)*scale,(q+50)*scale)/1000000;
        }
        Count count;
        visit(I(last*(scale/64),edge*(scale/64)),I(0,2*scale),I(0,scale),row,0,count);
        if (count.visits!=2*(count.first+count.second)-1) throw std::runtime_error("incomplete tree");
        std::cout << i << ' ' << count.visits << ' ' << count.depth << ' '
                  << count.first << ' ' << count.second << std::endl;
        total+=count.visits;
        first+=count.first;
        second+=count.second;
        last=edge;
    }
    std::string extra;
    if (last!=64 || (std::cin>>extra)) throw std::runtime_error("invalid row coverage");
    std::cout << "Total visits " << total << ", leaves " << first+second
              << " (" << first << " A, " << second << " B)\n";
    return 0;
} catch(const std::exception& e) {
    std::cerr << "divergence: " << e.what() << '\n';
    return 1;
}

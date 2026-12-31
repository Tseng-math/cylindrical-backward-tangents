// The weighted comparison identity in singular frames.
// Lin stores linear forms in the 44 physical variables. Dual stores a
// scalar and its four source derivatives, which are linear forms.
// Num is modular arithmetic (combo.cpp) or a majorant (bounds.cpp).
#pragma once
#include "arith.h"
#include "layout.h"
#include <algorithm>
#include <array>
template<class Num>
struct Core {
#define F(i) for(int i=0;i<4;i++)
#define F44(i) for(int i=0;i<44;i++)

    struct Lin {
        Num v[44] = {};
        void push(Num x, const Lin& y) {
            if (x) F44(i) v[i] += x*y.v[i];
        }
        Lin& operator+=(const Lin& y) {
            F44(i) v[i] += y.v[i];
            return *this;
        }
        Lin& operator-=(const Lin& y) {
            F44(i) v[i] -= y.v[i];
            return *this;
        }
        Num& operator[](int i) {
            return v[i];
        }
        Num operator[](int i) const {
            return v[i];
        }
    };
    friend inline Lin operator+(Lin x, const Lin& y) {
        return x += y;
    }
    friend inline Lin operator-(Lin x, const Lin& y) {
        return x -= y;
    }
    friend inline Lin operator*(Num a, Lin y) {
        F44(i) y.v[i] *= a;
        return y;
    }
    struct Dual {
        Num a;
        Lin h[4];
        Dual(Num x = 0) : a(x) {}
        Dual(int x) : a(x) {}
        Dual& operator+=(const Dual& z) {
            a += z.a;
            F(i) h[i] += z.h[i];
            return *this;
        }
        Dual& operator-=(const Dual& z) {
            a -= z.a;
            F(i) h[i] -= z.h[i];
            return *this;
        }
    };
    friend inline Dual operator+(Dual x, const Dual& z) {
        return x += z;
    }
    friend inline Dual operator-(Dual x, const Dual& z) {
        return x -= z;
    }
    friend inline Dual operator*(const Dual& x, const Dual& z) {
        Dual t(x.a*z.a);
        F(i) t.h[i] = x.a*z.h[i] + z.a*x.h[i];
        return t;
    }
    struct Mat {
        Num G[44][44] = {};
        Num c0 = 0;
        inline void add(Num c, const Lin& a, const Lin& b) {
            if (c) F44(i) if (a[i]) {
                Num k = c*a[i];
                F44(j) if (b[j]) G[i][j] += k*b[j];
            }
        }
        inline void square(Num c, const Lin& a) {
            add(c, a, a);
        }
    };
    struct Input {
        Num s[4], K[4][4][4][4], l[4], z;
    };
    // Fixed multipliers for the comparison field. Suffix R denotes a
    // coefficient of scalar curvature. d is the weight in exp(d V).
    struct Coeff {
        Num d = Num::frac(2, 5);
        Num cT = Num::frac(3352951, 10000000);
        Num NIS = Num::frac(-3718090, 10000000);
        Num NTIS = Num::frac(-2653498, 10000000);
        Num NRIS = Num::frac(7433643, 10000000);
        Num NIU = Num::frac(3853090, 10000000);
        Num NTIU = Num::frac(312217, 10000000);
        Num hS = Num::frac(-4832496, 10000000);
        Num hSR = Num::frac(5625295, 10000000);
        Num hT = Num::frac(-478806, 10000000);
        Num hTR = Num::frac(870813, 10000000);
        Num bU = Num::frac(-4966511, 10000000);
        Num bT = Num::frac(397310, 10000000);
        Num bTR = Num::frac(5334230, 10000000);
        Num hU = Num::frac(6003705, 10000000);
        Num hTS = Num::frac(-1087589, 10000000);
        Num hTSR = Num::frac(-2316823, 10000000);
        Num hUI = Num::frac(-8798673, 10000000);
        Num hTT = Num::frac(1937492, 10000000);
        Num bUS = Num::frac(-3015999, 10000000);
        Num bTT = Num::frac(1958063, 10000000);
        Num bTU = Num::frac(-4020163, 10000000);
        Num mT = Num::frac(-2020133, 10000000);
        Num mTR = Num::frac(1887695, 10000000);
        Num mTTR = Num::frac(-167354, 10000000);
        Num tUR = Num::frac(-1129870, 10000000);
        Num tTT = Num::frac(-11952, 10000000);
        Num tTTR = Num::frac(1952762, 10000000);
        Num yTT = Num::frac(-346286, 10000000);
        Num tV = Num::frac(-2148430, 10000000);
        Num yV = Num::frac(1083684, 10000000);
        Num tTUR = Num::frac(4327890, 10000000);
        Num yTU = Num::frac(2222306, 10000000);
        Num tTTT = Num::frac(-122831, 10000000);
        Num tTTTR = Num::frac(-885773, 10000000);
        Num yTTT = Num::frac(-229739, 10000000);
        Num yTTTR = Num::frac(-907284, 10000000);
        Num JyU = Num::frac(1870744, 10000000);
        Num JyUR = Num::frac(4340296, 10000000);
        Num JyTT = Num::frac(-77858, 10000000);
        Num JyTTR = Num::frac(-2936869, 10000000);
        Num JrU = Num::frac(2643683, 10000000);
        Num JrTT = Num::frac(1336265, 10000000);
        Num JrST = Num::frac(-2775200, 10000000);
        Num JkST = Num::frac(752629, 10000000);
        Num JiSTR = Num::frac(-953167, 10000000);
        Num JiBR = Num::frac(769985, 10000000);
        Num NTT = Num::frac(-289157, 10000000);
        Num NRIU = Num::frac(1631499, 10000000);
        Num mTU = Num::frac(-454438, 10000000);
        Num mTUR = Num::frac(2504517, 10000000);
        Num mTTT = Num::frac(-142245, 10000000);
        Num mTTTR = Num::frac(-129868, 10000000);
        Num hUIR = Num::frac(7863669, 10000000);
        Num hTTR = Num::frac(-823179, 10000000);
        Num hUS = Num::frac(2737059, 10000000);
        Num hTT2 = Num::frac(-555869, 10000000);
        Num bTUR = Num::frac(956566, 10000000);
        Num DG1 = Num::frac(1559326, 10000000);
        Num DG2 = Num::frac(-3814760, 10000000);
        Num DG1T = Num::frac(-1202361, 10000000);
        Num DG11T = Num::frac(-10130603, 10000000);
        Num JK11T = Num::frac(21598830, 10000000);
    };
    static void calc(const Input& data, const Coeff& c, Num M[44][44], bool diagonal = false) {
        Mat o;
        const auto &s = data.s;
        const auto &K = data.K;
        Num r[4][4] = {}, E[4][4] = {}, E2[4][4] = {};
        Num R = 0, T = 0, U = 0, V = 0, D = 0, Q = 0;
        Num l[4], m[4], C[4], N[4][4], J = 1;
        F(i) F(j) F(k) {
            r[i][j] += K[i][k][j][k];
            E[i][j] += s[k]*K[i][k][j][k];
            E2[i][j] += s[k]*s[k]*K[i][k][j][k];
        }
        F(i) {
            T += s[i];
            U += s[i]*s[i];
            V += s[i]*s[i]*s[i];
            D += s[i]*r[i][i];
            Q += s[i]*E[i][i];
            m[i] = 1 - s[i];
            l[i] = data.l[i];
            J *= l[i];
        }
        Num P = J*J;
        F(i) {
            C[i] = 1;
            F(j) {
                if (i != j) C[i] *= l[j];
                N[i][j] = l[i]*l[j]*r[i][j];
            }
        }
        Lin A[4][4][4], tr[4], X[4], Y[4], PY[4], dV[4], Z[4], dS[4][4][4];
        // W,u,v,n,w,c and the H_i in this computation include a
        // factor J.  This implements the polynomial definitions at rank loss.
        Lin W[4], u[4], v[4], n[4], w[4], cc[4], H[4][4][4];

        Num t0 = 1 - l[0];
        if (diagonal) {
            t0 = 4;
            F(i) t0 -= l[i];
        }
        // Invariant scalar curvature, held fixed in the six polarizations
        R = 1 - data.z*data.z;
        F(a) {
            int u = 8*a;
            X[a][u + 6] = t0;
            if (!diagonal) X[a][u + 7] = data.z;
            Y[a][u + 7] = diagonal ? t0*data.z : data.z;
            PY[a] = l[a]*Y[a];
            dV[a] = PY[a] - X[a];
            tr[a] = Y[a] - l[a]*X[a];
            int n = 0;
            F(i) {
                A[i][i][a] = Num::frac(1, 4)*tr[a];
                A[i][i][a][u] = t0*(i == 3 ? -3 : 1);
                A[i][i][a][u + 1] = t0*(i == 0 ? 1 : i == 1 ? -1 : 0);
                A[i][i][a][u + 2] = t0*(i < 2 ? 1 : (i == 2 ? -2 : 0));
                if (i == a) continue;
                A[i][a][i][u + 3 + n] = A[a][i][i][u + 3 + n] = t0;
                int j = 0;
                while (j == a || j == i) j++;
                int k = 6 - i - a - j;
                A[j][k][i][32 + 3*a + n] = A[k][j][i][32 + 3*a + n] = t0;
                n++;
            }
        }
        Dual ri(R), t(T), b(U), b3(V);
        F(i) {
            F(j) {
                W[i].push(C[j], A[i][j][j]);
                ri.h[i].push(-2*l[i]*r[i][j], Y[j]);
                w[i].push(C[i]*(E[i][j] + r[i][j]*s[j]), Y[j]);
                F(k) {
                    dS[i][j][k] = -l[j]*A[i][j][k] - l[k]*A[i][k][j];
                    H[i][j][k] = C[j]*A[i][k][j];
                    n[i].push(C[i]*N[j][k], A[j][k][i]);
                    v[i].push(J*l[j]*r[j][k], A[i][j][k]);
                }
                t.h[i] += dS[i][j][j];
                b.h[i].push(2*s[j], dS[i][j][j]);
                b3.h[i].push(3*s[j]*s[j], dS[i][j][j]);
            }
            Z[i] = dV[i] - Num::frac(1, 2)*t.h[i];
            u[i] = W[i] + C[i]*tr[i];
        }
        F(i) {
            cc[i] = n[i] - v[i] - D*u[i] + w[i];
            F(j) cc[i].push(-N[i][j], u[j]);
        }
        auto pol = [&](Num a, Num b = 0) {
            return a + b*ri;
        };
        Dual alpha = 1 + c.cT*t;
        Num ca = alpha.a;
        // Divergence of alpha P c, except for curvature squares.
        F(i) {
            o.add(J, cc[i], alpha.h[i] + ca*c.d*dV[i]);
            o.add(2*ca, W[i], cc[i] + D*u[i] - w[i]);
            o.add(ca, J*X[i] - W[i], v[i] + n[i]);
            o.add(2*ca, u[i], v[i]);
            o.square(ca*P*D, Y[i]);
            o.add(-ca*D, u[i], J*X[i] + W[i]);
            o.square(-ca*D, J*X[i] - W[i]);
            o.add(ca, w[i], W[i] - J*dV[i]);
            F(j) {
                o.add(ca*J*l[i]*E[i][j], u[i], Y[j]);

                F(k) {
                    o.add(ca*D, H[i][j][k], H[i][k][j]);
                    o.add(ca*J*C[i]*r[i][j], dS[i][j][k], Y[k]);
                    F(h) {
                        o.add(ca*N[i][h], H[i][j][k], 2*H[j][h][k] + H[h][k][j]);
                        o.add(-ca*P*r[k][h], A[i][j][k], A[i][j][h]);
                        o.add(ca*P*l[i]*l[j]*K[k][i][j][h], A[i][j][k], Y[h]);
                        o.add(ca*J*C[i]*K[i][j][h][k], dS[i][j][k], Y[h]);
                    }
                }
            }
        }

        // m0, eta and zeta multiply Z, X and L^*Y.
        Dual mz = 1 + pol(c.mT, c.mTR)*t + c.mTTR*ri*t*t
        +pol(c.mTU, c.mTUR)*b*t + pol(c.mTTT, c.mTTTR)*t*t*t;
        Dual tt = c.tUR*ri*b + pol(c.tTT, c.tTTR)*t*t + c.tV*b3
        +c.tTUR*ri*t*b + pol(c.tTTT, c.tTTTR)*t*t*t;
        Dual yy = c.yTT*t*t + c.yV*b3 + c.yTU*t*b + pol(c.yTTT, c.yTTTR)*t*t*t;
        o.c0 += -Q*mz.a + tt.a + (1 - D)*yy.a;
        // h = h0 I + h1 S + h2 S^2 and b = y1 S + y2 S^2.
        Dual h0 = pol(c.hT, c.hTR)*t + pol(c.hUI, c.hUIR)*b + pol(c.hTT, c.hTTR)*t*t;
        Dual h1 = pol(c.hS, c.hSR) + pol(c.hTS, c.hTSR)*t + c.hUS*b + c.hTT2*t*t;
        Dual h2(c.hU);
        Dual y1 = pol(c.bT, c.bTR)*t + c.bUS*b + c.bTT*t*t;
        Dual y2 = c.bU + pol(c.bTU, c.bTUR)*t;
        F(i) {
            o.add(1, Z[i], mz.h[i] + mz.a*c.d*dV[i]);
            o.add(1, X[i], tt.h[i] + tt.a*c.d*dV[i]);
            o.add(1, PY[i], yy.h[i] + yy.a*c.d*dV[i]);
            Dual hi = h0 + s[i]*h1 + (s[i]*s[i])*h2;
            Dual yi = s[i]*y1 + (s[i]*s[i])*y2;
            o.c0 += -2*hi.a*m[i]*E[i][i] + yi.a*m[i]*r[i][i];
            o.square(yi.a, Y[i]);
            o.add(1, PY[i], yi.h[i] + yi.a*c.d*dV[i]);
            F(j) {
                o.add(1, dS[j][i][i], hi.h[j] + hi.a*c.d*dV[j]);
                o.add(l[i]*(y1.a + (s[i] + s[j])*y2.a), dS[i][i][j], Y[j]);
                F(k) {
                    o.square(mz.a - 2*hi.a, A[j][k][i]);
                    o.square(h1.a + (s[i] + s[j])*h2.a, dS[k][i][j]);
                }
            }
        }

        // The two fields C(I,S) and C(I,S^2).
        auto genN = [&](int e1, int e2, const Dual& a) {

            Num f[4], g[4], f1[4][4], g1[4][4];
            F(i) {
                f[i] = e1 == 0 ? 1 : s[i];
                g[i] = e2 == 1 ? s[i] : s[i]*s[i];
                F(j) {
                    f1[i][j] = e1 == 0 ? 0 : 1;
                    g1[i][j] = e2 == 1 ? 1 : s[i] + s[j];
                }
            }
            F(i) F(j) {
                Num diff = f[i]*g[j] - f[j]*g[i];
                Lin aij = (l[i]*l[j])*A[i][j][j] + m[j]*A[j][j][i];
                o.add(diff, aij, a.a*Y[i] + l[i]*(a.h[i] + c.d*a.a*dV[i]));
                o.c0 += a.a*diff*m[i]*m[j]*m[j]*K[i][j][i][j];
                F(k) o.square(a.a*diff*m[i], A[i][k][j]);
                // dC
                F(k) {
                    o.add(a.a*l[i]*l[j]*l[k]*(f1[i][k]*g[j] - g1[i][k]*f[j]), dS[i][i][k], A[j][k][j]);
                    o.add(a.a*l[i]*m[j]*(f1[i][k]*g[j] - g1[i][k]*f[j]), dS[i][i][k], A[j][j][k]);
                    o.add(-a.a*l[i]*l[j]*l[k]*(f1[j][k]*g[i] - g1[j][k]*f[i]), dS[i][j][k], A[j][k][i]);
                    o.add(-a.a*m[i]*l[j]*(f1[j][k]*g[i] - g1[j][k]*f[i]), dS[i][j][k], A[j][i][k]);
                }
            }
        };
        genN(0, 1, c.NIS + c.NTIS*t + c.NRIS*ri + c.NTT*t*t);
        genN(0, 2, c.NIU + c.NTIU*t + c.NRIU*ri);
        // The Piola terms with J0, Ji, Jr and Jk.
        Dual jy = pol(c.JyU, c.JyUR)*b + pol(c.JyTT, c.JyTTR)*t*t;
        Dual jr = c.JrU*b + c.JrTT*t*t;
        Dual ji1 = c.JiSTR*ri*t, ji2 = c.JiBR*ri;
        Dual jr1 = c.JrST*t, jk1 = c.JkST*t;
        o.c0 += P*jy.a;
        F(i) {
            Lin vi;
            Dual ji = jy + s[i]*ji1 + s[i]*s[i]*ji2;
            o.c0 += P*(ji.a - jy.a)*r[i][i];
            o.square(P*(ji.a - jy.a), Y[i]);
            o.add(J*C[i], ji.h[i], Y[i]);
            vi.push(ji.a, Y[i]);
            F(j) {
                Dual h = (jr + s[j]*jr1)*r[i][j] + E[i][j]*jk1;
                o.add(J*C[i], h.h[i], Y[j]);
                vi.push(h.a, Y[j]);
                o.add(J*C[i]*(ji1.a + (s[i] + s[j])*ji2.a), dS[i][i][j], Y[j]);
                F(k) {
                    o.add(J*C[i]*r[i][j]*jr1.a, dS[i][j][k], Y[k]);
                    F(hh) o.add(J*C[i]*K[i][j][hh][k]*jk1.a, dS[i][j][k], Y[hh]);
                }
            }
            o.add(C[i], vi, W[i] - (1 - c.d)*J*dV[i]);
        }

        // Codazzi and E*S (Phi(h)=D_h I−h r), h=S or S^2, B=I or S, vector = Pi Phi(h) B Y
        auto deg = [&](int a, int b, bool ej, const Dual& alpha) {
            Num h[4], dd[4][4], b0[4], Dg = 0;
            F(i) {
                h[i] = a == 1 ? s[i] : s[i]*s[i];
                Dg += h[i]*r[i][i];
                b0[i] = b == 0 ? 1 : s[i];
                F(j) dd[i][j] = a == 1 ? 1 : s[i] + s[j];
            }
            F(i) {
                Lin vi, Dp;
                F(j) F(k) Dp.push(r[j][k]*dd[j][k], dS[i][j][k]);
                F(j) {
                    Num gij = ej ? E[i][j] : ((i == j ? Dg : 0) - h[i]*r[i][j]);
                    vi.push(gij*b0[j], Y[j]);

                    if (!ej) {
                        Num kk = a == 1 ? E[i][j] : E2[i][j];
                        o.add(-alpha.a*P*kk*b0[j], Y[i], Y[j]);
                        if (i == j) o.add(alpha.a*J*C[i]*b0[j], Dp, Y[j]);
                        F(k) o.add(-alpha.a*J*C[i]*b0[j]*r[k][j]*dd[i][k], dS[i][i][k], Y[j]);
                    } else F(k) F(l0) o.add(alpha.a*J*C[i]*b0[j]*K[i][k][j][l0]*dd[k][l0], dS[i][k][l0], Y[j]);
                    if (b) F(k) o.add(alpha.a*J*C[i]*gij, dS[i][j][k], Y[k]);
                }
                Lin wght = W[i] - (1 - c.d)*J*dV[i];
                if (!ej) wght += J*PY[i];
                o.add(C[i], vi, alpha.a*wght + J*alpha.h[i]);
            }
        };
        deg(1, 0, false, c.DG1*t + c.DG1T*t*t);
        deg(2, 0, false, Dual(c.DG2));
        deg(1, 1, false, c.DG11T*t);
        deg(1, 1, true, c.JK11T*t);
        F44(i) F44(j) M[i][j] = Num::frac(1, 2)*(o.G[i][j] + o.G[j][i]);
        F(i) M[8*i + 7][8*i + 7] += diagonal ? t0*t0*o.c0 : o.c0;
    }
    static void quad(const Input& data, const Coeff& c, Num *out) {
        // The five curvature-square contributions, before angular contraction.
        Num P = 1, T = 0, U = 0;
        const auto &s = data.s;
        F(i) {
            T += s[i];
            U += s[i]*s[i];
            P *= 1 - s[i];
        }
        Num ca = 1 + c.cT*T;
        Num d1 = c.DG1*T + c.DG1T*T*T, d2 = c.DG2;
        Num d11 = c.DG11T*T, j11 = c.JK11T*T;
        F(i) {
            Num w = d1*s[i] + d2*s[i]*s[i];
            out[i] = P*(c.JrU*U + c.JrTT*T*T + c.JrST*T*s[i] - w);
            out[4 + i] = P*(c.JkST*T*s[i]);
            out[8 + i] = P*w;
        }
        for (int z = 0; z < 6; z++) {
            Num v = P*s[bern::ii[z]]*s[bern::jj[z]];
            out[12 + z] = (ca + j11)*v;
            out[18 + z] = 2*(d11 - ca)*v;
        }
    }
#undef F
#undef F44
};

// MMS order-of-accuracy study for the steady 2D Euler equations.
//
// Discretization under test: cell-centred finite volume on a uniform Cartesian grid,
// first-order face states (no reconstruction) + flux::roeFlux. Theoretical order: 1.
//
// This file is a VERIFICATION HARNESS, not part of the solver: the grid, residual loop
// and pseudo-time iteration here are the minimum needed to exercise the flux module.
// They will be replaced by the mesh / residual / time modules (design doc stages 1-2).
//
// Boundary treatment: one layer of ghost cells holding the exact cell average.
// Source term: cell average of S(x, y) by 3x3 Gauss quadrature (6th order, so it never
// limits the observed order).
//
// usage:
//   mms_euler N [--tol 1e-12] [--max-iter 2000000] [--cfl 0.8] [--truncation]
// output (stdout, CSV, one line per conservative variable):
//   N,h,iterations,final_residual,variable,L1,L2,Linf
// With --truncation the exact cell averages are NOT iterated: the "error" printed is the
// truncation error tau = R(U_exact)/V, a diagnostic that isolates the spatial operator.
#include "flux/roe.hpp"
#include "mms/mms_euler_generated.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using namespace cfd2d;

namespace {

const GasModel gas{1.4};

// ---- uniform N x N grid on [0,1]^2 with one ghost layer --------------------------------------
struct Grid {
    int n = 0;     // cells per direction
    Real h = 0.0;  // cell size

    explicit Grid(int cells) : n(cells), h(1.0 / cells) {}
    // i, j in [-1, n] (ghosts at -1 and n)
    int index(int i, int j) const { return (j + 1) * (n + 2) + (i + 1); }
    int size() const { return (n + 2) * (n + 2); }
    Real xc(int i) const { return (i + 0.5) * h; }
    Real yc(int j) const { return (j + 0.5) * h; }
    Real volume() const { return h * h; }
};

// ---- cell averages by 3x3 Gauss-Legendre quadrature ----------------------------------------
template <class Fn>
Cons cellAverage(const Grid& g, int i, int j, Fn f) {
    static const Real gp[3] = {-std::sqrt(0.6), 0.0, std::sqrt(0.6)};
    static const Real gw[3] = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};
    Cons sum{};
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) {
            const Real x = g.xc(i) + 0.5 * g.h * gp[a];
            const Real y = g.yc(j) + 0.5 * g.h * gp[b];
            sum = sum + (0.25 * gw[a] * gw[b]) * f(x, y);  // weights sum to 4 on [-1,1]^2
        }
    return sum;
}

Cons exactConservative(Real x, Real y) { return gas.toConservative(mms::exactPrim(x, y, gas.gamma)); }
Cons sourceTerm(Real x, Real y) { return mms::source(x, y, gas.gamma); }

std::array<Real, 4> components(const Cons& c) { return {c.rho, c.rhou, c.rhov, c.rhoE}; }

// ---- residual R = sum of outgoing face fluxes - V * S_avg (interior cells only) -------------
void computeResidual(const Grid& g, const std::vector<Cons>& U, const std::vector<Cons>& Savg,
                     std::vector<Cons>& R) {
    std::fill(R.begin(), R.end(), Cons{});
    // x-faces: between (i-1, j) and (i, j), normal +x
    for (int j = 0; j < g.n; ++j)
        for (int i = 0; i <= g.n; ++i) {
            const int L = g.index(i - 1, j), Rc = g.index(i, j);
            const Cons F = flux::roeFlux(gas.toPrimitive(U[L]), gas.toPrimitive(U[Rc]), {g.h, 0.0}, gas);
            R[L] = R[L] + F;
            R[Rc] = R[Rc] - F;
        }
    // y-faces: between (i, j-1) and (i, j), normal +y
    for (int j = 0; j <= g.n; ++j)
        for (int i = 0; i < g.n; ++i) {
            const int L = g.index(i, j - 1), Rc = g.index(i, j);
            const Cons F = flux::roeFlux(gas.toPrimitive(U[L]), gas.toPrimitive(U[Rc]), {0.0, g.h}, gas);
            R[L] = R[L] + F;
            R[Rc] = R[Rc] - F;
        }
    for (int j = 0; j < g.n; ++j)
        for (int i = 0; i < g.n; ++i) {
            const int c = g.index(i, j);
            R[c] = R[c] - g.volume() * Savg[c];
        }
}

// RMS over interior cells of R/V, worst of the four equations
Real residualNorm(const Grid& g, const std::vector<Cons>& R) {
    std::array<Real, 4> s{};
    for (int j = 0; j < g.n; ++j)
        for (int i = 0; i < g.n; ++i) {
            const auto r = components(R[g.index(i, j)]);
            for (int k = 0; k < 4; ++k) s[k] += (r[k] / g.volume()) * (r[k] / g.volume());
        }
    Real worst = 0.0;
    for (int k = 0; k < 4; ++k) worst = std::max(worst, std::sqrt(s[k] / (g.n * g.n)));
    return worst;
}

// local time step: dt = CFL * h / (|u| + |v| + 2a)
Real localTimeStep(const Grid& g, const Cons& U, Real cfl) {
    const Prim W = gas.toPrimitive(U);
    const Real a = gas.soundSpeed(W);
    return cfl * g.h / (std::fabs(W.u) + std::fabs(W.v) + 2.0 * a);
}

struct Options {
    int n = 16;
    Real tol = 1e-12;
    long maxIter = 2000000;
    Real cfl = 0.8;
    bool truncationOnly = false;
};

Options parse(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: %s N [--tol T] [--max-iter K] [--cfl C] [--truncation]\n", argv[0]);
        std::exit(1);
    }
    Options o;
    o.n = std::atoi(argv[1]);
    for (int a = 2; a < argc; ++a) {
        const std::string s = argv[a];
        if (s == "--tol" && a + 1 < argc) o.tol = std::atof(argv[++a]);
        else if (s == "--max-iter" && a + 1 < argc) o.maxIter = std::atol(argv[++a]);
        else if (s == "--cfl" && a + 1 < argc) o.cfl = std::atof(argv[++a]);
        else if (s == "--truncation") o.truncationOnly = true;
        else { std::fprintf(stderr, "unknown option %s\n", s.c_str()); std::exit(1); }
    }
    return o;
}

} // namespace

int main(int argc, char** argv) {
    const Options opt = parse(argc, argv);
    const Grid g(opt.n);

    // exact cell averages (interior + ghosts) and source averages
    std::vector<Cons> Uexact(g.size()), Savg(g.size()), U(g.size()), R(g.size());
    for (int j = -1; j <= g.n; ++j)
        for (int i = -1; i <= g.n; ++i) {
            const int c = g.index(i, j);
            Uexact[c] = cellAverage(g, i, j, exactConservative);
            Savg[c] = cellAverage(g, i, j, sourceTerm);
        }
    U = Uexact;  // start from the exact averages; ghosts stay exact (Dirichlet)

    long iter = 0;
    Real res = 0.0;
    std::vector<Cons> error(g.size());

    if (opt.truncationOnly) {
        computeResidual(g, U, Savg, R);
        res = residualNorm(g, R);
        for (int c = 0; c < g.size(); ++c) error[c] = (1.0 / g.volume()) * R[c];
    } else {
        // forward Euler in pseudo time with local time steps, until the residual stalls at tol
        for (iter = 1; iter <= opt.maxIter; ++iter) {
            computeResidual(g, U, Savg, R);
            res = residualNorm(g, R);
            if (!std::isfinite(res)) { std::fprintf(stderr, "diverged at iteration %ld\n", iter); return 2; }
            if (res < opt.tol) break;
            for (int j = 0; j < g.n; ++j)
                for (int i = 0; i < g.n; ++i) {
                    const int c = g.index(i, j);
                    const Real dt = localTimeStep(g, U[c], opt.cfl);
                    U[c] = U[c] - (dt / g.volume()) * R[c];
                }
        }
        if (res >= opt.tol)
            std::fprintf(stderr, "warning: N=%d not converged, residual %.3e after %ld iterations\n", g.n, res,
                         opt.maxIter);
        for (int c = 0; c < g.size(); ++c) error[c] = U[c] - Uexact[c];
    }

    // error norms over interior cells (uniform cells, so plain means)
    const char* names[4] = {"rho", "rhou", "rhov", "rhoE"};
    for (int k = 0; k < 4; ++k) {
        Real l1 = 0, l2 = 0, linf = 0;
        for (int j = 0; j < g.n; ++j)
            for (int i = 0; i < g.n; ++i) {
                const Real e = std::fabs(components(error[g.index(i, j)])[k]);
                l1 += e;
                l2 += e * e;
                linf = std::max(linf, e);
            }
        const Real cells = static_cast<Real>(g.n) * g.n;
        std::printf("%d,%.10e,%ld,%.3e,%s,%.10e,%.10e,%.10e\n", g.n, g.h, iter, res, names[k], l1 / cells,
                    std::sqrt(l2 / cells), linf);
    }
    return 0;
}

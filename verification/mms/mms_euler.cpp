// MMS order-of-accuracy study for the steady 2D Euler equations.
//
// Discretization under test: cell-centred finite volume on a uniform Cartesian grid,
// face states from reconstruction::musclFaceStates (or first order), flux::roeFlux.
// Theoretical order: 1 (--scheme first) or 2 (--scheme muscl).
//
// This file is a VERIFICATION HARNESS, not part of the solver: the grid, residual loop
// and pseudo-time iteration here are the minimum needed to exercise the flux and
// reconstruction modules. They will be replaced by the mesh / residual / time modules
// (design doc stages 1-2).
//
// Boundary treatment: two layers of ghost cells holding the exact cell average.
// Source term: cell average of S(x, y) by 3x3 Gauss quadrature (6th order).
// Pseudo time: 4-stage Runge-Kutta (alpha = 1/4, 1/3, 1/2, 1) with local time steps.
//
// usage:
//   mms_euler N [--scheme first|muscl] [--limiter none|minmod|vanalbada|venkat]
//               [--vars primitive|characteristic] [--venkat-k K]
//               [--tol 1e-12] [--max-iter 2000000] [--cfl 1.5] [--truncation]
// output (stdout, CSV, one line per conservative variable):
//   N,h,iterations,final_residual,variable,L1,L2,Linf
// With --truncation the exact cell averages are NOT iterated: the "error" printed is the
// truncation error tau = R(U_exact)/V, a diagnostic that isolates the spatial operator.
#include "flux/roe.hpp"
#include "mms/mms_euler_generated.hpp"
#include "reconstruction/muscl.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using namespace cfd2d;
namespace rc = cfd2d::reconstruction;

namespace {

const GasModel gas{1.4};
constexpr int kGhost = 2;  // MUSCL needs two cells on each side of a face

// ---- uniform N x N grid on [0,1]^2 with two ghost layers -------------------------------------
struct Grid {
    int n = 0;     // cells per direction
    Real h = 0.0;  // cell size

    explicit Grid(int cells) : n(cells), h(1.0 / cells) {}
    // i, j in [-kGhost, n + kGhost - 1]
    int index(int i, int j) const { return (j + kGhost) * (n + 2 * kGhost) + (i + kGhost); }
    int size() const { return (n + 2 * kGhost) * (n + 2 * kGhost); }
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

struct Options {
    int n = 16;
    bool muscl = false;
    rc::MusclOptions recon;
    Real tol = 1e-12;
    long maxIter = 2000000;
    Real cfl = 1.5;
    bool truncationOnly = false;
};

// face flux between cells (stencil LL, L | R, RR) with area vector S
Cons faceFlux(const Grid& g, const std::vector<Cons>& U, int LL, int L, int R, int RR, Vec2 S, const Options& o) {
    const Prim WL = gas.toPrimitive(U[L]), WR = gas.toPrimitive(U[R]);
    if (!o.muscl) return flux::roeFlux(WL, WR, S, gas);
    const Vec2 n = (1.0 / norm(S)) * S;
    const rc::FaceStates f =
        rc::musclFaceStates(gas.toPrimitive(U[LL]), WL, WR, gas.toPrimitive(U[RR]), n, g.h, gas, o.recon);
    return flux::roeFlux(f.left, f.right, S, gas);
}

// ---- residual R = sum of outgoing face fluxes - V * S_avg (interior cells only) -------------
void computeResidual(const Grid& g, const std::vector<Cons>& U, const std::vector<Cons>& Savg,
                     std::vector<Cons>& R, const Options& o) {
    std::fill(R.begin(), R.end(), Cons{});
    // x-faces: between (i-1, j) and (i, j), normal +x
    for (int j = 0; j < g.n; ++j)
        for (int i = 0; i <= g.n; ++i) {
            const int L = g.index(i - 1, j), Rc = g.index(i, j);
            const Cons F = faceFlux(g, U, g.index(i - 2, j), L, Rc, g.index(i + 1, j), {g.h, 0.0}, o);
            R[L] = R[L] + F;
            R[Rc] = R[Rc] - F;
        }
    // y-faces: between (i, j-1) and (i, j), normal +y
    for (int j = 0; j <= g.n; ++j)
        for (int i = 0; i < g.n; ++i) {
            const int L = g.index(i, j - 1), Rc = g.index(i, j);
            const Cons F = faceFlux(g, U, g.index(i, j - 2), L, Rc, g.index(i, j + 1), {0.0, g.h}, o);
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

[[noreturn]] void usage(const char* prog) {
    std::fprintf(stderr,
                 "usage: %s N [--scheme first|muscl] [--limiter none|minmod|vanalbada|venkat]\n"
                 "          [--vars primitive|characteristic] [--venkat-k K] [--tol T] [--max-iter K]\n"
                 "          [--cfl C] [--truncation]\n",
                 prog);
    std::exit(1);
}

Options parse(int argc, char** argv) {
    if (argc < 2) usage(argv[0]);
    Options o;
    o.n = std::atoi(argv[1]);
    for (int a = 2; a < argc; ++a) {
        const std::string s = argv[a];
        const bool hasValue = a + 1 < argc;
        if (s == "--scheme" && hasValue) {
            const std::string v = argv[++a];
            if (v == "first") o.muscl = false;
            else if (v == "muscl") o.muscl = true;
            else usage(argv[0]);
        } else if (s == "--limiter" && hasValue) {
            const std::string v = argv[++a];
            if (v == "none") o.recon.limiter = rc::Limiter::None;
            else if (v == "minmod") o.recon.limiter = rc::Limiter::Minmod;
            else if (v == "vanalbada") o.recon.limiter = rc::Limiter::VanAlbada;
            else if (v == "venkat") o.recon.limiter = rc::Limiter::Venkatakrishnan;
            else usage(argv[0]);
        } else if (s == "--vars" && hasValue) {
            const std::string v = argv[++a];
            if (v == "primitive") o.recon.variables = rc::Variables::Primitive;
            else if (v == "characteristic") o.recon.variables = rc::Variables::Characteristic;
            else usage(argv[0]);
        } else if (s == "--venkat-k" && hasValue) o.recon.venkatK = std::atof(argv[++a]);
        else if (s == "--tol" && hasValue) o.tol = std::atof(argv[++a]);
        else if (s == "--max-iter" && hasValue) o.maxIter = std::atol(argv[++a]);
        else if (s == "--cfl" && hasValue) o.cfl = std::atof(argv[++a]);
        else if (s == "--truncation") o.truncationOnly = true;
        else usage(argv[0]);
    }
    return o;
}

} // namespace

int main(int argc, char** argv) {
    const Options opt = parse(argc, argv);
    const Grid g(opt.n);

    // exact cell averages (interior + ghosts) and source averages
    std::vector<Cons> Uexact(g.size()), Savg(g.size()), U(g.size()), R(g.size());
    for (int j = -kGhost; j < g.n + kGhost; ++j)
        for (int i = -kGhost; i < g.n + kGhost; ++i) {
            const int c = g.index(i, j);
            Uexact[c] = cellAverage(g, i, j, exactConservative);
            Savg[c] = cellAverage(g, i, j, sourceTerm);
        }
    U = Uexact;  // start from the exact averages; ghosts stay exact (Dirichlet)

    long iter = 0;
    Real res = 0.0;
    std::vector<Cons> error(g.size());

    if (opt.truncationOnly) {
        computeResidual(g, U, Savg, R, opt);
        res = residualNorm(g, R);
        for (int c = 0; c < g.size(); ++c) error[c] = (1.0 / g.volume()) * R[c];
    } else {
        // 4-stage Runge-Kutta in pseudo time with local time steps, until the residual reaches tol
        const Real alpha[4] = {0.25, 1.0 / 3.0, 0.5, 1.0};
        std::vector<Cons> U0(g.size());
        std::vector<Real> dt(g.size(), 0.0);
        for (iter = 1; iter <= opt.maxIter; ++iter) {
            U0 = U;
            for (int j = 0; j < g.n; ++j)
                for (int i = 0; i < g.n; ++i) dt[g.index(i, j)] = localTimeStep(g, U[g.index(i, j)], opt.cfl);
            for (int stage = 0; stage < 4; ++stage) {
                computeResidual(g, U, Savg, R, opt);
                if (stage == 0) res = residualNorm(g, R);
                for (int j = 0; j < g.n; ++j)
                    for (int i = 0; i < g.n; ++i) {
                        const int c = g.index(i, j);
                        U[c] = U0[c] - (alpha[stage] * dt[c] / g.volume()) * R[c];
                    }
            }
            if (!std::isfinite(res)) { std::fprintf(stderr, "diverged at iteration %ld\n", iter); return 2; }
            if (res < opt.tol) { U = U0; break; }  // U0 is the state whose residual met the tolerance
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

// Sod shock tube (1D Riemann problem) for checking that MUSCL reconstruction does not
// create oscillations at discontinuities.
//
// VERIFICATION HARNESS, not part of the solver: a 1D line of cells, transmissive ghost
// cells, SSP-RK3 in time. It uses the same flux::roeFlux and
// reconstruction::musclFaceStates as the 2D code, with n = (1, 0).
//
// Initial data (default, Sod 1978): x < 0.5: rho = 1, u = 0, p = 1;  x > 0.5: rho = 0.125, u = 0, p = 0.1
// Any other Riemann problem with --left RHO,U,P --right RHO,U,P (e.g. the sonic rarefaction
// --left 1,0.75,1, which exercises the entropy fix).
//
// usage:
//   sod1d N [--scheme first|muscl] [--limiter none|minmod|vanalbada|venkat]
//           [--vars primitive|characteristic] [--venkat-k K] [--cfl 0.5] [--t-end 0.2]
//           [--left R,U,P] [--right R,U,P] [--entropy-fix EPS]
// output (stdout, CSV): x,rho,u,p for the N cells at t_end
#include "flux/roe.hpp"
#include "common/scheme_options.hpp"
#include "reconstruction/muscl.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using namespace cfd2d;
namespace rc = cfd2d::reconstruction;

namespace {

const GasModel gas{1.4};
constexpr int kGhost = 2;

struct Options {
    int n = 200;
    bool muscl = true;
    rc::MusclOptions recon;
    Real cfl = 0.5;
    Real tEnd = 0.2;
    Prim left{1.0, 0.0, 0.0, 1.0};
    Prim right{0.125, 0.0, 0.0, 0.1};
    flux::RoeOptions roe{};
};

[[noreturn]] void usage(const char* prog) {
    std::fprintf(stderr,
                 "usage: %s N [--scheme first|muscl] [--limiter none|minmod|vanalbada|venkat]\n"
                 "          [--vars primitive|characteristic] [--venkat-k K] [--cfl C] [--t-end T]\n"
                 "          [--left R,U,P] [--right R,U,P] [--entropy-fix EPS]\n",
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
        bool bad = false;
        verification::SchemeOptions scheme{o.muscl, o.recon};
        if (verification::parseSchemeOption(argc, argv, a, scheme, bad)) {
            if (bad) usage(argv[0]);
            o.muscl = scheme.muscl;
            o.recon = scheme.recon;
        } else if (s == "--cfl" && hasValue) o.cfl = std::atof(argv[++a]);
        else if (s == "--t-end" && hasValue) o.tEnd = std::atof(argv[++a]);
        else if ((s == "--left" || s == "--right") && hasValue) {
            Prim W{};
            if (std::sscanf(argv[++a], "%lf,%lf,%lf", &W.rho, &W.u, &W.p) != 3 || W.rho <= 0 || W.p <= 0) usage(argv[0]);
            (s == "--left" ? o.left : o.right) = W;
        } else if (s == "--entropy-fix" && hasValue) o.roe.entropyFixFactor = std::atof(argv[++a]);
        else usage(argv[0]);
    }
    return o;
}

// cells 0..n-1 are stored at k + kGhost
void fillGhosts(std::vector<Cons>& U, int n) {  // transmissive (zero-gradient)
    for (int g = 1; g <= kGhost; ++g) {
        U[kGhost - g] = U[kGhost];
        U[kGhost + n - 1 + g] = U[kGhost + n - 1];
    }
}

// dU/dt = -R/h for interior cells
void rhs(const std::vector<Cons>& U, int n, Real h, const Options& o, std::vector<Cons>& dUdt) {
    const Vec2 S{1.0, 0.0};
    std::fill(dUdt.begin(), dUdt.end(), Cons{});
    for (int f = 0; f <= n; ++f) {  // face f between cell f-1 and cell f
        const int L = kGhost + f - 1, R = kGhost + f;
        const Prim WL = gas.toPrimitive(U[L]), WR = gas.toPrimitive(U[R]);
        Cons F;
        if (o.muscl) {
            const rc::FaceStates fs =
                rc::musclFaceStates(gas.toPrimitive(U[L - 1]), WL, WR, gas.toPrimitive(U[R + 1]), S, h, gas, o.recon);
            F = flux::roeFlux(fs.left, fs.right, S, gas, o.roe);
        } else {
            F = flux::roeFlux(WL, WR, S, gas, o.roe);
        }
        dUdt[L] = dUdt[L] - (1.0 / h) * F;
        dUdt[R] = dUdt[R] + (1.0 / h) * F;
    }
}

Real stableTimeStep(const std::vector<Cons>& U, int n, Real h, Real cfl) {
    Real smax = 0.0;
    for (int k = 0; k < n; ++k) {
        const Prim W = gas.toPrimitive(U[kGhost + k]);
        smax = std::max(smax, std::fabs(W.u) + gas.soundSpeed(W));
    }
    return cfl * h / smax;
}

} // namespace

int main(int argc, char** argv) {
    const Options o = parse(argc, argv);
    const int n = o.n;
    const Real h = 1.0 / n;
    std::vector<Cons> U(n + 2 * kGhost), U1(U.size()), U2(U.size()), dU(U.size());
    for (int k = 0; k < n; ++k) {
        const Real x = (k + 0.5) * h;
        const Prim W = x < 0.5 ? o.left : o.right;
        U[kGhost + k] = gas.toConservative(W);
    }

    // SSP-RK3 (Shu-Osher)
    Real t = 0.0;
    while (t < o.tEnd - 1e-14) {
        fillGhosts(U, n);
        const Real dt = std::min(stableTimeStep(U, n, h, o.cfl), o.tEnd - t);
        rhs(U, n, h, o, dU);
        for (size_t c = 0; c < U.size(); ++c) U1[c] = U[c] + dt * dU[c];
        fillGhosts(U1, n);
        rhs(U1, n, h, o, dU);
        for (size_t c = 0; c < U.size(); ++c) U2[c] = 0.75 * U[c] + 0.25 * (U1[c] + dt * dU[c]);
        fillGhosts(U2, n);
        rhs(U2, n, h, o, dU);
        for (size_t c = 0; c < U.size(); ++c) U[c] = (1.0 / 3.0) * U[c] + (2.0 / 3.0) * (U2[c] + dt * dU[c]);
        t += dt;
    }

    std::printf("x,rho,u,p\n");
    for (int k = 0; k < n; ++k) {
        const Prim W = gas.toPrimitive(U[kGhost + k]);
        std::printf("%.10e,%.12e,%.12e,%.12e\n", (k + 0.5) * h, W.rho, W.u, W.p);
    }
    return 0;
}

// Order-of-accuracy check of the FlowSolver (src/solver) with manufactured solutions:
// Euler (--mu 0) or laminar Navier-Stokes with constant viscosity, on a Cartesian or a smooth
// non-orthogonal ("wavy") grid. Boundary ghost cells hold the exact solution at their centroids.
//
//   ns_mms N [--grid cartesian|wavy] [--amp 0.05] [--mu 0.01] [--pr 0.72]
//            [--scheme first|muscl] [--limiter none|minmod|vanalbada|venkat] [--vars ...] [--venkat-k K]
//            [--integrator lusgs|rk4] [--cfl C] [--tol 1e-10] [--max-iter 20000] [--truncation]
//
// Output (stdout, one row per variable, same as mms_euler so tools/mms/run_order_study.py works):
//   N,h,iterations,residual,var,L1,L2,Linf    (error = cell value - exact value at the centroid)
// With --truncation the residual R(exact)/V is reported instead of the discretization error.
#include "common/scheme_options.hpp"
#include "ns_mms/mms_ns_generated.hpp"
#include "solver/flow_solver.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

using namespace cfd2d;

namespace {
constexpr Real kGamma = 1.4;

mesh::StructuredMesh makeGrid(int n, const std::string& kind, Real amp) {
    std::vector<Vec2> nodes;
    for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= n; ++i) {
            const Real X = static_cast<Real>(i) / n, Y = static_cast<Real>(j) / n;
            const Real b = kind == "wavy" ? amp * std::sin(2 * mms_ns::kPi * X) * std::sin(2 * mms_ns::kPi * Y) : 0.0;
            nodes.push_back({X + b, Y + 0.8 * b});
        }
    return mesh::buildMesh(n, n, std::move(nodes));
}
}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: %s N [options]  (see source header)\n", argv[0]);
        return 2;
    }
    const int n = std::atoi(argv[1]);
    std::string grid = "cartesian", integrator = "lusgs";
    Real amp = 0.05, mu = 0.01, pr = 0.72, cfl = -1.0, tol = 1e-10;
    long maxIter = 20000;
    bool truncation = false;
    verification::SchemeOptions scheme;
    scheme.muscl = true;
    scheme.recon.limiter = reconstruction::Limiter::None;
    for (int a = 2; a < argc; ++a) {
        bool bad = false;
        if (verification::parseSchemeOption(argc, argv, a, scheme, bad)) {
            if (bad) { std::fprintf(stderr, "bad value for %s\n", argv[a - 1]); return 2; }
            continue;
        }
        const std::string s = argv[a];
        auto next = [&]() -> std::string {
            if (a + 1 >= argc) { std::fprintf(stderr, "%s needs a value\n", s.c_str()); std::exit(2); }
            return argv[++a];
        };
        if (s == "--grid") grid = next();
        else if (s == "--amp") amp = std::atof(next().c_str());
        else if (s == "--mu") mu = std::atof(next().c_str());
        else if (s == "--pr") pr = std::atof(next().c_str());
        else if (s == "--integrator") integrator = next();
        else if (s == "--cfl") cfl = std::atof(next().c_str());
        else if (s == "--tol") tol = std::atof(next().c_str());
        else if (s == "--max-iter") maxIter = std::atol(next().c_str());
        else if (s == "--truncation") truncation = true;
        else { std::fprintf(stderr, "unknown option %s\n", s.c_str()); return 2; }
    }
    if (grid != "cartesian" && grid != "wavy") { std::fprintf(stderr, "--grid cartesian|wavy\n"); return 2; }

    auto exact = [](Vec2 x) { return mms_ns::exactPrim(x.x, x.y, kGamma); };
    bc::Conditions bcs;
    bcs.dirichlet = exact;
    for (bc::Side s : {bc::Side::IMin, bc::Side::IMax, bc::Side::JMin, bc::Side::JMax})
        bcs.segments.push_back({s, 0, -1, bc::Type::Dirichlet, {}, 0.0});
    viscous::Model visc;
    visc.muRef = mu;
    visc.prandtl = pr;
    solver::Options opt;
    opt.muscl = scheme.muscl;
    opt.recon = scheme.recon;
    opt.integrator = integrator == "rk4" ? solver::Integrator::RK4 : solver::Integrator::LUSGS;
    opt.cfl = cfl > 0 ? cfl : (opt.integrator == solver::Integrator::RK4 ? 1.0 : 1000.0);
    opt.cflStart = std::min(opt.cfl, 10.0);
    opt.cflRampIterations = 20;

    solver::FlowSolver s(makeGrid(n, grid, amp), bcs, GasModel{kGamma}, visc, opt);
    const auto& m = s.mesh();
    std::vector<Cons> src(m.cellCount(), Cons{});
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const Vec2 c = m.centroid[m.cell(i, j)];
            src[m.cell(i, j)] = mms_ns::source(c.x, c.y, kGamma, mu, pr);
        }
    s.setSource(src);
    s.initialize(exact);

    long iters = 0;
    Real res = 0.0;
    if (truncation) {
        res = s.computeResidual();
    } else {
        iters = s.run(maxIter, 0.0, tol);
        res = s.computeResidual();
        if (!(res <= tol * 10)) std::fprintf(stderr, "warning: N=%d not converged, residual %.3e\n", n, res);
    }

    const char* names[4] = {"rho", "rhou", "rhov", "rhoE"};
    Real l1[4] = {0, 0, 0, 0}, l2[4] = {0, 0, 0, 0}, li[4] = {0, 0, 0, 0}, vol = 0.0;
    const GasModel gas{kGamma};
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            Cons e;
            if (truncation) e = (1.0 / m.volume[c]) * s.residual()[c];
            else e = s.conservative()[c] - gas.toConservative(exact(m.centroid[c]));
            const Real comp[4] = {e.rho, e.rhou, e.rhov, e.rhoE};
            for (int k = 0; k < 4; ++k) {
                const Real a = std::fabs(comp[k]);
                l1[k] += a * m.volume[c];
                l2[k] += a * a * m.volume[c];
                li[k] = std::fmax(li[k], a);
            }
            vol += m.volume[c];
        }
    for (int k = 0; k < 4; ++k)
        std::printf("%d,%.17g,%ld,%.6e,%s,%.10e,%.10e,%.10e\n", n, 1.0 / n, iters, res, names[k], l1[k] / vol,
                    std::sqrt(l2[k] / vol), li[k]);
    return 0;
}

// Dual time stepping: temporal order of BDF1 / BDF2 on an advected isentropic vortex (self-convergence in
// dt on a fixed grid, so the spatial error cancels).
#include <doctest/doctest.h>

#include <cmath>
#include <memory>
#include <vector>

#include "mesh/structured_mesh.hpp"
#include "solver/flow_solver.hpp"

using namespace cfd2d;

namespace {
// Isentropic vortex (Shu 1998, strength beta) in this code's scaling (a_inf = 1, p_inf = 1 / gamma):
// Shu's state with rho_inf = p_inf = 1 has a_inf = sqrt(gamma), so u -> u / sqrt(gamma), p -> p / gamma.
Prim vortex(Vec2 x, Real gamma, Real mach) {
    const Real beta = 2.0, pi = 3.14159265358979323846;
    const Real r2 = x.x * x.x + x.y * x.y, e = std::exp(0.5 * (1.0 - r2));
    const Real T = 1.0 - (gamma - 1.0) * beta * beta / (8.0 * gamma * pi * pi) * e * e;
    const Real rho = std::pow(T, 1.0 / (gamma - 1.0));
    const Real s = std::sqrt(gamma);
    return {rho, mach - beta / (2.0 * pi) * x.y * e / s, beta / (2.0 * pi) * x.x * e / s, rho * T / gamma};
}

std::vector<Real> densityAt(Real tEnd, Real dt, int order) {
    bc::Conditions c;
    c.freeStream = {1.0, 0.5, 0.0, 1.0 / 1.4};
    c.segments = {{bc::Side::IMin, 0, -1, bc::Type::Farfield}, {bc::Side::IMax, 0, -1, bc::Type::Farfield},
                  {bc::Side::JMin, 0, -1, bc::Type::Farfield}, {bc::Side::JMax, 0, -1, bc::Type::Farfield}};
    solver::Options o;
    o.integrator = solver::Integrator::Newton;
    o.recon.limiter = reconstruction::Limiter::None;
    o.cfl = 10.0;
    o.cflStart = 10.0;
    o.physicalDt = dt;
    o.bdfOrder = order;
    solver::FlowSolver s(mesh::cartesianMesh(32, 32, -5.0, 5.0, -5.0, 5.0), c, GasModel{1.4}, viscous::Model{}, o);
    s.initialize([](Vec2 x) { return vortex(x, 1.4, 0.5); });
    const int n = static_cast<int>(std::lround(tEnd / dt));
    for (int k = 0; k < n; ++k) s.advanceTime(100, 1e-11);
    CHECK(s.time() == doctest::Approx(tEnd));
    CHECK(s.timeStep() == n);
    std::vector<Real> rho;
    for (int j = 0; j < 32; ++j)
        for (int i = 0; i < 32; ++i) rho.push_back(s.primitive()[s.mesh().cell(i, j)].rho);
    return rho;
}

Real l2(const std::vector<Real>& a, const std::vector<Real>& b) {
    Real sum = 0.0;
    for (size_t k = 0; k < a.size(); ++k) sum += (a[k] - b[k]) * (a[k] - b[k]);
    return std::sqrt(sum / a.size());
}
}  // namespace

TEST_CASE("dual time stepping: BDF2 is second order and BDF1 first order in time") {
    const Real T = 2.0;
    for (int order : {1, 2}) {
        // reference dt = finest / 8 (BDF2: its error is 1/64 of the finest one)
        const auto ref = densityAt(T, 0.00625, order);
        const Real e1 = l2(densityAt(T, 0.2, order), ref), e2 = l2(densityAt(T, 0.1, order), ref),
                   e3 = l2(densityAt(T, 0.05, order), ref);
        const Real p12 = std::log2(e1 / e2), p23 = std::log2(e2 / e3);
        MESSAGE("BDF" << order << ": errors " << e1 << " " << e2 << " " << e3 << ", orders " << p12 << " " << p23);
        // BDF1 against a reference only 8x finer: its own error lowers the observed order by ~0.15
        CHECK(p23 > (order == 2 ? 1.9 : 0.8));
        CHECK(p23 < order + 0.3);
    }
}

TEST_CASE("dual time stepping: the first step of BDF2 is implicit Euler") {
    // one step of BDF2 with a single stored level equals one step of BDF1
    const auto a = densityAt(0.2, 0.2, 2), b = densityAt(0.2, 0.2, 1);
    CHECK(l2(a, b) < 1e-14);
}

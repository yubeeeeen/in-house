// Spalart-Allmaras model: constants and source term cross-checks (see spalart_allmaras.hpp).
#include <doctest/doctest.h>

#include <cmath>
#include <initializer_list>
#include <memory>
#include <string>

#include "mesh/structured_mesh.hpp"
#include "solver/flow_solver.hpp"
#include "turbulence/spalart_allmaras.hpp"

using namespace cfd2d;
using C = turbulence::SAConstants;

TEST_CASE("SA: derived constant cw1 and fv1") {
    // cw1 = cb1 / kappa^2 + (1 + cb2) / sigma = 0.80607 + 2.43300
    CHECK(C::cw1 == doctest::Approx(3.2390678).epsilon(1e-7));
    CHECK(turbulence::fv1(C::cv1) == doctest::Approx(0.5));  // chi = cv1 is the half point of fv1
    CHECK(turbulence::eddyViscosity(1.2, -1e-3, 1e-5) == 0.0);
    CHECK(turbulence::eddyViscosity(1.2, 1.0, 1e-6) == doctest::Approx(1.2).epsilon(1e-12));  // fv1 -> 1
}

TEST_CASE("SA: log-layer equilibrium (production + diffusion = destruction)") {
    // In the log layer nu~ = kappa u_tau d and S = u_tau / (kappa d); with nu -> 0 (chi -> inf) fv2 -> 0,
    // S~ = S, r = 1, fw = 1. Diffusion: 1/sigma [d/dy(nu~ dnu~/dy) + cb2 (dnu~/dy)^2]
    // = (1 + cb2)/sigma kappa^2 u_tau^2. The balance holds only with cw1 = cb1/kappa^2 + (1 + cb2)/sigma.
    for (Real d : {1e-3, 1e-2, 0.1}) {
        const Real utau = 0.04, nu = 1e-12;
        const Real nut = C::kappa * utau * d, S = utau / (C::kappa * d);
        const Real pd = turbulence::source(nut, nu, S, d, false);
        const Real diff = (1.0 + C::cb2) / C::sigma * C::kappa * C::kappa * utau * utau;
        CHECK(std::fabs(pd + diff) < 1e-6 * diff);  // remainder O(1/chi) from fv2 = 1/(1 + chi) != 0
    }
}

TEST_CASE("SA: negative branch (SA-neg) is continuous at nu~ = 0, and fn keeps diffusion positive") {
    const Real nu = 1e-5, S = 50.0, d = 0.01;
    const Real eps = 1e-12;
    CHECK(std::fabs(turbulence::source(eps, nu, S, d, false) - turbulence::source(-eps, nu, S, d, false)) < 1e-9);
    // production slope: cb1 S (1) for nu~ > 0 (S~ -> S near 0) vs cb1 (1 - ct3) S for nu~ < 0
    const Real h = 1e-9;
    const Real slopePos = turbulence::source(h, nu, S, d, false) / h;
    const Real slopeNeg = turbulence::source(-h, nu, S, d, false) / -h;
    CHECK(slopePos == doctest::Approx(C::cb1 * S).epsilon(1e-3));
    CHECK(slopeNeg == doctest::Approx(C::cb1 * (1.0 - C::ct3) * S).epsilon(1e-3));
    for (Real chi : {-0.5, -2.0, -10.0, -100.0}) CHECK(turbulence::diffusivity(chi * nu, nu) > 0.0);
    CHECK(turbulence::diffusivity(2e-5, nu) == doctest::Approx(3e-5));
}

TEST_CASE("SA: S~ limiting (TMR note 1(c)) keeps S~ positive and continuous at Sbar = -cv2 S") {
    // fv2 < 0 for 1 < chi < ~ (fv2 = 1 - chi/(1 + chi fv1)): Sbar can be strongly negative near walls.
    // The modified S~ is continuous at the switch and stays >= 0.3 S. Probed through r: with ft2 off,
    // source = cb1 S~ nu~ - cw1 fw(r) (nu~/d)^2, both continuous in S~, so the source must be too.
    const Real nu = 1.0, d = 0.01;
    const Real nut = 3.0;  // chi = 3: fv2 < 0
    const Real chi = nut / nu, f1 = turbulence::fv1(chi), f2 = 1.0 - chi / (1.0 + chi * f1);
    REQUIRE(f2 < 0.0);
    const Real Sbar = nut * f2 / (C::kappa * C::kappa * d * d);
    const Real Sswitch = -Sbar / C::cv2;  // Sbar = -cv2 S here
    const Real a = turbulence::source(nut, nu, Sswitch * (1.0 + 1e-9), d, false);
    const Real b = turbulence::source(nut, nu, Sswitch * (1.0 - 1e-9), d, false);
    CHECK(std::fabs(a - b) < 1e-6 * std::fabs(a));
}

TEST_CASE("SA in the solver: wall distance, wall boundary condition, uniform flow without walls effects") {
    // channel half: no-slip wall at y = 0 (from x = 0.25), symmetry before it, farfield elsewhere
    bc::Conditions c;
    c.freeStream = {1.0, 0.2, 0.0, 1.0 / 1.4};
    c.segments = {{bc::Side::JMin, 0, 4, bc::Type::Symmetry},
                  {bc::Side::JMin, 4, -1, bc::Type::NoSlipWall},
                  {bc::Side::IMin, 0, -1, bc::Type::Farfield},
                  {bc::Side::IMax, 0, -1, bc::Type::Farfield},
                  {bc::Side::JMax, 0, -1, bc::Type::Farfield}};
    viscous::Model v;
    v.muRef = 0.2 / 1e5;
    solver::Options o;
    o.turbulence = true;
    o.integrator = solver::Integrator::LUSGS;
    o.cfl = 20;
    const auto m = mesh::cartesianMesh(16, 12, 0.0, 1.0, 0.0, 0.5);
    solver::FlowSolver s(m, c, GasModel{1.4}, v, o);
    s.initialize(c.freeStream);
    // wall distance: y above the wall, distance to the leading-edge point (0.25, 0) upstream of it
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < 16; ++i) {
            const int k = m.cell(i, j);
            const Vec2 x = m.centroid[k];
            const Real d = x.x >= 0.25 ? x.y : std::hypot(x.x - 0.25, x.y);
            CHECK(s.wallDistance()[k] == doctest::Approx(d).epsilon(1e-12));
        }
    // initial nu~ = 3 nu_inf, so mu_t = rho nu~ fv1(3) in the interior
    const Real nu = v.muRef;
    CHECK(s.nuTilde()[m.cell(3, 3)] == doctest::Approx(3.0 * nu));
    CHECK(s.eddyViscosity()[m.cell(3, 3)] == doctest::Approx(3.0 * nu * turbulence::fv1(3.0)));
    for (int n = 0; n < 50; ++n) s.iterate();
    // no-slip wall ghosts mirror nu~ (nu~ = 0 on the wall face); symmetry ghosts copy it
    for (int i = 0; i < 16; ++i) {
        const Real in = s.nuTilde()[m.cell(i, 0)], g = s.nuTilde()[m.cell(i, -1)];
        CHECK(g == doctest::Approx(i >= 4 ? -in : in));
    }
}

TEST_CASE("SA: strongly coupled Newton-Krylov converges to the loosely coupled LU-SGS solution") {
    auto solve = [](solver::Integrator integ, long& iterations, bool lines = false, int sequence = 0,
                    int multigrid = 1, Real physicalDt = 0.0) {
        bc::Conditions c;
        c.freeStream = {1.0, 0.2, 0.0, 1.0 / 1.4};
        c.segments = {{bc::Side::JMin, 0, 4, bc::Type::Symmetry},
                      {bc::Side::JMin, 4, -1, bc::Type::NoSlipWall},
                      {bc::Side::IMin, 0, -1, bc::Type::Farfield},
                      {bc::Side::IMax, 0, -1, bc::Type::PressureOutlet},
                      {bc::Side::JMax, 0, -1, bc::Type::Farfield}};
        viscous::Model v;
        v.muRef = 0.2 / 1e6;
        solver::Options o;
        o.turbulence = true;
        o.integrator = integ;
        o.cfl = 20;
        o.newtonCflMax = 1e4;
        o.newtonBlockLines = lines;
        o.multigridLevels = multigrid;
        o.physicalDt = physicalDt;
        o.bdfOrder = 1;
        o.recon.limiter = reconstruction::Limiter::None;
        auto s = std::make_unique<solver::FlowSolver>(mesh::cartesianMesh(20, 16, -0.25, 1.0, 0.0, 0.5, 1.0, 1000.0), c,
                                                      GasModel{1.4}, v, o);
        s->initialize(c.freeStream);
        int levels = 0;
        s->startFromCoarseGrids(sequence, 1e-4, 500, [&](const solver::FlowSolver& g, long) {
            ++levels;
            CHECK(g.mesh().ni == (levels == sequence ? 10 : 5));  // coarsest first
        });
        CHECK(levels == sequence);
        if (physicalDt > 0.0) {
            // dual time (URANS path): march in physical time to the steady state
            iterations = 0;
            for (int k = 0; k < 60; ++k) iterations += s->advanceTime(40, 1e-8, nullptr, 1e-12);
            return s;
        }
        iterations = s->run(30000, 1e-10);
        return s;
    };
    long nL = 0, nN = 0;
    const auto a = solve(solver::Integrator::LUSGS, nL);
    const auto b = solve(solver::Integrator::Newton, nN);
    MESSAGE("LU-SGS (loosely coupled) " << nL << ", Newton (strongly coupled) " << nN);
    CHECK(nN < 200);
    Real du = 0.0, dnut = 0.0, nutMax = 0.0;
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 20; ++i) {
            const int k = a->mesh().cell(i, j);
            du = std::max(du, std::fabs(a->primitive()[k].u - b->primitive()[k].u));
            dnut = std::max(dnut, std::fabs(a->nuTilde()[k] - b->nuTilde()[k]));
            nutMax = std::max(nutMax, std::fabs(a->nuTilde()[k]));
        }
    MESSAGE("max |du| " << du << ", max |dnu~| / max nu~ " << dnut / nutMax);
    CHECK(du < 1e-8);
    CHECK(dnut < 1e-6 * nutMax);
    // block line preconditioner (j-lines solved exactly, nu~ too): same solution
    long nB = 0;
    const auto d = solve(solver::Integrator::Newton, nB, true);
    Real diff = 0.0;
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 20; ++i) {
            const int c = d->mesh().cell(i, j);
            diff = std::max(diff, std::fabs(d->primitive()[c].u - a->primitive()[c].u));
        }
    MESSAGE("Newton with block lines " << nB << " steps, max |du| " << diff);
    CHECK(nB < 300);
    CHECK(diff < 1e-9);
    // grid sequencing (10 x 8, then 20 x 16): same solution
    long nS = 0;
    const auto e = solve(solver::Integrator::Newton, nS, false, 1);
    Real diffS = 0.0;
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 20; ++i) {
            const int c = e->mesh().cell(i, j);
            diffS = std::max(diffS, std::fabs(e->primitive()[c].u - a->primitive()[c].u));
        }
    MESSAGE("Newton from the 10 x 8 grid " << nS << " steps, max |du| " << diffS);
    CHECK(diffS < 1e-9);
    // multigrid (mean flow on the coarse levels with the restricted eddy viscosity, nu~ on the finest): same solution
    long nM = 0;
    const auto g = solve(solver::Integrator::LUSGS, nM, false, 0, 2);
    CHECK(g->multigridLevels() == 2);
    Real diffM = 0.0, nutM = 0.0;
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 20; ++i) {
            const int c = g->mesh().cell(i, j);
            diffM = std::max(diffM, std::fabs(g->primitive()[c].u - a->primitive()[c].u));
            nutM = std::max(nutM, std::fabs(g->nuTilde()[c] - a->nuTilde()[c]));
        }
    MESSAGE("LU-SGS with 2 multigrid levels " << nM << " iterations, max |du| " << diffM << ", nu~ " << nutM / nutMax);
    CHECK(nM < nL);
    CHECK(diffM < 1e-8);
    CHECK(nutM < 1e-6 * nutMax);
    // dual time stepping with SA (BDF1, large dt): the time terms of U and nu~ vanish at the steady state
    long nT = 0;
    const auto h = solve(solver::Integrator::Newton, nT, false, 0, 1, 1e3);
    Real diffT = 0.0, nutT = 0.0;
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 20; ++i) {
            const int c = h->mesh().cell(i, j);
            diffT = std::max(diffT, std::fabs(h->primitive()[c].u - a->primitive()[c].u));
            nutT = std::max(nutT, std::fabs(h->nuTilde()[c] - a->nuTilde()[c]));
        }
    MESSAGE("dual time (60 steps of dt 1e3) " << nT << " inner iterations, max |du| " << diffT << ", nu~ " << nutT / nutMax);
    CHECK(h->timeStep() == 60);
    CHECK(diffT < 1e-8);
    CHECK(nutT < 1e-6 * nutMax);
}

TEST_CASE("wake cut (C-grid): ghosts are the cells across the cut, and the cut-face fluxes cancel") {
    const auto m = mesh::readPlot3d(std::string(CFD2D_SOURCE_DIR) + "/tests/regression/solver/naca_c_small.p3d");
    REQUIRE(m.ni == 48);
    bc::Conditions c;
    c.freeStream = {1.0, 0.15, 0.03, 1.0 / 1.4};
    c.segments = {{bc::Side::JMin, 0, 8, bc::Type::Cut},
                  {bc::Side::JMin, 8, 40, bc::Type::NoSlipWall},
                  {bc::Side::JMin, 40, 48, bc::Type::Cut},
                  {bc::Side::JMax, 0, -1, bc::Type::Farfield},
                  {bc::Side::IMin, 0, -1, bc::Type::Farfield},
                  {bc::Side::IMax, 0, -1, bc::Type::Farfield}};
    viscous::Model v;
    v.muRef = 0.15 / 1e4;
    solver::Options o;
    o.turbulence = true;
    o.integrator = solver::Integrator::Newton;
    o.recon.limiter = reconstruction::Limiter::VanAlbada;
    solver::FlowSolver s(m, c, GasModel{1.4}, v, o);
    // a smooth non-uniform state (so that slopes, gradients and the viscous flux are all non-trivial)
    s.initialize([](Vec2 x) {
        return Prim{1.0 + 0.05 * std::sin(x.x) * std::cos(x.y), 0.15 + 0.02 * std::cos(0.7 * x.y),
                    0.03 + 0.01 * std::sin(0.5 * x.x + x.y), 1.0 / 1.4 * (1.0 + 0.03 * std::cos(x.x - x.y))};
    });
    s.computeResidual();
    const auto& W = s.primitive();
    const auto& F = s.fluxJ();
    Real worst = 0.0, scale = 0.0;
    for (int i = 0; i < 8; ++i) {
        // ghost (i, -1) = cell (ni-1-i, 0), geometry included
        const int g = m.cell(i, -1), p = m.cell(47 - i, 0);
        CHECK(W[g].rho == W[p].rho);
        CHECK(W[g].u == W[p].u);
        CHECK(s.mesh().centroid[g].x == s.mesh().centroid[p].x);
        // the same physical face seen from both sides: equal and opposite fluxes (inviscid + viscous)
        const Cons a = F[m.jface(i, 0)], b = F[m.jface(47 - i, 0)];
        worst = std::max({worst, std::fabs(a.rho + b.rho), std::fabs(a.rhou + b.rhou), std::fabs(a.rhov + b.rhov),
                          std::fabs(a.rhoE + b.rhoE)});
        scale = std::max({scale, std::fabs(a.rhou), std::fabs(a.rhoE)});
    }
    MESSAGE("cut-face flux mismatch " << worst << " (flux scale " << scale << ")");
    CHECK(worst < 1e-13 * scale);
}

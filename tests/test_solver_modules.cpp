// Unit tests of the structured-grid solver modules: mesh, bc, viscous, solver, io/config.
#include "bc/boundary.hpp"
#include "io/config.hpp"
#include "mesh/structured_mesh.hpp"
#include "core/small_matrix.hpp"
#include "flux/roe.hpp"
#include "solver/case_setup.hpp"
#include "solver/flow_solver.hpp"
#include "viscous/viscous.hpp"

#include <doctest/doctest.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <random>
#include <string>

using namespace cfd2d;

namespace {

// Smooth non-orthogonal grid on [0,1]^2 with random interior jitter (still valid cells).
mesh::StructuredMesh distortedMesh(int n, Real jitter, unsigned seed = 7) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<Real> d(-jitter, jitter);
    std::vector<Vec2> nodes;
    for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= n; ++i) {
            const Real X = static_cast<Real>(i) / n, Y = static_cast<Real>(j) / n;
            const Real b = 0.05 * std::sin(2 * M_PI * X) * std::sin(2 * M_PI * Y);
            Vec2 p{X + b, Y + 0.8 * b};
            if (i > 0 && i < n && j > 0 && j < n) p = p + Vec2{d(rng) / n, d(rng) / n};
            nodes.push_back(p);
        }
    return mesh::buildMesh(n, n, std::move(nodes));
}

Real total(const mesh::StructuredMesh& m) {
    Real v = 0.0;
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) v += m.volume[m.cell(i, j)];
    return v;
}

}  // namespace

TEST_CASE("mesh: Cartesian metrics, closed cells, stretching") {
    const auto m = mesh::cartesianMesh(8, 4, 0.0, 2.0, 0.0, 1.0, 1.0, 3.0);
    CHECK(total(m) == doctest::Approx(2.0).epsilon(1e-14));
    // every cell is closed: sum of outward area vectors = 0
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const Vec2 s = m.Si[m.iface(i + 1, j)] - m.Si[m.iface(i, j)] + m.Sj[m.jface(i, j + 1)] - m.Sj[m.jface(i, j)];
            CHECK(std::fabs(s.x) + std::fabs(s.y) < 1e-15);
        }
    // stretching: last/first interval = 3 in y
    const Real first = m.node(0, 1).y - m.node(0, 0).y, last = m.node(0, 4).y - m.node(0, 3).y;
    CHECK(last / first == doctest::Approx(3.0));
    // area vectors point along +i / +j with the face length as magnitude
    CHECK(m.Si[m.iface(3, 0)].x == doctest::Approx(first));
    CHECK(m.Sj[m.jface(0, 2)].y == doctest::Approx(0.25));
}

TEST_CASE("mesh: ghost centroids continue grid lines through the face midpoint") {
    const auto m = distortedMesh(8, 0.2);
    for (int j = 0; j < m.nj; ++j) {
        const Vec2 mid = 0.5 * (m.node(0, j) + m.node(0, j + 1));
        const Vec2 a = m.centroid[m.cell(-1, j)], b = m.centroid[m.cell(0, j)];
        CHECK(norm(0.5 * (a + b) - mid) < 1e-14);
        CHECK(m.volume[m.cell(-2, j)] == m.volume[m.cell(1, j)]);
    }
}

TEST_CASE("mesh: folded or clockwise grids are rejected") {
    std::vector<Vec2> nodes;
    for (int j = 0; j <= 2; ++j)
        for (int i = 0; i <= 2; ++i) nodes.push_back({static_cast<Real>(-i), static_cast<Real>(j)});  // mirrored
    CHECK_THROWS(mesh::buildMesh(2, 2, nodes));
}

TEST_CASE("mesh: Plot3D round trip and O-grid detection") {
    std::vector<Vec2> nodes;
    const int ni = 16, nj = 4;
    for (int j = 0; j <= nj; ++j)
        for (int i = 0; i <= ni; ++i) {
            const Real t = -2 * M_PI * i / ni, r = 1.0 + j;  // clockwise in i, outward in j
            nodes.push_back({r * std::cos(t), r * std::sin(t)});
        }
    nodes[ni] = nodes[0];
    for (int j = 0; j <= nj; ++j) nodes[j * (ni + 1) + ni] = nodes[j * (ni + 1)];
    const auto m = mesh::buildMesh(ni, nj, nodes, true);
    const std::string path = "test_ogrid.p3d";
    mesh::writePlot3d(path, m);
    const auto r = mesh::readPlot3d(path);
    std::remove(path.c_str());
    CHECK(r.periodicI);
    CHECK(r.ni == ni);
    CHECK(total(r) == doctest::Approx(total(m)).epsilon(1e-14));
    // periodic ghost cells are the real cells on the other side
    CHECK(norm(r.centroid[r.cell(-1, 2)] - r.centroid[r.cell(ni - 1, 2)]) == 0.0);
}

TEST_CASE("bc: far field, walls and coverage") {
    const GasModel gas{1.4};
    const Prim inf{1.0, 0.5, 0.1, 1.0 / 1.4};
    // interior = free stream -> boundary state = free stream, for inflow and outflow faces
    for (Vec2 n : {Vec2{1, 0}, Vec2{-1, 0}, Vec2{0, 1}}) {
        const Prim b = bc::farfieldState(inf, inf, n, gas);
        CHECK(b.rho == doctest::Approx(1.0));
        CHECK(b.u == doctest::Approx(0.5));
        CHECK(b.p == doctest::Approx(1.0 / 1.4));
    }
    // supersonic outflow takes the interior state
    const Prim fast{1.2, 2.0, 0.0, 0.8};
    CHECK(bc::farfieldState(fast, inf, {1, 0}, gas).rho == doctest::Approx(1.2));

    const auto m = mesh::cartesianMesh(4, 4, 0, 1, 0, 1);
    bc::Conditions c;
    c.freeStream = inf;
    c.segments = {{bc::Side::JMin, 0, -1, bc::Type::SlipWall, {}, 0.0},
                  {bc::Side::JMax, 0, -1, bc::Type::NoSlipWall, {0.3, 0.0}, 0.0},
                  {bc::Side::IMin, 0, -1, bc::Type::Farfield, {}, 0.0},
                  {bc::Side::IMax, 0, 2, bc::Type::Extrapolation, {}, 0.0},
                  {bc::Side::IMax, 2, 4, bc::Type::Extrapolation, {}, 0.0}};
    CHECK_NOTHROW(bc::validate(m, c));
    std::vector<Prim> W(m.cellCount(), Prim{1.0, 0.2, 0.4, 0.7});
    bc::apply(m, c, gas, W);
    // slip wall: normal velocity reversed, tangential kept
    CHECK(W[m.cell(1, -1)].v == doctest::Approx(-0.4));
    CHECK(W[m.cell(1, -1)].u == doctest::Approx(0.2));
    // no-slip: face average equals the wall velocity
    CHECK(0.5 * (W[m.cell(1, 4)].u + W[m.cell(1, 3)].u) == doctest::Approx(0.3));
    CHECK(0.5 * (W[m.cell(1, 4)].v + W[m.cell(1, 3)].v) == doctest::Approx(0.0));

    c.segments.pop_back();  // leaves two faces uncovered
    CHECK_THROWS(bc::validate(m, c));
}

TEST_CASE("bc: far-field vortex keeps total enthalpy and entropy, decays like 1/r") {
    const GasModel gas{1.4};
    bc::Conditions c;
    c.freeStream = {1.0, 0.5, 0.0, 1.0 / 1.4};
    CHECK(bc::farfieldReference(c, {10, 3}, gas).u == 0.5);  // disabled
    c.vortex.enabled = true;
    c.vortex.circulation = 0.1;
    const Prim near = bc::farfieldReference(c, {0.25, 10.0}, gas), far = bc::farfieldReference(c, {0.25, 20.0}, gas);
    CHECK(near.u > 0.5);  // positive lift: faster above the body
    CHECK((near.u - 0.5) / (far.u - 0.5) == doctest::Approx(2.0).epsilon(1e-9));
    CHECK(gas.totalEnthalpy(near) == doctest::Approx(gas.totalEnthalpy(c.freeStream)).epsilon(1e-14));
    CHECK(near.p / std::pow(near.rho, 1.4) == doctest::Approx((1.0 / 1.4)).epsilon(1e-14));
}

TEST_CASE("viscous: face gradient is exact for linear fields; Couette stress and heat flux") {
    const Real g = 1.4;
    // u = 2x + 3y, v = -x + y, T linear; cell gradients exact
    auto state = [&](Vec2 x) { return Prim{1.0, 2 * x.x + 3 * x.y, -x.x + x.y, (1.0 + 0.1 * x.x - 0.2 * x.y) / g}; };
    const viscous::Gradient exact{{2, 3}, {-1, 1}, {0.1, -0.2}};
    const Vec2 xL{0.1, 0.2}, xR{0.35, 0.27};
    const auto f = viscous::faceGradient(state(xL), state(xR), exact, exact, xL, xR, g);
    CHECK(f.u.x == doctest::Approx(2.0));
    CHECK(f.u.y == doctest::Approx(3.0));
    CHECK(f.T.y == doctest::Approx(-0.2));

    viscous::Model mod;
    mod.muRef = 0.01;
    mod.gamma = g;
    // Couette: u = y, tau_xy = mu, flux through S = (0, 1): x-momentum mu, energy u tau_xy
    const viscous::Gradient couette{{0, 1}, {0, 0}, {0, 0}};
    const Prim W{1.0, 0.5, 0.0, 1.0 / g};
    const Cons F = viscous::viscousFlux(W, W, couette, {0, 1}, mod);
    CHECK(F.rho == 0.0);
    CHECK(F.rhou == doctest::Approx(0.01));
    CHECK(F.rhov == doctest::Approx(0.0));
    CHECK(F.rhoE == doctest::Approx(0.005));
    // Fourier: q = -k dT/dy, k = mu / (Pr (gamma - 1)); energy flux = -q
    const viscous::Gradient heat{{0, 0}, {0, 0}, {0, 2.0}};
    const Prim W0{1.0, 0.0, 0.0, 1.0 / g};
    CHECK(viscous::viscousFlux(W0, W0, heat, {0, 1}, mod).rhoE == doctest::Approx(0.01 / (0.72 * 0.4) * 2.0));
    // Sutherland: mu(T = 1) = muRef
    mod.sutherland = true;
    CHECK(mod.viscosity(1.0) == doctest::Approx(0.01));
    CHECK(mod.viscosity(2.0) > 0.01 * std::sqrt(2.0));
}

TEST_CASE("solver: uniform flow is preserved exactly on a distorted grid (Euler and Navier-Stokes)") {
    const Prim inf{1.0, 0.6, 0.2, 1.0 / 1.4};
    for (Real mu : {0.0, 0.01}) {
        bc::Conditions c;
        c.freeStream = inf;
        for (bc::Side s : {bc::Side::IMin, bc::Side::IMax, bc::Side::JMin, bc::Side::JMax})
            c.segments.push_back({s, 0, -1, bc::Type::Farfield, {}, 0.0});
        viscous::Model v;
        v.muRef = mu;
        solver::FlowSolver s(distortedMesh(12, 0.25), c, GasModel{1.4}, v, solver::Options{});
        s.initialize(inf);
        CHECK(s.computeResidual() < 1e-13);
        for (int k = 0; k < 5; ++k) s.iterate();
        const Prim w = s.primitive()[s.mesh().cell(5, 7)];
        CHECK(w.u == doctest::Approx(0.6).epsilon(1e-12));
    }
}

TEST_CASE("solver: Couette flow between plates is reproduced (linear profile)") {
    // lower wall at rest, upper wall moving with U = 0.2; isothermal effects negligible at this speed
    const auto m = mesh::cartesianMesh(4, 16, 0.0, 0.25, 0.0, 1.0);
    bc::Conditions c;
    c.freeStream = {1.0, 0.0, 0.0, 1.0 / 1.4};
    c.segments = {{bc::Side::JMin, 0, -1, bc::Type::NoSlipWall, {}, 0.0},
                  {bc::Side::JMax, 0, -1, bc::Type::NoSlipWall, {0.2, 0.0}, 0.0},
                  {bc::Side::IMin, 0, -1, bc::Type::Extrapolation, {}, 0.0},
                  {bc::Side::IMax, 0, -1, bc::Type::Extrapolation, {}, 0.0}};
    viscous::Model v;
    v.muRef = 0.05;
    solver::Options o;
    o.cfl = 200;
    o.cflRampIterations = 10;
    solver::FlowSolver s(m, c, GasModel{1.4}, v, o);
    s.initialize(c.freeStream);
    s.run(3000, 1e-11);
    for (int j = 0; j < 16; j += 5) {
        const int cell = s.mesh().cell(2, j);
        CHECK(s.primitive()[cell].u == doctest::Approx(0.2 * s.mesh().centroid[cell].y).epsilon(2e-3));
    }
    // wall shear on the lower wall: mu U / h
    const auto loads = s.loads();
    for (const auto& p : loads.surface)
        if (p.segment == 0) CHECK(p.tauWall == doctest::Approx(0.05 * 0.2).epsilon(2e-3));
}

TEST_CASE("config: parsing, overrides, unknown keys") {
    const std::string path = "test_case.cfg";
    {
        std::ofstream f(path);
        f << "# comment\nmach = 0.5   # trailing\nbc = jmin slip_wall\nbc = jmax farfield\ntypo = 1\n";
    }
    auto c = io::Config::fromFile(path);
    std::remove(path.c_str());
    c.parseAssignment("mach=0.8");
    CHECK(c.getReal("mach", 0) == doctest::Approx(0.8));
    CHECK(c.all("bc").size() == 2);
    CHECK(c.getReal("missing", 3.0) == 3.0);
    CHECK_THROWS(c.getBool("mach", false));
    const auto unused = c.unusedKeys();
    REQUIRE(unused.size() == 1);
    CHECK(unused[0] == "typo");
}

TEST_CASE("mesh: translationally periodic channel, ghost centroids shifted by the period") {
    const auto m = mesh::cartesianMesh(4, 3, 0.0, 2.0, 0.0, 1.0, 1.0, 1.0, true);
    CHECK(m.periodicI);
    CHECK(m.period.x == doctest::Approx(2.0));
    CHECK(m.period.y == doctest::Approx(0.0).epsilon(1e-15));
    for (int j = 0; j < 3; ++j) {
        // ghost (-1, j) continues the grid to the left of cell (0, j): x = -0.25
        CHECK(m.centroid[m.cell(-1, j)].x == doctest::Approx(-0.25));
        CHECK(m.centroid[m.cell(-2, j)].x == doctest::Approx(-0.75));
        CHECK(m.centroid[m.cell(4, j)].x == doctest::Approx(2.25));
        CHECK(m.centroid[m.cell(5, j)].y == doctest::Approx(m.centroid[m.cell(1, j)].y));
    }
    // a sheared grid whose i-boundaries are not translates of each other is rejected
    std::vector<Vec2> nodes;
    for (int j = 0; j <= 2; ++j)
        for (int i = 0; i <= 2; ++i) nodes.push_back({i + (i == 2 ? 0.1 * j : 0.0), static_cast<Real>(j)});
    CHECK_THROWS(mesh::buildMesh(2, 2, nodes, true));
}

TEST_CASE("bc: rotating no-slip wall, ghost velocity averages to omega x r at the face") {
    // ring of 16 cells, inner radius 1, outer 2; i clockwise, j outward
    const int ni = 16, nj = 2;
    std::vector<Vec2> nodes;
    for (int j = 0; j <= nj; ++j)
        for (int i = 0; i <= ni; ++i) {
            const Real t = -2.0 * M_PI * (i % ni) / ni, r = 1.0 + 0.5 * j;
            nodes.push_back({r * std::cos(t), r * std::sin(t)});
        }
    const auto m = mesh::buildMesh(ni, nj, nodes, true);
    bc::Conditions c;
    bc::Segment wall{bc::Side::JMin, 0, -1, bc::Type::NoSlipWall, {}, 0.0};
    wall.wallOmega = 0.3;
    c.segments = {{bc::Side::IMin, 0, -1, bc::Type::Periodic}, {bc::Side::IMax, 0, -1, bc::Type::Periodic}, wall,
                  {bc::Side::JMax, 0, -1, bc::Type::NoSlipWall}};
    REQUIRE_NOTHROW(bc::validate(m, c));
    std::vector<Prim> W(m.cellCount(), Prim{1.0, 0.0, 0.0, 1.0 / 1.4});
    bc::apply(m, c, GasModel{1.4}, W);
    for (int i = 0; i < ni; ++i) {
        const Vec2 x = bc::faceCentre(m, bc::Side::JMin, i);
        const Prim& g = W[m.cell(i, -1)];
        const Prim& in = W[m.cell(i, 0)];
        CHECK(0.5 * (g.u + in.u) == doctest::Approx(-0.3 * x.y).epsilon(1e-12));
        CHECK(0.5 * (g.v + in.v) == doctest::Approx(0.3 * x.x).epsilon(1e-12));
    }
}

TEST_CASE("solver: walls are impermeable, residuals of a closed box sum to zero") {
    // Box with slip and no-slip (resting, adiabatic) walls and a pressure bump. The cell residuals
    // telescope, so their sum is the net flux through the walls: it must vanish for mass, and for
    // energy (resting adiabatic walls do no work and conduct no heat). Before the wall-flux fix the
    // Roe dissipation of the face pressure jump leaked mass, which a closed domain cannot shed
    // (Taylor-Couette stalled at 1e-7). (LU-SGS with local time steps is not conservative in
    // pseudo-time, so the test checks the residual, i.e. the steady equations.)
    const auto m = distortedMesh(12, 0.2);
    bc::Conditions c;
    c.freeStream = {1.0, 0.0, 0.0, 1.0 / 1.4};
    c.segments = {{bc::Side::JMin, 0, -1, bc::Type::SlipWall},
                  {bc::Side::JMax, 0, -1, bc::Type::NoSlipWall},
                  {bc::Side::IMin, 0, -1, bc::Type::NoSlipWall},
                  {bc::Side::IMax, 0, -1, bc::Type::SlipWall}};
    viscous::Model v;
    v.muRef = 0.01;
    solver::Options o;
    o.cfl = 5;
    solver::FlowSolver s(m, c, GasModel{1.4}, v, o);
    s.initialize([](Vec2 x) {
        const Real b = std::exp(-20.0 * ((x.x - 0.4) * (x.x - 0.4) + (x.y - 0.6) * (x.y - 0.6)));
        return Prim{1.0 + 0.2 * b, 0.1 * b, -0.05 * b, (1.0 + 0.3 * b) / 1.4};
    });
    for (int pass = 0; pass < 2; ++pass) {
        s.computeResidual();
        Real mass = 0.0, energy = 0.0, scale = 0.0;
        for (int j = 0; j < m.nj; ++j)
            for (int i = 0; i < m.ni; ++i) {
                const Cons& r = s.residual()[m.cell(i, j)];
                mass += r.rho;
                energy += r.rhoE;
                scale += std::fabs(r.rho) + std::fabs(r.rhoE);
            }
        REQUIRE(scale > 1e-3);
        CHECK(std::fabs(mass) < 1e-14 * scale);
        CHECK(std::fabs(energy) < 1e-14 * scale);
        s.run(20, 0.0);
    }
}

TEST_CASE("config: periodic channel, body force, rotating wall") {
    const std::string path = "test_channel.cfg";
    {
        std::ofstream f(path);
        f << "grid = cartesian 4 8 0 0.5 0 1\nperiodic_i = true\nref_velocity = 0.1\nreynolds = 10\n"
             "body_force = 0.01 0\nbc = imin periodic\nbc = imax periodic\n"
             "bc = jmin noslip_wall omega=0.2 cx=1 cy=-1 T=1.1\nbc = jmax noslip_wall\n";
    }
    auto cfg = io::Config::fromFile(path);
    std::remove(path.c_str());
    auto c = solver::setupCase(cfg);
    CHECK(c.solver->mesh().periodicI);
    CHECK(c.solver->options().bodyForce.x == doctest::Approx(0.01));
    const auto& seg = c.solver->conditions().segments[2];
    CHECK(seg.wallOmega == doctest::Approx(0.2));
    CHECK(seg.rotationCentre.x == doctest::Approx(1.0));
    CHECK(seg.rotationCentre.y == doctest::Approx(-1.0));
    CHECK(seg.wallTemperature == doctest::Approx(1.1));
    CHECK(cfg.unusedKeys().empty());
}

TEST_CASE("multigrid: coarse meshes and boundary ranges") {
    CHECK(mesh::coarseningFactor(8) == 2);
    CHECK(mesh::coarseningFactor(4) == 2);
    CHECK(mesh::coarseningFactor(2) == 1);  // a channel 2 cells wide is not coarsened further
    CHECK(mesh::coarseningFactor(7) == 1);
    const auto m = distortedMesh(12, 0.2);
    const auto c = mesh::coarsen(m, 2, 2);
    REQUIRE(c.ni == 6);
    REQUIRE(c.nj == 6);
    CHECK(c.node(3, 4).x == m.node(6, 8).x);
    CHECK(c.node(3, 4).y == m.node(6, 8).y);
    CHECK(total(c) == doctest::Approx(total(m)).epsilon(1e-12));  // straight outer edges
    const auto s = mesh::coarsen(m, 1, 2);  // semi-coarsening in j
    CHECK(s.ni == 12);
    CHECK(s.nj == 6);
    CHECK_THROWS(mesh::coarsen(mesh::cartesianMesh(5, 4, 0, 1, 0, 1), 2, 2));

    bc::Conditions b;
    b.segments = {{bc::Side::JMin, 0, 24, bc::Type::Symmetry}, {bc::Side::JMin, 24, -1, bc::Type::NoSlipWall},
                  {bc::Side::IMin, 0, 6, bc::Type::Farfield}, {bc::Side::IMin, 6, -1, bc::Type::Farfield}};
    const auto bc2 = bc::coarsen(b, 2, 1);  // j-side ranges halve with fi, i-side ranges with fj
    CHECK(bc2.segments[0].end == 12);
    CHECK(bc2.segments[1].begin == 12);
    CHECK(bc2.segments[1].end == -1);
    CHECK(bc2.segments[2].end == 6);
    CHECK(bc::canCoarsen(b, 2, 2));
    b.segments[2].end = 5;
    b.segments[3].begin = 5;
    CHECK_FALSE(bc::canCoarsen(b, 2, 2));
    CHECK(bc::canCoarsen(b, 2, 1));
}

TEST_CASE("multigrid: uniform flow stays exact (forcing vanishes)") {
    const Prim inf{1.0, 0.6, 0.2, 1.0 / 1.4};
    bc::Conditions c;
    c.freeStream = inf;
    for (bc::Side s : {bc::Side::IMin, bc::Side::IMax, bc::Side::JMin, bc::Side::JMax})
        c.segments.push_back({s, 0, -1, bc::Type::Farfield});
    viscous::Model v;
    v.muRef = 0.01;
    solver::Options o;
    o.multigridLevels = 3;
    solver::FlowSolver s(distortedMesh(16, 0.25), c, GasModel{1.4}, v, o);
    CHECK(s.multigridLevels() == 3);
    s.initialize(inf);
    for (int k = 0; k < 5; ++k) s.iterate();
    CHECK(s.computeResidual() < 1e-13);
}

TEST_CASE("multigrid: converges to the single-grid solution, in far fewer cycles") {
    // FAS: the coarse levels only accelerate; the converged state is the fine-grid discrete solution.
    // Open domain (far field fixes the state level; in a closed box the total mass is a free parameter
    // that pseudo-time drift sets differently). Viscous flow over an isothermal wall, distorted grid.
    auto solve = [](int levels, long& iterations) {
        bc::Conditions c;
        c.freeStream = {1.0, 0.3, 0.0, 1.0 / 1.4};
        c.segments = {{bc::Side::JMin, 0, -1, bc::Type::NoSlipWall, {}, 1.0},
                      {bc::Side::IMin, 0, -1, bc::Type::Farfield},
                      {bc::Side::IMax, 0, -1, bc::Type::Farfield},
                      {bc::Side::JMax, 0, -1, bc::Type::Farfield}};
        viscous::Model v;
        v.muRef = 0.3 / 50.0;
        solver::Options o;
        o.cfl = 50;
        o.recon.limiter = reconstruction::Limiter::None;
        o.multigridLevels = levels;
        auto s = std::make_unique<solver::FlowSolver>(distortedMesh(16, 0.1), c, GasModel{1.4}, v, o);
        s->initialize(c.freeStream);
        iterations = s->run(20000, 1e-11);
        return s;
    };
    long nSingle = 0, nMulti = 0;
    const auto a = solve(1, nSingle);
    const auto b = solve(3, nMulti);
    MESSAGE("16 x 16: single grid " << nSingle << ", multigrid " << nMulti << " iterations");
    CHECK(nMulti * 2 < nSingle);
    Real diff = 0.0;
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 16; ++i) {
            const int c = a->mesh().cell(i, j);
            diff = std::max({diff, std::fabs(a->primitive()[c].u - b->primitive()[c].u),
                             std::fabs(a->primitive()[c].v - b->primitive()[c].v),
                             std::fabs(a->primitive()[c].p - b->primitive()[c].p)});
        }
    MESSAGE("max difference " << diff);
    CHECK(diff < 1e-9);
}

TEST_CASE("closed domain: total mass stays at its initial value; the converged state no longer depends on the path") {
    // Lid-driven cavity (isothermal walls). Without the mass constraint single grid and multigrid
    // converged to different members of the steady family (different total mass, max velocity
    // difference 2.7e-5 at lid speed 0.2); with it they reach the same discrete solution.
    auto solve = [](int levels, bool fix, long& iterations) {
        bc::Conditions c;
        c.freeStream = {1.0, 0.0, 0.0, 1.0 / 1.4};
        c.segments = {{bc::Side::JMin, 0, -1, bc::Type::NoSlipWall, {}, 1.0},
                      {bc::Side::IMin, 0, -1, bc::Type::Symmetry},
                      {bc::Side::IMax, 0, -1, bc::Type::NoSlipWall, {}, 1.0},
                      {bc::Side::JMax, 0, -1, bc::Type::NoSlipWall, {0.2, 0.0}, 1.0}};
        viscous::Model v;
        v.muRef = 0.2 / 100.0;
        solver::Options o;
        o.cfl = 100;
        o.recon.limiter = reconstruction::Limiter::None;
        o.multigridLevels = levels;
        o.fixTotalMass = fix;
        auto s = std::make_unique<solver::FlowSolver>(distortedMesh(16, 0.1), c, GasModel{1.4}, v, o);
        s->initialize(c.freeStream);
        CHECK(s->totalMassFixed() == fix);
        const Real m0 = s->totalMass();
        iterations = s->run(20000, 1e-11);
        if (fix) CHECK(s->totalMass() == doctest::Approx(m0).epsilon(1e-13));
        return s;
    };
    auto maxDiff = [](const solver::FlowSolver& a, const solver::FlowSolver& b) {
        Real d = 0.0;
        for (int j = 0; j < 16; ++j)
            for (int i = 0; i < 16; ++i) {
                const int c = a.mesh().cell(i, j);
                const Prim& x = a.primitive()[c];
                const Prim& y = b.primitive()[c];
                d = std::max({d, std::fabs(x.rho - y.rho), std::fabs(x.u - y.u), std::fabs(x.v - y.v), std::fabs(x.p - y.p)});
            }
        return d;
    };
    long n1 = 0, n2 = 0, n3 = 0, n4 = 0;
    const auto a = solve(1, true, n1);
    const auto b = solve(3, true, n2);
    const auto c = solve(1, false, n3);
    const auto d = solve(3, false, n4);
    MESSAGE("mass fixed: single grid " << n1 << ", multigrid " << n2 << " iterations (not fixed: " << n3 << ", " << n4 << "); difference " << maxDiff(*a, *b)
                                       << " (not fixed: " << maxDiff(*c, *d) << ")");
    CHECK(maxDiff(*a, *b) < 1e-9);
    CHECK(maxDiff(*c, *d) > 1e-7);  // documents the path dependence the constraint removes

    // open domains are not constrained
    bc::Conditions open;
    open.segments = {{bc::Side::JMin, 0, -1, bc::Type::NoSlipWall}, {bc::Side::JMax, 0, -1, bc::Type::Farfield},
                     {bc::Side::IMin, 0, -1, bc::Type::Periodic}, {bc::Side::IMax, 0, -1, bc::Type::Periodic}};
    CHECK_FALSE(bc::isClosed(open));
    open.segments[1].type = bc::Type::SlipWall;
    CHECK(bc::isClosed(open));
}

TEST_CASE("block-tridiagonal solve matches the assembled system") {
    std::mt19937 rng(3);
    std::uniform_real_distribution<Real> d(-1.0, 1.0);
    const int n = 7;
    std::vector<Mat4> lower(n), diag(n), upper(n);
    std::vector<Vec4> rhs(n);
    for (int k = 0; k < n; ++k)
        for (int r = 0; r < 4; ++r) {
            for (int c = 0; c < 4; ++c) {
                lower[k][r][c] = d(rng);
                upper[k][r][c] = d(rng);
                diag[k][r][c] = d(rng) + (r == c ? 9.0 : 0.0);
            }
            rhs[k][r] = d(rng);
        }
    const std::vector<Mat4> L = lower, D = diag, U = upper;
    const std::vector<Vec4> b = rhs;
    solveBlockTridiagonal(lower, diag, upper, rhs);
    auto add = [](Vec4& y, const Vec4& t) {
        for (int r = 0; r < 4; ++r) y[r] += t[r];
    };
    for (int k = 0; k < n; ++k) {  // residual of the original system
        Vec4 y = mul(D[k], rhs[k]);
        if (k > 0) add(y, mul(L[k], rhs[k - 1]));
        if (k < n - 1) add(y, mul(U[k], rhs[k + 1]));
        for (int r = 0; r < 4; ++r) CHECK(y[r] == doctest::Approx(b[k][r]).epsilon(1e-12));
    }
    const Mat4 Dinv = inverse(D[0]);
    const Mat4 I = mul(D[0], Dinv);
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c) CHECK(I[r][c] == doctest::Approx(r == c ? 1.0 : 0.0).scale(1.0).epsilon(1e-13));
}

TEST_CASE("line-implicit smoother: same converged solution as LU-SGS, fewer iterations on a stretched grid") {
    // viscous flow over an isothermal wall on a grid stretched towards the wall (aspect ratio ~100)
    auto solve = [](solver::Integrator integ, int levels, long& iterations) {
        bc::Conditions c;
        c.freeStream = {1.0, 0.3, 0.0, 1.0 / 1.4};
        c.segments = {{bc::Side::JMin, 0, -1, bc::Type::NoSlipWall, {}, 1.0},
                      {bc::Side::IMin, 0, -1, bc::Type::Farfield},
                      {bc::Side::IMax, 0, -1, bc::Type::Farfield},
                      {bc::Side::JMax, 0, -1, bc::Type::Farfield}};
        viscous::Model v;
        v.muRef = 0.3 / 2000.0;
        solver::Options o;
        o.cfl = 50;
        o.recon.limiter = reconstruction::Limiter::None;
        o.integrator = integ;
        o.multigridLevels = levels;
        auto s = std::make_unique<solver::FlowSolver>(mesh::cartesianMesh(16, 32, 0.0, 1.0, 0.0, 0.5, 1.0, 60.0), c,
                                                      GasModel{1.4}, v, o);
        s->initialize(c.freeStream);
        iterations = s->run(40000, 1e-11);
        return s;
    };
    long nL = 0, nLine = 0, nMgL = 0, nMgLine = 0;
    const auto a = solve(solver::Integrator::LUSGS, 1, nL);
    const auto b = solve(solver::Integrator::LineImplicit, 1, nLine);
    const auto c = solve(solver::Integrator::LUSGS, 3, nMgL);
    const auto d = solve(solver::Integrator::LineImplicit, 3, nMgLine);
    MESSAGE("LU-SGS " << nL << ", line " << nLine << ", multigrid LU-SGS " << nMgL << ", multigrid line " << nMgLine);
    CHECK(nLine * 2 < nL);
    CHECK(nMgLine < nMgL);
    Real diff = 0.0;
    for (int j = 0; j < 32; ++j)
        for (int i = 0; i < 16; ++i) {
            const int k = a->mesh().cell(i, j);
            for (const auto* s : {b.get(), c.get(), d.get()})
                diff = std::max({diff, std::fabs(a->primitive()[k].u - s->primitive()[k].u),
                                 std::fabs(a->primitive()[k].v - s->primitive()[k].v),
                                 std::fabs(a->primitive()[k].p - s->primitive()[k].p)});
        }
    MESSAGE("max difference " << diff);
    CHECK(diff < 1e-9);
}

TEST_CASE("Newton-Krylov: same converged solution as LU-SGS, in a few tens of steps") {
    // the stretched viscous wall case of the line-implicit test, with a smooth limiter (Venkatakrishnan)
    auto solve = [](solver::Integrator integ, bool block, bool line, long& iterations) {
        bc::Conditions c;
        c.freeStream = {1.0, 0.3, 0.0, 1.0 / 1.4};
        c.segments = {{bc::Side::JMin, 0, -1, bc::Type::NoSlipWall, {}, 1.0},
                      {bc::Side::IMin, 0, -1, bc::Type::Farfield},
                      {bc::Side::IMax, 0, -1, bc::Type::Farfield},
                      {bc::Side::JMax, 0, -1, bc::Type::Farfield}};
        viscous::Model v;
        v.muRef = 0.3 / 2000.0;
        solver::Options o;
        o.cfl = 50;
        o.recon.limiter = reconstruction::Limiter::Venkatakrishnan;
        o.integrator = integ;
        o.newtonBlockPreconditioner = block;
        o.newtonLinePreconditioner = line;
        auto s = std::make_unique<solver::FlowSolver>(mesh::cartesianMesh(16, 32, 0.0, 1.0, 0.0, 0.5, 1.0, 60.0), c,
                                                      GasModel{1.4}, v, o);
        s->initialize(c.freeStream);
        iterations = s->run(40000, 1e-11);
        return s;
    };
    long nL = 0, nBlock = 0, nLu = 0, nLine = 0;
    const auto a = solve(solver::Integrator::LUSGS, false, false, nL);
    const auto b = solve(solver::Integrator::Newton, true, false, nBlock);
    const auto c = solve(solver::Integrator::Newton, false, false, nLu);
    const auto d = solve(solver::Integrator::Newton, false, true, nLine);
    MESSAGE("LU-SGS " << nL << ", Newton (block) " << nBlock << ", Newton (LU-SGS) " << nLu << ", Newton (line) "
                      << nLine);
    CHECK(nBlock < 40);
    CHECK(nLu < 60);
    CHECK(nLine < 60);
    Real diff = 0.0;
    for (int j = 0; j < 32; ++j)
        for (int i = 0; i < 16; ++i) {
            const int k = a->mesh().cell(i, j);
            for (const auto* s : {b.get(), c.get(), d.get()})
                diff = std::max({diff, std::fabs(a->primitive()[k].u - s->primitive()[k].u),
                                 std::fabs(a->primitive()[k].v - s->primitive()[k].v),
                                 std::fabs(a->primitive()[k].p - s->primitive()[k].p)});
        }
    MESSAGE("max difference " << diff);
    CHECK(diff < 1e-9);
}

TEST_CASE("limiter freezing: the frozen residual equals the limited residual at the freezing state") {
    // phi = s_limited / s_central is stored at the first residual evaluation after the trigger, and the
    // slopes become phi * s_central; at the same state the residual must not change
    auto make = [](Real freeze) {
        bc::Conditions c;
        c.freeStream = {1.0, 0.5, 0.0, 1.0 / 1.4};
        c.segments = {{bc::Side::JMin, 0, -1, bc::Type::NoSlipWall, {}, 1.0},
                      {bc::Side::IMin, 0, -1, bc::Type::Farfield},
                      {bc::Side::IMax, 0, -1, bc::Type::Farfield},
                      {bc::Side::JMax, 0, -1, bc::Type::Farfield}};
        viscous::Model v;
        v.muRef = 0.5 / 1000.0;
        solver::Options o;
        o.cfl = 20;
        o.recon.limiter = reconstruction::Limiter::Minmod;
        o.freezeLimiter = freeze;
        auto s = std::make_unique<solver::FlowSolver>(mesh::cartesianMesh(16, 16, 0.0, 1.0, 0.0, 0.5, 1.0, 10.0), c,
                                                      GasModel{1.4}, v, o);
        s->initialize(c.freeStream);
        return s;
    };
    // freezeLimiter = 1 triggers after the first iteration; both solvers are in the same state then
    auto limited = make(0.0), frozen = make(1.0);
    limited->iterate();
    frozen->iterate();
    CHECK_FALSE(frozen->limiterFrozen());
    const Real r0 = limited->computeResidual();
    const Real r1 = frozen->computeResidual();  // records phi
    CHECK(frozen->limiterFrozen());
    const Real r2 = frozen->computeResidual();  // phi * central slope
    CHECK(r1 == doctest::Approx(r0).epsilon(1e-14));
    CHECK(r2 == doctest::Approx(r0).epsilon(1e-12));
    MESSAGE("limited " << r0 << ", frozen " << r2);
}

TEST_CASE("bc: characteristic pressure outlet imposes p_inf at the face") {
    // The ghost state lies on the outgoing characteristic of the interior state (p + rho a u_n and the
    // entropy carried out), so the face Riemann problem returns p_inf; with only p replaced in the
    // ghost the face pressure was (p_i + p_inf) / 2.
    const GasModel gas{1.4};
    const auto m = mesh::cartesianMesh(4, 3, 0.0, 1.0, 0.0, 1.0);
    bc::Conditions c;
    c.freeStream = {1.0, 0.3, 0.0, 1.0 / 1.4};
    c.segments = {{bc::Side::IMax, 0, -1, bc::Type::PressureOutlet}, {bc::Side::IMin, 0, -1, bc::Type::Farfield},
                  {bc::Side::JMin, 0, -1, bc::Type::SlipWall}, {bc::Side::JMax, 0, -1, bc::Type::SlipWall}};
    std::vector<Prim> W(m.cellCount(), Prim{1.0, 0.3, 0.0, 1.0 / 1.4});
    const Prim Wi{1.02, 0.25, 0.04, 1.0 / 1.4 * 1.003};
    W[m.cell(3, 1)] = Wi;
    bc::apply(m, c, gas, W);
    const Prim& Wg = W[m.cell(4, 1)];
    const Real a = gas.soundSpeed(Wi);
    CHECK(Wg.p == doctest::Approx(c.freeStream.p).epsilon(1e-15));
    CHECK(Wg.p + Wi.rho * a * Wg.u == doctest::Approx(Wi.p + Wi.rho * a * Wi.u).epsilon(1e-14));
    CHECK(Wg.v == doctest::Approx(Wi.v));
    // face flux = physical flux of the ghost (boundary) state, to second order in p_i - p_inf
    const Vec2 S = m.Si[m.iface(4, 1)];
    const Cons F = flux::roeFlux(Wi, Wg, S, gas, flux::RoeOptions{});
    const Cons Fb = flux::physicalFlux(Wg, S, gas);
    const Real dp = std::fabs(Wi.p - Wg.p);
    CHECK(std::fabs(F.rhou - Fb.rhou) < 50.0 * dp * dp);
    CHECK(std::fabs(F.rho - Fb.rho) < 50.0 * dp * dp);
    // supersonic outflow: everything extrapolated
    W[m.cell(3, 1)] = Prim{1.0, 1.5, 0.0, 1.0 / 1.4};
    bc::apply(m, c, gas, W);
    CHECK(W[m.cell(4, 1)].p == doctest::Approx(1.0 / 1.4));
    CHECK(W[m.cell(4, 1)].u == doctest::Approx(1.5));
}

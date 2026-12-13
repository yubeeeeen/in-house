// Unit tests of the structured-grid solver modules: mesh, bc, viscous, solver, io/config.
#include "bc/boundary.hpp"
#include "io/config.hpp"
#include "mesh/structured_mesh.hpp"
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

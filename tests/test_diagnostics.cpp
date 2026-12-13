// Tests for verification/diagnostics/positivity_diagnostics.hpp
#include "diagnostics/positivity_diagnostics.hpp"

#include "doctest/doctest.h"

#include <cmath>

using namespace cfd2d;
using namespace cfd2d::diagnostics;

namespace {
const GasModel gas{1.4};
}

TEST_CASE("D3: Roe intermediate state goes negative in a strong double rarefaction") {
    // Toro's "123 problem": two rarefactions moving apart, near-vacuum in the middle.
    const Prim L{1.0, -2.0, 0.0, 0.4}, R{1.0, 2.0, 0.0, 0.4};
    const PositivityCheck chk = roeIntermediatePositivity(L, R, {1, 0}, gas);
    CHECK_FALSE(chk.positive);
    CHECK(chk.minRho < 0.0);  // rho* = 1 + alpha_0 = 1 - 1.715 < 0 (hand calculation)
}

TEST_CASE("D3: Roe intermediate states stay positive for a mild jump and for Sod") {
    CHECK(roeIntermediatePositivity({1.0, 0.1, 0.0, 0.7}, {1.05, 0.12, 0.0, 0.72}, {1, 0}, gas).positive);
    CHECK(roeIntermediatePositivity({1.0, 0.0, 0.0, 1.0}, {0.125, 0.0, 0.0, 0.1}, {1, 0}, gas).positive);
}

TEST_CASE("D3: the outer intermediate states are the left and right states") {
    const Prim L{1.0, 0.3, -0.1, 0.8}, R{0.7, 0.5, 0.2, 0.5};
    const auto s = roeIntermediateStates(L, R, {0.6, 0.8}, gas);
    const Cons UR = gas.toConservative(R);
    // s[2] + alpha_3 r_3 must reach U_R exactly (Roe property), so s[3] is U_R
    CHECK(s[3].rho == doctest::Approx(UR.rho));
    CHECK(s[0].rho == doctest::Approx(L.rho));
}

TEST_CASE("D4: Rusanov flux is consistent and conservative") {
    const Prim W{1.2, 0.3, -0.4, 0.9};
    const Vec2 S{0.6, -0.8};
    const Cons F = rusanovFlux(W, W, S, gas), P = flux::physicalFlux(W, S, gas);
    CHECK(F.rho == doctest::Approx(P.rho));
    CHECK(F.rhoE == doctest::Approx(P.rhoE));
    const Prim L{1.0, -2.0, 0.0, 0.4}, R{1.0, 2.0, 0.0, 0.4};
    const Cons a = rusanovFlux(L, R, S, gas), b = rusanovFlux(R, L, -S, gas);
    CHECK(a.rho == doctest::Approx(-b.rho));
    CHECK(a.rhou == doctest::Approx(-b.rhou));
}

TEST_CASE("D4: first-order Rusanov update of the 123 problem stays positive at CFL 0.5") {
    // cells: L L | R R, update the two middle cells with dt = 0.5 h / smax
    const Prim L{1.0, -2.0, 0.0, 0.4}, R{1.0, 2.0, 0.0, 0.4};
    const Vec2 S{1, 0};
    const Real smax = 2.0 + gas.soundSpeed(L);
    const Real lam = 0.5 / smax;  // dt / h
    const Cons Fmid = rusanovFlux(L, R, S, gas), FL = rusanovFlux(L, L, S, gas), FR = rusanovFlux(R, R, S, gas);
    const Prim newL = gas.toPrimitive(gas.toConservative(L) - lam * (Fmid - FL));
    const Prim newR = gas.toPrimitive(gas.toConservative(R) - lam * (FR - Fmid));
    CHECK(newL.rho > 0);
    CHECK(newL.p > 0);
    CHECK(newR.rho > 0);
    CHECK(newR.p > 0);
}

TEST_CASE("D6: odd-even indicator") {
    CHECK(oddEvenIndicator(1.0, 1.0, 1.0) == 0.0);
    CHECK(oddEvenIndicator(1.0, 1.1, 1.2) == doctest::Approx(0.0));   // linear: no sawtooth
    CHECK(oddEvenIndicator(1.0, 1.3, 1.0) == doctest::Approx(0.6 / 1.3));
}

TEST_CASE("D8: transonic rarefaction detection") {
    // left subsonic (u - a < 0), right supersonic (u - a > 0): sonic point in the q - a wave
    const Prim L{1.0, 0.9, 0.0, 1.0 / 1.4}, R{0.7, 1.3, 0.0, 0.45};
    const SonicInfo s = transonicExpansion(L, R, {1, 0}, gas);
    CHECK(s.transonic);
    CHECK(s.wave == 0);
    CHECK(s.lambdaL < 0);
    CHECK(s.lambdaR > 0);
    // a compressive jump with the same sign pattern reversed is not an expansion
    CHECK_FALSE(transonicExpansion(R, L, {1, 0}, gas).transonic);
}

TEST_CASE("D1: failure description names the flow type") {
    CellSnapshot c;
    c.x = 0.6;
    c.y = 0.2;
    c.before = {0.1, 2.0, 0.5, 0.01};
    c.W = {0.09, 2.0, 0.5, -0.001};
    c.nb = {Prim{0.2, 1.0, 0.0, 0.05}, Prim{0.08, 3.0, 0.0, 0.005}, Prim{0.1, 2.0, 0.0, 0.01}, Prim{0.1, 2.0, 1.0, 0.01}};
    const std::string s = describeFailure(c, 0.01, gas);
    CHECK(s.find("expansion") != std::string::npos);
}

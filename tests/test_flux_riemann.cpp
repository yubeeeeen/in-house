// Unit tests for HLLC and AUSM+-up (src/flux/riemann.*): properties every consistent upwind flux has, and
// the ones specific to each scheme (exact stationary contact, supersonic upwinding).
#include "flux/riemann.hpp"
#include "flux/roe.hpp"

#include "doctest/doctest.h"

#include <cmath>
#include <functional>
#include <string>
#include <vector>

using namespace cfd2d;
using namespace cfd2d::flux;

namespace {
const GasModel gas{1.4};

void checkClose(const Cons& a, const Cons& b, Real tol = 1e-12) {
    const Real va[4] = {a.rho, a.rhou, a.rhov, a.rhoE};
    const Real vb[4] = {b.rho, b.rhou, b.rhov, b.rhoE};
    for (int k = 0; k < 4; ++k) {
        CAPTURE(k);
        CHECK(std::fabs(va[k] - vb[k]) <= tol * std::max(1.0, std::fabs(vb[k])));
    }
}

const std::vector<Prim> states = {
    {1.0, 0.5, 0.0, 1.0 / 1.4},   {1.0, 0.01, 0.002, 1.0 / 1.4}, {0.8, -0.3, 0.4, 0.6},
    {1.3, 1.8, -0.2, 0.9},        {0.5, -2.2, 0.3, 0.3},         {2.0, 0.0, 0.0, 3.0},
    {0.125, 0.0, 0.0, 0.1 / 1.4}, {1.0, 0.9, 0.1, 1.0 / 1.4},
};
const std::vector<Vec2> areas = {{1.0, 0.0}, {0.0, 2.0}, {0.6, -0.8}, {-0.3, 0.1}};

using FluxFn = std::function<Cons(const Prim&, const Prim&, Vec2)>;
const std::vector<std::pair<std::string, FluxFn>> schemes = {
    {"hllc", [](const Prim& L, const Prim& R, Vec2 S) { return hllcFlux(L, R, S, gas); }},
    {"ausm+up (fa = 1)", [](const Prim& L, const Prim& R, Vec2 S) { return ausmUpFlux(L, R, S, gas); }},
    {"ausm+up M_inf 0.2", [](const Prim& L, const Prim& R, Vec2 S) { return ausmUpFlux(L, R, S, gas, {0.2}); }},
};
}  // namespace

TEST_CASE("HLLC, AUSM+-up: consistency F(W, W) = physical flux") {
    for (const auto& [name, F] : schemes)
        for (const auto& W : states)
            for (Vec2 S : areas) {
                CAPTURE(name);
                checkClose(F(W, W, S), physicalFlux(W, S, gas));
            }
}

TEST_CASE("HLLC, AUSM+-up: F(L, R, S) = -F(R, L, -S) and linear in |S|") {
    for (const auto& [name, F] : schemes)
        for (const auto& L : states)
            for (const auto& R : states)
                for (Vec2 S : areas) {
                    CAPTURE(name);
                    checkClose(F(L, R, S), -1.0 * F(R, L, -S));
                    checkClose(F(L, R, 2.5 * S), 2.5 * F(L, R, S));
                }
}

TEST_CASE("HLLC, AUSM+-up: a stationary contact (and shear) is kept exactly: only the pressure flux") {
    // q = 0 on both sides, equal pressure, density and tangential velocity jump
    const Vec2 S{0.6, 0.8};
    const Vec2 t{-0.8, 0.6};
    const Prim L{1.0, 0.3 * t.x, 0.3 * t.y, 0.7}, R{0.2, -0.5 * t.x, -0.5 * t.y, 0.7};
    for (const auto& [name, F] : schemes) {
        CAPTURE(name);
        checkClose(F(L, R, S), Cons{0.0, 0.7 * S.x, 0.7 * S.y, 0.0}, 1e-14);
    }
    // Roe dissipates nothing here either; for reference the three agree
    checkClose(roeFlux(L, R, S, gas), Cons{0.0, 0.7 * S.x, 0.7 * S.y, 0.0}, 1e-14);
}

TEST_CASE("HLLC, AUSM+-up: supersonic flow is fully upwind") {
    const Vec2 S{1.0, 0.0};
    const Prim L{1.0, 2.0, 0.1, 1.0 / 1.4}, R{1.4, 1.8, -0.2, 1.1 / 1.4};  // M > 1 on both sides, towards +x
    for (const auto& [name, F] : schemes) {
        CAPTURE(name);
        checkClose(F(L, R, S), physicalFlux(L, S, gas));
        checkClose(F(L, R, -1.0 * S), physicalFlux(R, -1.0 * S, gas));  // seen from R: flow from R... upwind is L
    }
}

TEST_CASE("HLLC, AUSM+-up: close to Roe for a weak jump (same linearization to first order)") {
    const Vec2 S{0.6, 0.8};
    const Prim L{1.0, 0.4, 0.1, 1.0 / 1.4};
    for (const auto& [name, F] : schemes) {
        CAPTURE(name);
        const Real e = 1e-4;
        const Prim R{1.0 + e, 0.4 - e, 0.1 + e, (1.0 + 2 * e) / 1.4};
        const Cons d = F(L, R, S) - roeFlux(L, R, S, gas);
        // the central part is common; the dissipation differs but is O(jump) = O(1e-4)
        CHECK(std::fabs(d.rho) < 1e-3);
        CHECK(std::fabs(d.rhoE) < 1e-3);
    }
}

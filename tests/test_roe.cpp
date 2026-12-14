// Unit tests for the flux module (src/flux/roe.*).
#include "flux/roe.hpp"

#include "doctest/doctest.h"

#include <cmath>
#include <string>
#include <vector>

using namespace cfd2d;
using namespace cfd2d::flux;

namespace {

const GasModel gas{1.4};

// |a - b| <= tol * max(1, |b|) for every component
void checkClose(const Cons& a, const Cons& b, Real tol = 1e-12) {
    const Real va[4] = {a.rho, a.rhou, a.rhov, a.rhoE};
    const Real vb[4] = {b.rho, b.rhou, b.rhov, b.rhoE};
    for (int k = 0; k < 4; ++k) {
        CAPTURE(k);
        CHECK(std::fabs(va[k] - vb[k]) <= tol * std::max(1.0, std::fabs(vb[k])));
    }
}

// A set of physically valid states: subsonic, supersonic, strong pressure jump, shear.
// Values are nondimensional (rho_inf = 1, a_inf = 1, p_inf = 1/gamma).
const std::vector<Prim> states = {
    {1.0, 0.5, 0.0, 1.0 / 1.4},    // freestream, M = 0.5
    {1.2, 0.3, -0.4, 0.9},          // subsonic, oblique
    {0.4, -2.0, 0.7, 0.2},          // supersonic, leftward
    {5.0, 0.0, 0.0, 10.0},          // high-pressure gas at rest
    {0.125, 0.1, 1.5, 0.1},         // light gas, strong tangential velocity
};

// Face area vectors with different orientations and lengths.
const std::vector<Vec2> areaVectors = {
    {1.0, 0.0},
    {0.0, 2.0},
    {-0.3, 0.4},
    {0.6, -0.8},
    {1e-3, 2e-3},
};

Vec2 unit(Vec2 S) { return (1.0 / norm(S)) * S; }

} // namespace

// ---------------------------------------------------------------------------------------------
// physicalFlux
// ---------------------------------------------------------------------------------------------
TEST_CASE("physicalFlux matches hand-computed values") {
    // W = (1.2, 0.5, -0.3, 0.8), S = (0.6, 0.8):
    // qS = 0.06, H = 3.5 * 0.8 / 1.2 + 0.17 = 2.50333...
    const Prim W{1.2, 0.5, -0.3, 0.8};
    const Cons F = physicalFlux(W, {0.6, 0.8}, gas);
    const Real H = 3.5 * 0.8 / 1.2 + 0.5 * (0.25 + 0.09);
    checkClose(F, Cons{0.072, 0.516, 0.6184, 1.2 * H * 0.06});
}

TEST_CASE("physicalFlux is linear in the area vector") {
    for (const auto& W : states)
        for (const auto& S : areaVectors) {
            const Cons F1 = physicalFlux(W, S, gas);
            const Cons F3 = physicalFlux(W, 3.0 * S, gas);
            checkClose(F3, 3.0 * F1);
            checkClose(physicalFlux(W, -S, gas), -1.0 * F1);
        }
}

TEST_CASE("physicalFlux with zero normal velocity carries only pressure") {
    const Prim W{1.1, 0.8, 0.6, 0.7};  // velocity (0.8, 0.6) is tangent to n = (-0.6, 0.8)
    const Vec2 n{-0.6, 0.8};
    checkClose(physicalFlux(W, n, gas), Cons{0.0, W.p * n.x, W.p * n.y, 0.0});
}

// ---------------------------------------------------------------------------------------------
// roeAverage
// ---------------------------------------------------------------------------------------------
TEST_CASE("roeAverage of two equal states is that state") {
    for (const auto& W : states) {
        const RoeAverage m = roeAverage(W, W, gas);
        CHECK(m.rho == doctest::Approx(W.rho).epsilon(1e-14));
        CHECK(m.u == doctest::Approx(W.u).epsilon(1e-14));
        CHECK(m.v == doctest::Approx(W.v).epsilon(1e-14));
        CHECK(m.H == doctest::Approx(gas.totalEnthalpy(W)).epsilon(1e-14));
        CHECK(m.a == doctest::Approx(gas.soundSpeed(W)).epsilon(1e-14));
    }
}

TEST_CASE("roeAverage uses sqrt(rho) weights") {
    // rhoL = 1, rhoR = 4  ->  weights 1/3 and 2/3, rho_roe = 2
    const Prim L{1.0, 0.3, -0.6, 1.0};
    const Prim R{4.0, 0.9, 0.0, 2.0};
    const RoeAverage m = roeAverage(L, R, gas);
    CHECK(m.rho == doctest::Approx(2.0));
    CHECK(m.u == doctest::Approx((0.3 + 2.0 * 0.9) / 3.0));
    CHECK(m.v == doctest::Approx((-0.6 + 0.0) / 3.0));
    CHECK(m.H == doctest::Approx((gas.totalEnthalpy(L) + 2.0 * gas.totalEnthalpy(R)) / 3.0));
}

// ---------------------------------------------------------------------------------------------
// hartenEntropyFix
// ---------------------------------------------------------------------------------------------
TEST_CASE("hartenEntropyFix leaves |lambda| >= delta unchanged") {
    CHECK(hartenEntropyFix(0.5, 0.1) == 0.5);
    CHECK(hartenEntropyFix(-0.5, 0.1) == 0.5);
    CHECK(hartenEntropyFix(0.1, 0.1) == 0.1);
}

TEST_CASE("hartenEntropyFix inside the threshold") {
    const Real delta = 0.2;
    CHECK(hartenEntropyFix(0.0, delta) == doctest::Approx(delta / 2));
    // continuous at |lambda| = delta
    CHECK(hartenEntropyFix(delta * (1 - 1e-12), delta) == doctest::Approx(delta));
    // never below |lambda|, even in sign
    for (Real lam = -delta; lam <= delta; lam += delta / 16) {
        CAPTURE(lam);
        CHECK(hartenEntropyFix(lam, delta) >= std::fabs(lam));
        CHECK(hartenEntropyFix(lam, delta) == doctest::Approx(hartenEntropyFix(-lam, delta)));
    }
}

TEST_CASE("hartenEntropyFix with delta <= 0 is plain |lambda|") {
    CHECK(hartenEntropyFix(0.0, 0.0) == 0.0);
    CHECK(hartenEntropyFix(-0.01, 0.0) == 0.01);
    CHECK(hartenEntropyFix(0.01, -1.0) == 0.01);
}

// ---------------------------------------------------------------------------------------------
// roeWaves: Roe's property U
// ---------------------------------------------------------------------------------------------
TEST_CASE("roeWaves: the waves add up to the jump in U and the jump in F.n") {
    for (size_t i = 0; i < states.size(); ++i)
        for (size_t j = 0; j < states.size(); ++j)
            for (const auto& S : areaVectors) {
                CAPTURE(i);
                CAPTURE(j);
                const Prim& L = states[i];
                const Prim& R = states[j];
                const Vec2 n = unit(S);
                const WaveDecomposition wd = roeWaves(L, R, n, gas);

                Cons sumU{}, sumF{};
                for (int k = 0; k < 4; ++k) {
                    sumU = sumU + wd.alpha[k] * wd.r[k];
                    sumF = sumF + (wd.lambda[k] * wd.alpha[k]) * wd.r[k];
                }
                checkClose(sumU, gas.toConservative(R) - gas.toConservative(L), 1e-11);
                checkClose(sumF, physicalFlux(R, n, gas) - physicalFlux(L, n, gas), 1e-11);
            }
}

TEST_CASE("roeWaves: no jump means no waves") {
    for (const auto& W : states) {
        const WaveDecomposition wd = roeWaves(W, W, unit({0.3, -0.7}), gas);
        for (int k = 0; k < 4; ++k) CHECK(wd.alpha[k] == 0.0);
    }
}

// ---------------------------------------------------------------------------------------------
// roeFlux
// ---------------------------------------------------------------------------------------------
TEST_CASE("roeFlux of a uniform flow equals the physical flux") {
    for (const auto& W : states)
        for (const auto& S : areaVectors)
            checkClose(roeFlux(W, W, S, gas), physicalFlux(W, S, gas), 1e-13);
}

TEST_CASE("roeFlux changes sign when left and right are swapped (and the normal reversed)") {
    // conservation: the flux leaving cell L through S is the flux entering cell R,
    // so F(L, R, S) = -F(R, L, -S)
    for (const auto& L : states)
        for (const auto& R : states)
            for (const auto& S : areaVectors) {
                const Cons F = roeFlux(L, R, S, gas);
                const Cons Fswap = roeFlux(R, L, -S, gas);
                checkClose(F, -1.0 * Fswap, 1e-12);
            }
}

TEST_CASE("roeFlux is proportional to the face length") {
    const Prim L = states[1], R = states[2];
    const Vec2 S{0.6, -0.8};
    checkClose(roeFlux(L, R, 2.5 * S, gas), 2.5 * roeFlux(L, R, S, gas));
    checkClose(roeFlux(L, R, Vec2{0.0, 0.0}, gas), Cons{});
}

TEST_CASE("roeFlux is fully upwind in supersonic flow") {
    // Both states move at M = 2 along +x: every wave goes right, so the flux is F(L).
    const Prim L{1.0, 2.0 * std::sqrt(1.4 * 0.8 / 1.0), 0.1, 0.8};
    const Prim R{1.3, 2.0 * std::sqrt(1.4 * 0.9 / 1.3), -0.2, 0.9};
    const Vec2 S{1.0, 0.0};
    checkClose(roeFlux(L, R, S, gas), physicalFlux(L, S, gas), 1e-12);
    // the same flow seen through the reversed face is fully upwind from the other side
    checkClose(roeFlux(R, L, -S, gas), physicalFlux(L, -S, gas), 1e-12);
}

TEST_CASE("entropy fix acts only near a sonic point") {
    // Supersonic case: acoustic eigenvalues are far from 0, the fix changes nothing.
    const Prim L{1.0, 2.0, 0.0, 1.0 / 1.4}, R{1.1, 2.1, 0.0, 0.8};
    const Vec2 S{1.0, 0.0};
    checkClose(roeFlux(L, R, S, gas, {0.1}), roeFlux(L, R, S, gas, {0.0}), 1e-14);

    // Transonic expansion (left subsonic, right supersonic): q - a changes sign across
    // the face, the fix adds dissipation and the flux differs from plain Roe.
    const Prim Ls{1.0, 0.9, 0.0, 1.0 / 1.4}, Rs{0.7, 1.3, 0.0, 0.45};
    const Cons fixed = roeFlux(Ls, Rs, S, gas, {0.1});
    const Cons plain = roeFlux(Ls, Rs, S, gas, {0.0});
    CHECK(std::fabs(fixed.rho - plain.rho) > 1e-6);
}

TEST_CASE("roeFlux low-Mach fix: unchanged at M >= 1 or without a normal-velocity jump, less dissipation otherwise") {
    const cfd2d::GasModel gas{1.4};
    const cfd2d::Vec2 S{0.6, 0.8};
    cfd2d::flux::RoeOptions roe, lm;
    lm.lowMachFix = true;
    auto same = [&](const cfd2d::Prim& L, const cfd2d::Prim& R) {
        const auto a = cfd2d::flux::roeFlux(L, R, S, gas, roe), b = cfd2d::flux::roeFlux(L, R, S, gas, lm);
        return a.rho == doctest::Approx(b.rho) && a.rhou == doctest::Approx(b.rhou) && a.rhov == doctest::Approx(b.rhov) &&
               a.rhoE == doctest::Approx(b.rhoE);
    };
    // supersonic states: z = 1
    CHECK(same({1.0, 1.5, 0.2, 1.0 / 1.4}, {1.1, 1.3, 0.1, 1.2 / 1.4}));
    // low Mach, jumps in p, rho and tangential velocity only (normal velocity continuous)
    CHECK(same({1.0, 0.08, -0.06, 1.0 / 1.4}, {1.02, 0.08 + 0.01 * 0.8, -0.06 - 0.01 * 0.6, 1.01 / 1.4}));
    // low Mach with a normal-velocity jump: the acoustic dissipation of the jump is scaled by z ~ M
    const cfd2d::Prim L{1.0, 0.03, 0.04, 1.0 / 1.4}, R{1.0, 0.03 + 0.02 * 0.6, 0.04 + 0.02 * 0.8, 1.0 / 1.4};
    const auto a = cfd2d::flux::roeFlux(L, R, S, gas, roe), b = cfd2d::flux::roeFlux(L, R, S, gas, lm);
    const auto c = 0.5 * (cfd2d::flux::physicalFlux(L, S, gas) + cfd2d::flux::physicalFlux(R, S, gas));
    // momentum dissipation along n: Roe ~ rho a dq |S|, LMRoe ~ z rho a dq |S|, z = M_R = 0.07
    const cfd2d::Real dRoe = c.rhou * 0.6 + c.rhov * 0.8 - (a.rhou * 0.6 + a.rhov * 0.8);
    const cfd2d::Real dLm = c.rhou * 0.6 + c.rhov * 0.8 - (b.rhou * 0.6 + b.rhov * 0.8);
    CHECK(dRoe > 0.0);
    CHECK(dLm == doctest::Approx(0.07 * dRoe).epsilon(0.05));
}

TEST_CASE("fluxJacobian: homogeneity A U = F and finite differences") {
    const GasModel gas{1.4};
    for (const Prim W : {Prim{1.2, 0.3, -0.7, 0.9}, Prim{0.4, -1.5, 0.2, 0.3}, Prim{1.0, 0.0, 0.0, 1.0 / 1.4}}) {
        for (const Vec2 S : {Vec2{0.6, 0.8}, Vec2{-1.3, 0.25}}) {
            const auto A = flux::fluxJacobian(W, S, gas);
            const Cons U = gas.toConservative(W);
            const Real u[4] = {U.rho, U.rhou, U.rhov, U.rhoE};
            const Cons F = flux::physicalFlux(W, S, gas);
            const Real f[4] = {F.rho, F.rhou, F.rhov, F.rhoE};
            for (int r = 0; r < 4; ++r) {  // Euler's theorem for the degree-one homogeneous flux
                Real au = 0.0;
                for (int c = 0; c < 4; ++c) au += A[r][c] * u[c];
                CHECK(au == doctest::Approx(f[r]).epsilon(1e-13).scale(1.0));
            }
            for (int c = 0; c < 4; ++c) {  // column c by central differences
                const Real h = 1e-6;
                Real up[4] = {u[0], u[1], u[2], u[3]}, um[4] = {u[0], u[1], u[2], u[3]};
                up[c] += h;
                um[c] -= h;
                const Cons Fp = flux::physicalFlux(gas.toPrimitive({up[0], up[1], up[2], up[3]}), S, gas);
                const Cons Fm = flux::physicalFlux(gas.toPrimitive({um[0], um[1], um[2], um[3]}), S, gas);
                const Real d[4] = {(Fp.rho - Fm.rho) / (2 * h), (Fp.rhou - Fm.rhou) / (2 * h), (Fp.rhov - Fm.rhov) / (2 * h),
                                   (Fp.rhoE - Fm.rhoE) / (2 * h)};
                for (int r = 0; r < 4; ++r) CHECK(A[r][c] == doctest::Approx(d[r]).epsilon(1e-7).scale(1.0));
            }
        }
    }
}

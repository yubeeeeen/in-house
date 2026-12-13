// Unit tests for the reconstruction module (src/reconstruction/muscl.*).
#include "reconstruction/muscl.hpp"

#include "doctest/doctest.h"

#include <algorithm>
#include <cmath>
#include <vector>

using namespace cfd2d;
using namespace cfd2d::reconstruction;

namespace {

const GasModel gas{1.4};

const std::vector<Limiter> allLimiters = {Limiter::None, Limiter::Minmod, Limiter::VanAlbada,
                                          Limiter::Venkatakrishnan};
const std::vector<Variables> allVariables = {Variables::Primitive, Variables::Characteristic};

void checkPrim(const Prim& a, const Prim& b, Real tol = 1e-12) {
    CHECK(std::fabs(a.rho - b.rho) <= tol);
    CHECK(std::fabs(a.u - b.u) <= tol);
    CHECK(std::fabs(a.v - b.v) <= tol);
    CHECK(std::fabs(a.p - b.p) <= tol);
}

// primitive state that varies linearly with the cell index k
Prim linearState(Real k) { return {1.0 + 0.02 * k, 0.3 - 0.01 * k, 0.1 + 0.005 * k, 0.7 + 0.03 * k}; }

} // namespace

// ---------------------------------------------------------------------------------------------
// scalar limiters
// ---------------------------------------------------------------------------------------------
TEST_CASE("every limiter returns the exact slope for linear data") {
    MusclOptions opt;
    for (Limiter lim : allLimiters) {
        opt.limiter = lim;
        for (Real d : {0.3, -1.7, 1e-4}) {
            CAPTURE(static_cast<int>(lim));
            CHECK(limitedSlope(d, d, 0.01, opt) == doctest::Approx(d).epsilon(1e-12));
        }
    }
}

TEST_CASE("limiters are symmetric in (dm, dp) and odd under sign change") {
    MusclOptions opt;
    const Real pairs[][2] = {{0.3, 0.9}, {1.0, 0.1}, {-0.4, -0.05}, {0.5, -0.2}};
    for (Limiter lim : allLimiters) {
        opt.limiter = lim;
        for (const auto& pr : pairs) {
            CAPTURE(static_cast<int>(lim));
            const Real s = limitedSlope(pr[0], pr[1], 0.01, opt);
            CHECK(limitedSlope(pr[1], pr[0], 0.01, opt) == doctest::Approx(s).epsilon(1e-14));
            CHECK(limitedSlope(-pr[0], -pr[1], 0.01, opt) == doctest::Approx(-s).epsilon(1e-14));
        }
    }
}

TEST_CASE("minmod and van Albada: zero slope at extrema, TVD bounds otherwise") {
    CHECK(minmodSlope(0.5, -0.2) == 0.0);
    CHECK(vanAlbadaSlope(0.5, -0.2, 1e-12) == 0.0);
    CHECK(minmodSlope(0.0, 0.3) == 0.0);
    CHECK(minmodSlope(0.2, 0.9) == doctest::Approx(0.2));
    for (Real r = 0.05; r < 20.0; r *= 1.3) {  // r = dp / dm with dm = 1
        CAPTURE(r);
        const Real va = vanAlbadaSlope(1.0, r, 0.0);
        CHECK(va >= 0.0);
        CHECK(va <= 2.0 * std::min(1.0, r) + 1e-14);   // TVD region: s <= 2 min(dm, dp)
        CHECK(va >= minmodSlope(1.0, r) - 1e-14);      // never more dissipative than minmod
    }
}

TEST_CASE("Venkatakrishnan never extrapolates beyond the neighbour range (eps = 0)") {
    // with eps = 0 the reconstructed face values stay inside [min, max] of the 3-cell stencil
    for (Real dm : {-1.0, -0.3, 0.0, 0.2, 1.0})
        for (Real dp : {-0.8, -0.1, 0.0, 0.4, 2.0}) {
            CAPTURE(dm);
            CAPTURE(dp);
            const Real s = venkatakrishnanSlope(dm, dp, 0.0);
            const Real lo = std::min({0.0, -dm, dp}), hi = std::max({0.0, -dm, dp});
            CHECK(0.5 * s <= hi + 1e-14);
            CHECK(0.5 * s >= lo - 1e-14);
            CHECK(-0.5 * s <= hi + 1e-14);
            CHECK(-0.5 * s >= lo - 1e-14);
        }
}

// ---------------------------------------------------------------------------------------------
// characteristic variables
// ---------------------------------------------------------------------------------------------
TEST_CASE("characteristic transform round trip") {
    const Prim ref{1.2, 0.3, -0.4, 0.9};
    const Vec4 dW{0.01, -0.02, 0.03, -0.04};
    for (Vec2 n : {Vec2{1, 0}, Vec2{0, 1}, Vec2{0.6, -0.8}}) {
        const Vec4 back = fromCharacteristic(ref, n, toCharacteristic(ref, n, dW, gas), gas);
        for (int k = 0; k < 4; ++k) CHECK(back[k] == doctest::Approx(dW[k]).epsilon(1e-13));
    }
}

TEST_CASE("characteristic amplitudes isolate single waves") {
    const Prim ref{1.0, 0.2, 0.1, 1.0 / 1.4};  // a = 1
    const Vec2 n{1.0, 0.0};
    // pure entropy wave: density jump only
    Vec4 c = toCharacteristic(ref, n, {0.1, 0.0, 0.0, 0.0}, gas);
    CHECK(c[0] == 0.0);
    CHECK(c[1] == doctest::Approx(0.1));
    CHECK(c[2] == 0.0);
    CHECK(c[3] == 0.0);
    // pure shear wave: tangential velocity jump only
    c = toCharacteristic(ref, n, {0.0, 0.0, 0.05, 0.0}, gas);
    CHECK(c[2] == doctest::Approx(0.05));
    CHECK(c[0] == 0.0);
    CHECK(c[3] == 0.0);
    // right-running acoustic wave: dp = rho a dq, drho = dp / a^2  ->  only c[3]
    c = toCharacteristic(ref, n, {0.01, 0.01, 0.0, 0.01}, gas);
    CHECK(std::fabs(c[0]) < 1e-15);
    CHECK(std::fabs(c[1]) < 1e-15);
    CHECK(c[3] == doctest::Approx(0.01));
}

// ---------------------------------------------------------------------------------------------
// face states
// ---------------------------------------------------------------------------------------------
TEST_CASE("uniform data: both face states equal the cell state") {
    const Prim W{1.1, 0.4, -0.2, 0.8};
    MusclOptions opt;
    for (Limiter lim : allLimiters)
        for (Variables var : allVariables) {
            opt.limiter = lim;
            opt.variables = var;
            const FaceStates f = musclFaceStates(W, W, W, W, {1, 0}, 0.01, gas, opt);
            checkPrim(f.left, W, 0.0);
            checkPrim(f.right, W, 0.0);
        }
}

TEST_CASE("linear data is reconstructed exactly (second-order consistency)") {
    // cells at k = -1, 0 | 1, 2  ->  exact face value at k = 0.5
    const Prim exact = linearState(0.5);
    MusclOptions opt;
    for (Limiter lim : allLimiters)
        for (Variables var : allVariables) {
            opt.limiter = lim;
            opt.variables = var;
            CAPTURE(static_cast<int>(lim));
            CAPTURE(static_cast<int>(var));
            // primitive slopes are exact; characteristic slopes are exact too because the
            // transform is frozen per cell and therefore linear in the differences
            const FaceStates f =
                musclFaceStates(linearState(-1), linearState(0), linearState(1), linearState(2), {1, 0}, 0.01, gas, opt);
            checkPrim(f.left, exact, 1e-12);
            checkPrim(f.right, exact, 1e-12);
        }
}

TEST_CASE("mirrored stencil gives mirrored face states") {
    // (LL, L, R, RR; n) and (RR, R, L, LL; -n) describe the same face from the other side
    const Prim LL{1.0, 0.1, 0.0, 0.7}, L{1.05, 0.2, 0.05, 0.75}, R{0.9, 0.35, -0.02, 0.6}, RR{0.95, 0.3, 0.0, 0.62};
    MusclOptions opt;
    for (Limiter lim : allLimiters)
        for (Variables var : allVariables) {
            opt.limiter = lim;
            opt.variables = var;
            const FaceStates f = musclFaceStates(LL, L, R, RR, {1, 0}, 0.01, gas, opt);
            const FaceStates g = musclFaceStates(RR, R, L, LL, {-1, 0}, 0.01, gas, opt);
            checkPrim(f.left, g.right, 1e-14);
            checkPrim(f.right, g.left, 1e-14);
        }
}

TEST_CASE("a step is not overshot by the TVD limiters") {
    // left plateau | right plateau: the face states must stay within the plateau values
    const Prim hi{1.0, 0.0, 0.0, 1.0}, lo{0.125, 0.0, 0.0, 0.1};
    MusclOptions opt;
    for (Limiter lim : {Limiter::Minmod, Limiter::VanAlbada})
        for (Variables var : allVariables) {
            opt.limiter = lim;
            opt.variables = var;
            const FaceStates f = musclFaceStates(hi, hi, lo, lo, {1, 0}, 0.01, gas, opt);
            checkPrim(f.left, hi, 1e-14);
            checkPrim(f.right, lo, 1e-14);
        }
}

TEST_CASE("positivity fallback to first order") {
    // cells A | B, C: unlimited slope at B = ((p_B - p_A) + (p_C - p_B)) / 2 = -0.475,
    // so the left state of face B|C would be 0.05 - 0.2375 < 0 -> falls back to B itself
    const Prim A{1.0, 0, 0, 1.0}, B{1.0, 0, 0, 0.05}, C{1.0, 0, 0, 0.05};
    MusclOptions opt;
    opt.limiter = Limiter::None;
    const FaceStates f = musclFaceStates(A, B, C, C, {1, 0}, 0.01, gas, opt);
    checkPrim(f.left, B, 0.0);
    CHECK(f.right.p > 0.0);
}

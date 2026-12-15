// Spalart-Allmaras model: constants and source term cross-checks (see spalart_allmaras.hpp).
#include <doctest/doctest.h>

#include <cmath>
#include <initializer_list>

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

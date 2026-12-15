#include "turbulence/spalart_allmaras.hpp"

#include <algorithm>
#include <cmath>

namespace cfd2d::turbulence {

using C = SAConstants;

Real fv1(Real chi) {
    const Real c3 = chi * chi * chi;
    return c3 / (c3 + C::cv1 * C::cv1 * C::cv1);
}

Real eddyViscosity(Real rho, Real nuTilde, Real nu) {
    if (nuTilde <= 0.0) return 0.0;
    return rho * nuTilde * fv1(nuTilde / nu);
}

Real source(Real nuTilde, Real nu, Real S, Real d, bool ft2) {
    const Real kd2 = C::kappa * C::kappa * d * d;
    const Real chi = nuTilde / nu;
    if (nuTilde < 0.0) {
        // SA-neg
        return C::cb1 * (1.0 - C::ct3) * S * nuTilde + C::cw1 * (nuTilde / d) * (nuTilde / d);
    }
    const Real f1 = fv1(chi);
    const Real f2 = 1.0 - chi / (1.0 + chi * f1);
    const Real Sbar = nuTilde * f2 / kd2;
    const Real St = Sbar >= -C::cv2 * S
                        ? S + Sbar
                        : S + S * (C::cv2 * C::cv2 * S + C::cv3 * Sbar) / ((C::cv3 - 2.0 * C::cv2) * S - Sbar);
    const Real r = St > 0.0 ? std::min(nuTilde / (St * kd2), 10.0) : 10.0;
    const Real g = r + C::cw2 * (std::pow(r, 6) - r);
    const Real cw36 = std::pow(C::cw3, 6);
    const Real fw = g * std::pow((1.0 + cw36) / (std::pow(g, 6) + cw36), 1.0 / 6.0);
    const Real t2 = ft2 ? C::ct3 * std::exp(-C::ct4 * chi * chi) : 0.0;
    const Real production = C::cb1 * (1.0 - t2) * St * nuTilde;
    const Real destruction = (C::cw1 * fw - C::cb1 / (C::kappa * C::kappa) * t2) * (nuTilde / d) * (nuTilde / d);
    return production - destruction;
}

Real diffusivity(Real nuTilde, Real nu) {
    if (nuTilde >= 0.0) return nu + nuTilde;
    const Real chi3 = std::pow(nuTilde / nu, 3);
    return nu + nuTilde * (C::cn1 + chi3) / (C::cn1 - chi3);
}

}  // namespace cfd2d::turbulence

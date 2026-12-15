// Spalart-Allmaras one-equation turbulence model (design doc stage 7).
//
// Standard SA as defined by Allmaras, Johnson & Spalart, "Modifications and clarifications for the
// implementation of the Spalart-Allmaras turbulence model", ICCFD7-1902 (2012), and the NASA
// Turbulence Modeling Resource (TMR). The TMR site was not reachable from this machine (TLS
// certificate mismatch), so constants and formulas were cross-checked against two independent
// implementations that cite it: SU2 (turb_sources.hpp, CSAVariables) and OpenFOAM (SpalartAllmaras.C).
//
//   D nu~/Dt = cb1 (1 - ft2) S~ nu~ - (cw1 fw - cb1/kappa^2 ft2) (nu~/d)^2
//              + 1/sigma [ div((nu + nu~) grad nu~) + cb2 |grad nu~|^2 ]
//   chi = nu~/nu,  fv1 = chi^3 / (chi^3 + cv1^3),  fv2 = 1 - chi / (1 + chi fv1)
//   S~ = S + Sbar if Sbar >= -cv2 S, else S + S (cv2^2 S + cv3 Sbar) / ((cv3 - 2 cv2) S - Sbar),
//        Sbar = nu~ fv2 / (kappa d)^2,  S = vorticity magnitude                    (TMR note 1(c))
//   r = min(nu~ / (S~ kappa^2 d^2), 10),  g = r + cw2 (r^6 - r),  fw = g ((1 + cw3^6) / (g^6 + cw3^6))^(1/6)
//   ft2 = ct3 exp(-ct4 chi^2)  (0 for SA-noft2)
//   mu_t = rho nu~ fv1  (nu~ >= 0; 0 otherwise)
//
// Negative nu~ (SA-neg, same reference, eq. 12-13):
//   production cb1 (1 - ct3) S nu~,  destruction -cw1 (nu~/d)^2,
//   diffusion coefficient nu + nu~ fn,  fn = (cn1 + chi^3) / (cn1 - chi^3)
#pragma once

#include "core/types.hpp"

namespace cfd2d::turbulence {

struct SAConstants {
    static constexpr Real cb1 = 0.1355;
    static constexpr Real sigma = 2.0 / 3.0;
    static constexpr Real cb2 = 0.622;
    static constexpr Real kappa = 0.41;
    static constexpr Real cw2 = 0.3;
    static constexpr Real cw3 = 2.0;
    static constexpr Real cv1 = 7.1;
    static constexpr Real ct3 = 1.2;
    static constexpr Real ct4 = 0.5;
    static constexpr Real cv2 = 0.7;
    static constexpr Real cv3 = 0.9;
    static constexpr Real cn1 = 16.0;
    static constexpr Real cw1 = cb1 / (kappa * kappa) + (1.0 + cb2) / sigma;
};

Real fv1(Real chi);

// Eddy viscosity mu_t = rho nu~ fv1 (0 for nu~ <= 0). nu = laminar kinematic viscosity.
Real eddyViscosity(Real rho, Real nuTilde, Real nu);

// Production minus destruction per unit volume of the nu~ equation (kinematic: units nu / time),
// without the cb2 |grad nu~|^2 term. S = vorticity magnitude, d = wall distance.
Real source(Real nuTilde, Real nu, Real S, Real d, bool ft2);

// Diffusion coefficient (nu + nu~, or nu + nu~ fn for nu~ < 0), to be divided by sigma.
Real diffusivity(Real nuTilde, Real nu);

}  // namespace cfd2d::turbulence

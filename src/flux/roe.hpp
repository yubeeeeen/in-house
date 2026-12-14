// Inviscid face flux: first-order Roe scheme with Harten's entropy fix
// (design doc §2.1 `flux`).
//
// First order means the face states are the two adjacent cell states as they are;
// higher-order reconstruction belongs to the `reconstruction` module, not here.
//
// Conventions
//   n : unit normal of the face, pointing from the left (L) to the right (R) state
//   S : face area vector, S = n * dS (dS = face length in 2D)
//   q = u nx + v ny   normal velocity,   w = -u ny + v nx   tangential velocity
//   Every flux returned here is the flux THROUGH the face, F . n or F . S.
#pragma once

#include "core/types.hpp"
#include "gas/ideal_gas.hpp"

#include <array>

namespace cfd2d::flux {

// Physical (exact) Euler flux F(W) . S. S does not need to be a unit vector:
// the flux is linear in S, so passing S = n dS gives the flux through the whole face.
Cons physicalFlux(const Prim& W, Vec2 S, const GasModel& gas);

// Jacobian dF/dU of the physical flux F(U) . S (conservative variables rho, rho u, rho v, rho E).
// With theta = u Sx + v Sy, phi^2 = (gamma - 1)(u^2 + v^2) / 2 and H the total enthalpy (Blazek,
// Computational Fluid Dynamics, Appendix A.9; Hirsch, Vol. 2, Sec. 16.1):
//   [ 0                    Sx                         Sy                         0              ]
//   [ Sx phi^2 - u theta   theta - (gamma-2) u Sx     u Sy - (gamma-1) v Sx      (gamma-1) Sx   ]
//   [ Sy phi^2 - v theta   v Sx - (gamma-1) u Sy      theta - (gamma-2) v Sy     (gamma-1) Sy   ]
//   [ theta (phi^2 - H)    H Sx - (gamma-1) u theta   H Sy - (gamma-1) v theta   gamma theta    ]
// F is homogeneous of degree one in U, so A U = F (checked in the unit tests with finite differences).
std::array<std::array<Real, 4>, 4> fluxJacobian(const Prim& W, Vec2 S, const GasModel& gas);

// Roe-averaged state between L and R (weights sqrt(rho)).
struct RoeAverage {
    Real rho = 0.0;  // sqrt(rhoL rhoR)
    Real u = 0.0;
    Real v = 0.0;
    Real H = 0.0;    // total enthalpy
    Real a = 0.0;    // speed of sound from H: a^2 = (gamma - 1)(H - (u^2 + v^2)/2)
};
RoeAverage roeAverage(const Prim& L, const Prim& R, const GasModel& gas);

// Harten's entropy fix. Returns a replacement for |lambda|:
//   |lambda|                          if |lambda| >= delta
//   (lambda^2 + delta^2) / (2 delta)  otherwise
// It is never smaller than |lambda|, equals delta/2 at lambda = 0 and is continuous at |lambda| = delta.
// delta <= 0 switches the fix off.
Real hartenEntropyFix(Real lambda, Real delta);

// Decomposition of the jump U_R - U_L into the four characteristic waves of the
// Roe matrix along the unit normal n:
//   k = 0 : acoustic,  lambda = q - a
//   k = 1 : entropy,   lambda = q
//   k = 2 : shear,     lambda = q
//   k = 3 : acoustic,  lambda = q + a
// Roe's property: sum_k alpha_k r_k = U_R - U_L and sum_k lambda_k alpha_k r_k = (F_R - F_L) . n
struct WaveDecomposition {
    std::array<Real, 4> lambda{};  // eigenvalues (signed)
    std::array<Real, 4> alpha{};   // wave strengths
    std::array<Cons, 4> r{};       // right eigenvectors (conservative variables)
};
WaveDecomposition roeWaves(const Prim& L, const Prim& R, Vec2 n, const GasModel& gas);

struct RoeOptions {
    // Harten threshold delta = entropyFixFactor * (|q_roe| + a_roe), applied to the two
    // acoustic waves only (k = 0, 3), the ones that can be sonic. 0 switches the fix off.
    Real entropyFixFactor = 0.1;
    // Rieper's low-Mach fix (LMRoe, J. Comput. Phys. 230, 2011): the normal-velocity jump in the
    // acoustic waves is scaled by z = min(1, max(M_L, M_R)). Without it the dissipation of the
    // velocity jump makes pressure fluctuations O(M) instead of O(M^2), and the error of a
    // steady low-Mach solution grows like 1/M on a fixed grid.
    bool lowMachFix = false;
};

// Roe numerical flux through a face with area vector S:
//   F = [ (F_L + F_R) . n  -  sum_k |lambda_k|* alpha_k r_k ] / 2 * |S|
// where |lambda_k|* is |lambda_k| with the entropy fix applied to the acoustic waves.
Cons roeFlux(const Prim& L, const Prim& R, Vec2 S, const GasModel& gas, const RoeOptions& options = {});

} // namespace cfd2d::flux

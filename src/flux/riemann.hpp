// Further inviscid face fluxes beside Roe (design doc §2.1 `flux`, stage 3): HLLC and AUSM+-up.
// Same conventions as roe.hpp: S = n dS, n from the left (L) to the right (R) state, the result is
// the flux through the face, F . S.
#pragma once

#include "core/types.hpp"
#include "gas/ideal_gas.hpp"

namespace cfd2d::flux {

// HLLC (Toro, Spruce & Speares 1994; Toro, Riemann Solvers and Numerical Methods for Fluid Dynamics,
// 3rd ed. 2009, Sec. 10.4). Wave speeds of Batten, Clarke, Lambert & Causon (SIAM J. Sci. Comput. 18,
// 1997) from the Roe average: S_L = min(q_L - a_L, q~ - a~), S_R = max(q_R + a_R, q~ + a~). Contact speed
//   S* = [p_R - p_L + rho_L q_L (S_L - q_L) - rho_R q_R (S_R - q_R)] / [rho_L (S_L - q_L) - rho_R (S_R - q_R)]
// and star states U*_K = rho_K (S_K - q_K) / (S_K - S*) (1, u_K + (S* - q_K) n, E_K + (S* - q_K)(S* + p_K /
// (rho_K (S_K - q_K)))), E = total energy per unit mass. Resolves stationary contacts and shear layers exactly.
Cons hllcFlux(const Prim& L, const Prim& R, Vec2 S, const GasModel& gas);

// AUSM+-up (Liou, J. Comput. Phys. 214, 2006, 137-170), all speeds:
//   m_1/2 = a_1/2 M_1/2 rho_(L or R),  F = m_1/2 (1, u, v, H)_(L or R) + p_1/2 (0, n, 0)
//   M_1/2 = M+_(4)(M_L) + M-_(4)(M_R) + M_p,  M_p = -(Kp / fa) max(1 - sigma Mbar^2, 0) (p_R - p_L) / (rho_1/2 a_1/2^2)
//   p_1/2 = P+_(5)(M_L) p_L + P-_(5)(M_R) p_R - Ku P+_(5)(M_L) P-_(5)(M_R) (rho_L + rho_R) fa a_1/2 (q_R - q_L)
// with Mbar^2 = (q_L^2 + q_R^2) / (2 a_1/2^2), M_o^2 = min(1, max(Mbar^2, M_inf^2)), fa = M_o (2 - M_o),
// alpha = 3/16 (-4 + 5 fa^2), beta = 1/8, Kp = 0.25, Ku = 0.75, sigma = 1, rho_1/2 = (rho_L + rho_R) / 2,
// a_1/2 = min(a~_L, a~_R), a~_L = a*^2 / max(a*, q_L), a~_R = a*^2 / max(a*, -q_R), a*^2 = 2 (gamma-1)/(gamma+1) H.
struct AusmOptions {
    Real machInf = 0.0;  // free-stream Mach number, cut-off of the low-Mach scaling (<= 0: no scaling, fa = 1)
};
Cons ausmUpFlux(const Prim& L, const Prim& R, Vec2 S, const GasModel& gas, const AusmOptions& options = {});

}  // namespace cfd2d::flux

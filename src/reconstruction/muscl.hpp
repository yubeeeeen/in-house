// MUSCL reconstruction of face states along a grid line (design doc §2.1 `reconstruction`).
//
// The structured solver stores, for every face, the four cells of its stencil along the
// grid line:      LL   L | R   RR        (n points from L to R)
// and calls musclFaceStates(LL, L, R, RR, ...) to get the left and right face states that
// the flux function needs. Nothing here depends on how the mesh is stored.
//
// Each cell gets one limited slope s (a difference per cell, not per unit length):
//     W_face,left  = W_L + s_L / 2          W_face,right = W_R - s_R / 2
// with s computed from the backward and forward differences
//     dm = W_i - W_{i-1},   dp = W_{i+1} - W_i
// For smooth data and no limiting this is the kappa = 0 (Fromm) scheme: second order.
//
// The slope can be limited in primitive variables (rho, u, v, p) or in characteristic
// variables of the Euler equations along n, frozen at the cell's own state.
#pragma once

#include "core/types.hpp"
#include "gas/ideal_gas.hpp"

#include <array>

namespace cfd2d::reconstruction {

using Vec4 = std::array<Real, 4>;

enum class Limiter {
    None,             // unlimited central slope (dm + dp)/2 -- for accuracy tests only
    Minmod,           // most dissipative TVD limiter
    VanAlbada,        // smooth TVD limiter
    Venkatakrishnan,  // smooth, not strictly TVD; threshold eps^2 = (K h)^3
};

enum class Variables {
    Primitive,       // limit (rho, u, v, p)
    Characteristic,  // limit wave amplitudes along n
};

struct MusclOptions {
    Limiter limiter = Limiter::VanAlbada;
    Variables variables = Variables::Primitive;
    Real venkatK = 5.0;          // Venkatakrishnan constant K
    Real vanAlbadaEps2 = 1e-12;  // keeps van Albada finite when both differences vanish
};

// ---- scalar slope limiters: (backward difference, forward difference) -> limited slope -----
Real unlimitedSlope(Real dm, Real dp);
Real minmodSlope(Real dm, Real dp);
Real vanAlbadaSlope(Real dm, Real dp, Real eps2);
Real venkatakrishnanSlope(Real dm, Real dp, Real eps2);

// Dispatch on options.limiter. h = cell size along the line (used only by Venkatakrishnan).
Real limitedSlope(Real dm, Real dp, Real h, const MusclOptions& options);

// ---- characteristic variables along a unit normal n, linearized about `ref` ------------------
// dC = (dp - rho a dq) / (2a^2),  drho - dp / a^2,  dw,  (dp + rho a dq) / (2a^2)
// with dq = n . du (normal) and dw = t . du (tangential, t = (-ny, nx)).
Vec4 toCharacteristic(const Prim& ref, Vec2 n, const Vec4& dW, const GasModel& gas);
Vec4 fromCharacteristic(const Prim& ref, Vec2 n, const Vec4& dC, const GasModel& gas);

// Limited slope (as a primitive-variable difference) of cell W with neighbours Wm (behind)
// and Wp (ahead) along n.
Vec4 cellSlope(const Prim& Wm, const Prim& W, const Prim& Wp, Vec2 n, Real h, const GasModel& gas,
               const MusclOptions& options);

struct FaceStates {
    Prim left;
    Prim right;
};

// Face states from slopes that were already computed with cellSlope (sL for cell L, sR for
// cell R, both along n). Lets a solver compute each cell's slope once instead of once per face.
// If a reconstructed density or pressure is not positive, that side falls back to its cell value.
FaceStates faceStatesFromSlopes(const Prim& L, const Vec4& sL, const Prim& R, const Vec4& sR);

// Face states for the face between L and R (computes both slopes, then faceStatesFromSlopes).
FaceStates musclFaceStates(const Prim& LL, const Prim& L, const Prim& R, const Prim& RR, Vec2 n, Real h,
                           const GasModel& gas, const MusclOptions& options);

} // namespace cfd2d::reconstruction

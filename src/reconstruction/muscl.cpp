#include "reconstruction/muscl.hpp"

#include <algorithm>
#include <cmath>

namespace cfd2d::reconstruction {

namespace {

Vec4 toVec(const Prim& W) { return {W.rho, W.u, W.v, W.p}; }
Prim toPrim(const Vec4& a) { return {a[0], a[1], a[2], a[3]}; }

Vec4 difference(const Prim& a, const Prim& b) {  // a - b
    return {a.rho - b.rho, a.u - b.u, a.v - b.v, a.p - b.p};
}

// Venkatakrishnan's smooth min: limiter value for one face given the allowed increment D
// (max or min neighbour difference) and the extrapolated increment d2 to that face.
Real venkatFace(Real D, Real d2, Real eps2) {
    if (d2 == 0.0) return 1.0;
    return ((D * D + eps2) + 2.0 * d2 * D) / (D * D + 2.0 * d2 * d2 + D * d2 + eps2);
}

} // namespace

// ---------------------------------------------------------------------------------------------
// scalar limiters
// ---------------------------------------------------------------------------------------------
Real unlimitedSlope(Real dm, Real dp) { return 0.5 * (dm + dp); }

Real minmodSlope(Real dm, Real dp) {
    if (dm * dp <= 0.0) return 0.0;  // extremum or flat: no slope
    return (dm > 0.0 ? 1.0 : -1.0) * std::min(std::fabs(dm), std::fabs(dp));
}

Real vanAlbadaSlope(Real dm, Real dp, Real eps2) {
    if (dm * dp <= 0.0) return 0.0;  // TVD variant: zero slope at extrema
    return (dm * (dp * dp + eps2) + dp * (dm * dm + eps2)) / (dm * dm + dp * dp + 2.0 * eps2);
}

Real venkatakrishnanSlope(Real dm, Real dp, Real eps2) {
    // unlimited central slope, scaled by the Venkatakrishnan factor phi in [0, 1]
    const Real g = 0.5 * (dm + dp);
    const Real dMax = std::max({0.0, -dm, dp});  // neighbour values relative to this cell:
    const Real dMin = std::min({0.0, -dm, dp});  //   W_{i-1} - W_i = -dm,  W_{i+1} - W_i = dp
    const Real toRight = 0.5 * g;                // increment to the right face
    const Real toLeft = -0.5 * g;                // increment to the left face
    const Real phiRight = venkatFace(toRight > 0 ? dMax : dMin, toRight, eps2);
    const Real phiLeft = venkatFace(toLeft > 0 ? dMax : dMin, toLeft, eps2);
    const Real phi = std::clamp(std::min(phiRight, phiLeft), 0.0, 1.0);
    return phi * g;
}

Real limitedSlope(Real dm, Real dp, Real h, const MusclOptions& options) {
    switch (options.limiter) {
    case Limiter::None: return unlimitedSlope(dm, dp);
    case Limiter::Minmod: return minmodSlope(dm, dp);
    case Limiter::VanAlbada: return vanAlbadaSlope(dm, dp, options.vanAlbadaEps2);
    case Limiter::Venkatakrishnan: {
        const Real kh = options.venkatK * h;
        return venkatakrishnanSlope(dm, dp, kh * kh * kh);
    }
    }
    return 0.0;
}

// ---------------------------------------------------------------------------------------------
// characteristic variables
// ---------------------------------------------------------------------------------------------
Vec4 toCharacteristic(const Prim& ref, Vec2 n, const Vec4& dW, const GasModel& gas) {
    const Real a = gas.soundSpeed(ref);
    const Real rho = ref.rho;
    const Real dRho = dW[0], dU = dW[1], dV = dW[2], dP = dW[3];
    const Real dQ = n.x * dU + n.y * dV;   // normal velocity difference
    const Real dWt = -n.y * dU + n.x * dV; // tangential velocity difference
    return {
        (dP - rho * a * dQ) / (2.0 * a * a),  // acoustic, q - a
        dRho - dP / (a * a),                  // entropy, q
        dWt,                                  // shear, q
        (dP + rho * a * dQ) / (2.0 * a * a),  // acoustic, q + a
    };
}

Vec4 fromCharacteristic(const Prim& ref, Vec2 n, const Vec4& dC, const GasModel& gas) {
    const Real a = gas.soundSpeed(ref);
    const Real rho = ref.rho;
    const Real dRho = dC[0] + dC[1] + dC[3];
    const Real dQ = (dC[3] - dC[0]) * a / rho;
    const Real dWt = dC[2];
    const Real dP = a * a * (dC[0] + dC[3]);
    return {dRho, n.x * dQ - n.y * dWt, n.y * dQ + n.x * dWt, dP};
}

// ---------------------------------------------------------------------------------------------
// slopes and face states
// ---------------------------------------------------------------------------------------------
Vec4 cellSlope(const Prim& Wm, const Prim& W, const Prim& Wp, Vec2 n, Real h, const GasModel& gas,
               const MusclOptions& options) {
    Vec4 dm = difference(W, Wm);
    Vec4 dp = difference(Wp, W);
    const bool characteristic = options.variables == Variables::Characteristic;
    if (characteristic) {
        dm = toCharacteristic(W, n, dm, gas);
        dp = toCharacteristic(W, n, dp, gas);
    }
    Vec4 s{};
    for (int k = 0; k < 4; ++k) s[k] = limitedSlope(dm[k], dp[k], h, options);
    return characteristic ? fromCharacteristic(W, n, s, gas) : s;
}

FaceStates musclFaceStates(const Prim& LL, const Prim& L, const Prim& R, const Prim& RR, Vec2 n, Real h,
                           const GasModel& gas, const MusclOptions& options) {
    const Vec4 sL = cellSlope(LL, L, R, n, h, gas, options);
    const Vec4 sR = cellSlope(L, R, RR, n, h, gas, options);
    return faceStatesFromSlopes(L, sL, R, sR);
}

FaceStates faceStatesFromSlopes(const Prim& L, const Vec4& sL, const Prim& R, const Vec4& sR) {
    Vec4 left = toVec(L), right = toVec(R);
    for (int k = 0; k < 4; ++k) {
        left[k] += 0.5 * sL[k];
        right[k] -= 0.5 * sR[k];
    }

    FaceStates out{toPrim(left), toPrim(right)};
    if (out.left.rho <= 0.0 || out.left.p <= 0.0) out.left = L;     // positivity fallback
    if (out.right.rho <= 0.0 || out.right.p <= 0.0) out.right = R;
    return out;
}

} // namespace cfd2d::reconstruction

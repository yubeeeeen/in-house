#include "flux/roe.hpp"

#include <cassert>
#include <cmath>

namespace cfd2d::flux {

Cons physicalFlux(const Prim& W, Vec2 S, const GasModel& gas) {
    const Real qS = W.u * S.x + W.v * S.y;  // volume flux through S
    const Real H = gas.totalEnthalpy(W);
    return {
        W.rho * qS,
        W.rho * W.u * qS + W.p * S.x,
        W.rho * W.v * qS + W.p * S.y,
        W.rho * H * qS,
    };
}

std::array<std::array<Real, 4>, 4> fluxJacobian(const Prim& W, Vec2 S, const GasModel& gas) {
    const Real g = gas.gamma;
    const Real u = W.u, v = W.v;
    const Real th = u * S.x + v * S.y;
    const Real phi2 = 0.5 * (g - 1.0) * (u * u + v * v);
    const Real H = gas.totalEnthalpy(W);
    return {{
        {0.0, S.x, S.y, 0.0},
        {S.x * phi2 - u * th, th - (g - 2.0) * u * S.x, u * S.y - (g - 1.0) * v * S.x, (g - 1.0) * S.x},
        {S.y * phi2 - v * th, v * S.x - (g - 1.0) * u * S.y, th - (g - 2.0) * v * S.y, (g - 1.0) * S.y},
        {th * (phi2 - H), H * S.x - (g - 1.0) * u * th, H * S.y - (g - 1.0) * v * th, g * th},
    }};
}

RoeAverage roeAverage(const Prim& L, const Prim& R, const GasModel& gas) {
    assert(L.rho > 0 && R.rho > 0);
    const Real sL = std::sqrt(L.rho);
    const Real sR = std::sqrt(R.rho);
    const Real wL = sL / (sL + sR);  // weight of the left state
    const Real wR = sR / (sL + sR);  // weight of the right state

    RoeAverage avg;
    avg.rho = sL * sR;
    avg.u = wL * L.u + wR * R.u;
    avg.v = wL * L.v + wR * R.v;
    avg.H = wL * gas.totalEnthalpy(L) + wR * gas.totalEnthalpy(R);

    const Real a2 = (gas.gamma - 1.0) * (avg.H - 0.5 * (avg.u * avg.u + avg.v * avg.v));
    assert(a2 > 0);
    avg.a = std::sqrt(a2);
    return avg;
}

Real hartenEntropyFix(Real lambda, Real delta) {
    const Real absLambda = std::fabs(lambda);
    if (delta <= 0.0 || absLambda >= delta) return absLambda;
    return (lambda * lambda + delta * delta) / (2.0 * delta);
}

namespace {

// Wave decomposition for a Roe average that the caller has already computed
// (roeFlux needs the average twice: for the waves and for the entropy-fix threshold).
// dQscale multiplies the normal-velocity jump in the acoustic waves (1 = Roe; < 1 low-Mach fix).
WaveDecomposition wavesFromAverage(const Prim& L, const Prim& R, Vec2 n, const RoeAverage& m, Real dQscale = 1.0) {
    const Real a = m.a;
    const Real q = m.u * n.x + m.v * n.y;    // normal velocity
    const Real w = -m.u * n.y + m.v * n.x;   // tangential velocity
    const Real ke = 0.5 * (m.u * m.u + m.v * m.v);

    // jumps of the primitive quantities
    const Real dRho = R.rho - L.rho;
    const Real dP = R.p - L.p;
    const Real dQ = (R.u - L.u) * n.x + (R.v - L.v) * n.y;
    const Real dW = -(R.u - L.u) * n.y + (R.v - L.v) * n.x;

    WaveDecomposition wd;
    wd.lambda = {q - a, q, q, q + a};

    wd.alpha = {
        (dP - m.rho * a * dQscale * dQ) / (2.0 * a * a),
        dRho - dP / (a * a),
        m.rho * dW,
        (dP + m.rho * a * dQscale * dQ) / (2.0 * a * a),
    };

    wd.r = {
        Cons{1.0, m.u - a * n.x, m.v - a * n.y, m.H - q * a},
        Cons{1.0, m.u, m.v, ke},
        Cons{0.0, -n.y, n.x, w},
        Cons{1.0, m.u + a * n.x, m.v + a * n.y, m.H + q * a},
    };
    return wd;
}

} // namespace

WaveDecomposition roeWaves(const Prim& L, const Prim& R, Vec2 n, const GasModel& gas) {
    return wavesFromAverage(L, R, n, roeAverage(L, R, gas));
}

Cons roeFlux(const Prim& L, const Prim& R, Vec2 S, const GasModel& gas, const RoeOptions& options) {
    const Real dS = norm(S);
    if (dS == 0.0) return Cons{};
    const Vec2 n = (1.0 / dS) * S;

    // central part
    const Cons FL = physicalFlux(L, n, gas);
    const Cons FR = physicalFlux(R, n, gas);

    // upwind dissipation: sum over waves of |lambda| alpha r
    const RoeAverage m = roeAverage(L, R, gas);  // computed once, used by waves and entropy fix
    Real z = 1.0;
    if (options.lowMachFix) {
        const Real ML = std::sqrt((L.u * L.u + L.v * L.v) / (gas.gamma * L.p / L.rho));
        const Real MR = std::sqrt((R.u * R.u + R.v * R.v) / (gas.gamma * R.p / R.rho));
        z = std::fmin(1.0, std::fmax(ML, MR));
    }
    const WaveDecomposition wd = wavesFromAverage(L, R, n, m, z);
    const Real delta = options.entropyFixFactor * (std::fabs(m.u * n.x + m.v * n.y) + m.a);

    Cons dissipation{};
    for (int k = 0; k < 4; ++k) {
        const bool acoustic = (k == 0 || k == 3);
        const Real absLambda = acoustic ? hartenEntropyFix(wd.lambda[k], delta) : std::fabs(wd.lambda[k]);
        dissipation = dissipation + (absLambda * wd.alpha[k]) * wd.r[k];
    }

    const Cons Fn = 0.5 * (FL + FR - dissipation);
    return dS * Fn;
}

} // namespace cfd2d::flux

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

WaveDecomposition roeWaves(const Prim& L, const Prim& R, Vec2 n, const GasModel& gas) {
    const RoeAverage m = roeAverage(L, R, gas);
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
        (dP - m.rho * a * dQ) / (2.0 * a * a),
        dRho - dP / (a * a),
        m.rho * dW,
        (dP + m.rho * a * dQ) / (2.0 * a * a),
    };

    wd.r = {
        Cons{1.0, m.u - a * n.x, m.v - a * n.y, m.H - q * a},
        Cons{1.0, m.u, m.v, ke},
        Cons{0.0, -n.y, n.x, w},
        Cons{1.0, m.u + a * n.x, m.v + a * n.y, m.H + q * a},
    };
    return wd;
}

Cons roeFlux(const Prim& L, const Prim& R, Vec2 S, const GasModel& gas, const RoeOptions& options) {
    const Real dS = norm(S);
    if (dS == 0.0) return Cons{};
    const Vec2 n = (1.0 / dS) * S;

    // central part
    const Cons FL = physicalFlux(L, n, gas);
    const Cons FR = physicalFlux(R, n, gas);

    // upwind dissipation: sum over waves of |lambda| alpha r
    const WaveDecomposition wd = roeWaves(L, R, n, gas);
    const RoeAverage m = roeAverage(L, R, gas);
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

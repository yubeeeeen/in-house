#include "flux/riemann.hpp"

#include "flux/roe.hpp"

#include <algorithm>
#include <cmath>

namespace cfd2d::flux {

Cons hllcFlux(const Prim& L, const Prim& R, Vec2 S, const GasModel& gas) {
    const Real dS = norm(S);
    const Vec2 n = (1.0 / dS) * S;
    const Real qL = L.u * n.x + L.v * n.y, qR = R.u * n.x + R.v * n.y;
    const Real aL = gas.soundSpeed(L), aR = gas.soundSpeed(R);
    const RoeAverage ra = roeAverage(L, R, gas);
    const Real qt = ra.u * n.x + ra.v * n.y;
    const Real SL = std::min(qL - aL, qt - ra.a), SR = std::max(qR + aR, qt + ra.a);
    if (SL >= 0.0) return physicalFlux(L, S, gas);
    if (SR <= 0.0) return physicalFlux(R, S, gas);
    const Real mL = L.rho * (SL - qL), mR = R.rho * (SR - qR);
    const Real Sstar = (R.p - L.p + mL * qL - mR * qR) / (mL - mR);
    auto star = [&](const Prim& W, Real q, Real SK, Real m) {
        // U*_K - U_K, added to the flux of the K side: F* = F_K + S_K (U*_K - U_K)
        const Real f = m / (SK - Sstar);  // rho*_K
        const Real E = gas.totalEnergy(W);
        const Cons Us{f, f * (W.u + (Sstar - q) * n.x), f * (W.v + (Sstar - q) * n.y),
                      f * (E + (Sstar - q) * (Sstar + W.p / m))};
        return Us - gas.toConservative(W);
    };
    if (Sstar >= 0.0) return physicalFlux(L, S, gas) + (SL * dS) * star(L, qL, SL, mL);
    return physicalFlux(R, S, gas) + (SR * dS) * star(R, qR, SR, mR);
}

namespace {
Real m1p(Real M) { return 0.5 * (M + std::fabs(M)); }
Real m1m(Real M) { return 0.5 * (M - std::fabs(M)); }
Real m2p(Real M) { return 0.25 * (M + 1.0) * (M + 1.0); }
Real m2m(Real M) { return -0.25 * (M - 1.0) * (M - 1.0); }
constexpr Real kBeta = 1.0 / 8.0, kKp = 0.25, kKu = 0.75, kSigma = 1.0;
}  // namespace

Cons ausmUpFlux(const Prim& L, const Prim& R, Vec2 S, const GasModel& gas, const AusmOptions& options) {
    const Real dS = norm(S);
    const Vec2 n = (1.0 / dS) * S;
    const Real g = gas.gamma;
    const Real qL = L.u * n.x + L.v * n.y, qR = R.u * n.x + R.v * n.y;
    const Real HL = gas.totalEnthalpy(L), HR = gas.totalEnthalpy(R);
    // interface speed of sound (Liou 2006, eq. 28-30): critical speed from the total enthalpy of each side
    const Real asL = std::sqrt(2.0 * (g - 1.0) / (g + 1.0) * HL), asR = std::sqrt(2.0 * (g - 1.0) / (g + 1.0) * HR);
    const Real atL = asL * asL / std::max(asL, qL), atR = asR * asR / std::max(asR, -qR);
    const Real a = std::min(atL, atR);
    const Real ML = qL / a, MR = qR / a;
    const Real Mbar2 = (qL * qL + qR * qR) / (2.0 * a * a);
    // low-Mach scaling needs the cut-off M_inf > 0 (fa -> 0 with Mbar otherwise); without it fa = 1
    Real fa = 1.0;
    if (options.machInf > 0.0) {
        const Real Mo = std::sqrt(std::min(1.0, std::max(Mbar2, options.machInf * options.machInf)));
        fa = Mo * (2.0 - Mo);
    }
    const Real alpha = 3.0 / 16.0 * (-4.0 + 5.0 * fa * fa);
    const Real rhoHalf = 0.5 * (L.rho + R.rho);
    // fourth-degree Mach and fifth-degree pressure polynomials
    const Real M4p = std::fabs(ML) >= 1.0 ? m1p(ML) : m2p(ML) * (1.0 - 16.0 * kBeta * m2m(ML));
    const Real M4m = std::fabs(MR) >= 1.0 ? m1m(MR) : m2m(MR) * (1.0 + 16.0 * kBeta * m2p(MR));
    const Real P5p = std::fabs(ML) >= 1.0 ? m1p(ML) / ML : m2p(ML) * ((2.0 - ML) - 16.0 * alpha * ML * m2m(ML));
    const Real P5m = std::fabs(MR) >= 1.0 ? m1m(MR) / MR : m2m(MR) * ((-2.0 - MR) + 16.0 * alpha * MR * m2p(MR));
    const Real Mp = -kKp / fa * std::max(1.0 - kSigma * Mbar2, 0.0) * (R.p - L.p) / (rhoHalf * a * a);
    const Real Mhalf = M4p + M4m + Mp;
    const Real pu = -kKu * P5p * P5m * (L.rho + R.rho) * fa * a * (qR - qL);
    const Real pHalf = P5p * L.p + P5m * R.p + pu;
    const Real mdot = a * Mhalf * (Mhalf > 0.0 ? L.rho : R.rho);
    const Prim& U = Mhalf > 0.0 ? L : R;
    const Real H = Mhalf > 0.0 ? HL : HR;
    return dS * Cons{mdot, mdot * U.u + pHalf * n.x, mdot * U.v + pHalf * n.y, mdot * H};
}

}  // namespace cfd2d::flux

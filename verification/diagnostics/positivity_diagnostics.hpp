// Diagnostics for negative pressure / density blow-ups (Roe + MUSCL).
//
// Not part of the solver. Each function answers one question about a suspect face or cell,
// so a failing run can be narrowed down before anything in the scheme is changed:
//
//   D1 describeFailure        where and in what flow does the first negative state appear?
//   D3 roeIntermediateStates  does Roe's linearized Riemann solution itself go negative?
//   D4 rusanovFlux            does a positively conservative flux survive the same run?
//   D6 oddEvenIndicator       is there a carbuncle-type odd-even pattern along a shock?
//   D8 transonicExpansion     is an acoustic wave a transonic rarefaction (expansion shock risk)?
//
// (D2 = rerun first order, D5 = halve the CFL, D7 = wall mass flux: no code needed, see
//  verification/diagnostics/README.md.)
#pragma once

#include "flux/roe.hpp"
#include "gas/ideal_gas.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <string>

namespace cfd2d::diagnostics {

// ---------------------------------------------------------------------------------------------
// D1: describe the first cell that went non-physical
// ---------------------------------------------------------------------------------------------
struct CellSnapshot {
    Real x = 0, y = 0;
    Prim W;                   // state after the update that failed
    Prim before;              // state before that update
    std::array<Prim, 4> nb;   // neighbours: west, east, south, north (structured grid)
};

// Classify the local flow from the neighbour states:
//   div(u) > 0 strongly  -> expansion (corner fans: Roe positivity, D3)
//   div(u) < 0 strongly  -> compression / shock (limiter overshoot, carbuncle, D6)
inline std::string describeFailure(const CellSnapshot& c, Real h, const GasModel& gas) {
    const Real dudx = (c.nb[1].u - c.nb[0].u) / (2 * h);
    const Real dvdy = (c.nb[3].v - c.nb[2].v) / (2 * h);
    const Real div = dudx + dvdy;
    Real pmin = c.nb[0].p, pmax = c.nb[0].p;
    for (const auto& n : c.nb) { pmin = std::min(pmin, n.p); pmax = std::max(pmax, n.p); }
    const Real a = gas.soundSpeed(c.before);
    const Real mach = std::hypot(c.before.u, c.before.v) / a;
    char buf[512];
    std::snprintf(buf, sizeof buf,
                  "first non-physical cell at (%.4f, %.4f): rho %.3e -> %.3e, p %.3e -> %.3e\n"
                  "  Mach before %.2f, div(u)*h/a = %+.3f (%s), neighbour p ratio max/min = %.2f",
                  c.x, c.y, c.before.rho, c.W.rho, c.before.p, c.W.p, mach, div * h / a,
                  div * h / a > 0.05 ? "expansion" : (div * h / a < -0.05 ? "compression" : "neither"),
                  pmax / pmin);
    return buf;
}

// ---------------------------------------------------------------------------------------------
// D3: Roe's linearized Riemann solution -- intermediate states between the waves
// ---------------------------------------------------------------------------------------------
// States U_L, U_L + a0 r0, U_L + a0 r0 + (a1 r1 + a2 r2), U_R (the two linear waves move
// together). Einfeldt et al. (1991) showed that for strong expansions these states can have
// negative density or pressure: then no time step makes the Roe update positive.
inline std::array<Cons, 4> roeIntermediateStates(const Prim& L, const Prim& R, Vec2 n, const GasModel& gas) {
    const flux::WaveDecomposition wd = flux::roeWaves(L, R, n, gas);
    const Cons UL = gas.toConservative(L);
    const Cons s1 = UL + wd.alpha[0] * wd.r[0];
    const Cons s2 = s1 + wd.alpha[1] * wd.r[1] + wd.alpha[2] * wd.r[2];
    return {UL, s1, s2, gas.toConservative(R)};
}

struct PositivityCheck {
    bool positive = true;
    Real minRho = 0;
    Real minP = 0;
};

inline PositivityCheck roeIntermediatePositivity(const Prim& L, const Prim& R, Vec2 n, const GasModel& gas) {
    PositivityCheck out{true, 1e300, 1e300};
    for (const Cons& U : roeIntermediateStates(L, R, n, gas)) {
        const Real p = U.rho > 0 ? gas.toPrimitive(U).p : -1.0;  // p undefined when rho <= 0
        out.minRho = std::min(out.minRho, U.rho);
        out.minP = std::min(out.minP, p);
    }
    out.positive = out.minRho > 0 && out.minP > 0;
    return out;
}

// ---------------------------------------------------------------------------------------------
// D4: Rusanov (local Lax-Friedrichs) flux -- positivity preserving for first-order updates
// ---------------------------------------------------------------------------------------------
// Swap it in for flux::roeFlux in a failing run. If the run survives, Roe's lack of
// positivity is the cause; if it still fails, look at the limiter, CFL or boundaries.
inline Cons rusanovFlux(const Prim& L, const Prim& R, Vec2 S, const GasModel& gas) {
    const Real dS = norm(S);
    const Vec2 n = (1.0 / dS) * S;
    const Real sL = std::fabs(L.u * n.x + L.v * n.y) + gas.soundSpeed(L);
    const Real sR = std::fabs(R.u * n.x + R.v * n.y) + gas.soundSpeed(R);
    const Real smax = std::max(sL, sR);
    const Cons F = 0.5 * (flux::physicalFlux(L, S, gas) + flux::physicalFlux(R, S, gas));
    return F - (0.5 * smax * dS) * (gas.toConservative(R) - gas.toConservative(L));
}

// ---------------------------------------------------------------------------------------------
// D6: odd-even decoupling (carbuncle) along a shock
// ---------------------------------------------------------------------------------------------
// Second difference of p across three cells taken ALONG the shock front, relative to p.
// A smooth shock gives ~0; values of order 0.1 or more in a sawtooth pattern indicate
// odd-even decoupling.
inline Real oddEvenIndicator(Real pPrev, Real p, Real pNext) {
    return std::fabs(pNext - 2.0 * p + pPrev) / p;
}

// ---------------------------------------------------------------------------------------------
// D8: transonic rarefaction in an acoustic wave
// ---------------------------------------------------------------------------------------------
// lambda = q - a (k = 0) or q + a (k = 3) changes sign from negative (left) to positive (right):
// the exact solution is a sonic rarefaction, where plain Roe can form an expansion shock.
// Returns true and the Harten threshold delta used by roeFlux when this happens.
struct SonicInfo {
    bool transonic = false;
    int wave = -1;       // 0 or 3
    Real lambdaL = 0, lambdaR = 0, delta = 0;
};

inline SonicInfo transonicExpansion(const Prim& L, const Prim& R, Vec2 n, const GasModel& gas,
                                    Real entropyFixFactor = flux::RoeOptions{}.entropyFixFactor) {
    const Real qL = L.u * n.x + L.v * n.y, qR = R.u * n.x + R.v * n.y;
    const Real aL = gas.soundSpeed(L), aR = gas.soundSpeed(R);
    const flux::RoeAverage m = flux::roeAverage(L, R, gas);
    const Real delta = entropyFixFactor * (std::fabs(m.u * n.x + m.v * n.y) + m.a);
    if (qL - aL < 0 && qR - aR > 0) return {true, 0, qL - aL, qR - aR, delta};
    if (qL + aL < 0 && qR + aR > 0) return {true, 3, qL + aL, qR + aR, delta};
    return {};
}

} // namespace cfd2d::diagnostics

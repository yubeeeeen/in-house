// Pieces of the MMS verification problem shared by the serial harness (mms_euler) and the
// MPI harness (mms_mpi): grid indexing, exact solution / source cell averages, time step,
// positivity-preserving update and the LU-SGS helper functions.
#pragma once

#include "flux/roe.hpp"
#include "gas/ideal_gas.hpp"
#include "mms/mms_euler_generated.hpp"

#include <array>
#include <cmath>

namespace cfd2d::mmsproblem {

inline const GasModel gas{1.4};
inline constexpr int kGhost = 2;  // MUSCL needs two cells on each side of a face

// ---- uniform N x N grid on [0,1]^2 with two ghost layers -------------------------------------
struct Grid {
    int n = 0;     // cells per direction
    Real h = 0.0;  // cell size

    explicit Grid(int cells) : n(cells), h(1.0 / cells) {}
    // i, j in [-kGhost, n + kGhost - 1]
    int index(int i, int j) const { return (j + kGhost) * (n + 2 * kGhost) + (i + kGhost); }
    int size() const { return (n + 2 * kGhost) * (n + 2 * kGhost); }
    Real xc(int i) const { return (i + 0.5) * h; }
    Real yc(int j) const { return (j + 0.5) * h; }
    Real volume() const { return h * h; }
};

// ---- cell averages by 3x3 Gauss-Legendre quadrature ----------------------------------------
template <class Fn>
Cons cellAverage(const Grid& g, int i, int j, Fn f) {
    static const Real gp[3] = {-std::sqrt(0.6), 0.0, std::sqrt(0.6)};
    static const Real gw[3] = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};
    Cons sum{};
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) {
            const Real x = g.xc(i) + 0.5 * g.h * gp[a];
            const Real y = g.yc(j) + 0.5 * g.h * gp[b];
            sum = sum + (0.25 * gw[a] * gw[b]) * f(x, y);  // weights sum to 4 on [-1,1]^2
        }
    return sum;
}

inline Cons exactConservative(Real x, Real y) { return gas.toConservative(mms::exactPrim(x, y, gas.gamma)); }
inline Cons sourceTerm(Real x, Real y) { return mms::source(x, y, gas.gamma); }

inline std::array<Real, 4> components(const Cons& c) { return {c.rho, c.rhou, c.rhov, c.rhoE}; }


// local time step: dt = CFL * h / (|u| + |v| + 2a)
inline Real localTimeStep(const Grid& g, const Cons& U, Real cfl) {
    const Prim W = gas.toPrimitive(U);
    const Real a = gas.soundSpeed(W);
    return cfl * g.h / (std::fabs(W.u) + std::fabs(W.v) + 2.0 * a);
}

// U += dU, halving dU until density and pressure stay positive; returns false if it never does
inline bool positiveUpdate(Cons& U, Cons dU) {
    for (int tries = 0; tries < 8; ++tries) {
        const Cons trial = U + dU;
        if (trial.rho > 0 && gas.toPrimitive(trial).p > 0) { U = trial; return true; }
        dU = 0.5 * dU;
    }
    return false;
}

// ---- LU-SGS helpers ---------------------------------------------------------------------------
struct Neighbour { int di, dj; Vec2 n; };
inline const Neighbour kNeighbours[4] = {{-1, 0, {-1, 0}}, {1, 0, {1, 0}}, {0, -1, {0, -1}}, {0, 1, {0, 1}}};

// spectral radius |q| + a of the face between cells c and nb (arithmetic average of primitives)
inline Real faceSpectralRadius(const Cons& Uc, const Cons& Unb, Vec2 n) {
    const Prim a = gas.toPrimitive(Uc), b = gas.toPrimitive(Unb);
    const Prim m{0.5 * (a.rho + b.rho), 0.5 * (a.u + b.u), 0.5 * (a.v + b.v), 0.5 * (a.p + b.p)};
    return std::fabs(m.u * n.x + m.v * n.y) + gas.soundSpeed(m);
}

// off-diagonal contribution of neighbour nb to the row of cell c
inline Cons offDiagonal(const Cons& Unb, const Cons& dUnb, Real lambda, Vec2 n, Real h, Real omega) {
    const Vec2 S = h * n;  // area vector from c towards nb
    const Cons dF = flux::physicalFlux(gas.toPrimitive(Unb + dUnb), S, gas) - flux::physicalFlux(gas.toPrimitive(Unb), S, gas);
    return 0.5 * (dF - (omega * lambda * h) * dUnb);
}

} // namespace cfd2d::mmsproblem

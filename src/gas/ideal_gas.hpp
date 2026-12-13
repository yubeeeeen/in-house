// Calorically perfect gas: state vectors and the relations the flux module needs
// (design doc §1.3). Only the subset required by `flux` is implemented so far.
//
// All quantities are nondimensional (rho_inf, a_inf, T_inf, L), see design doc §1.2,
// but nothing here depends on that choice.
#pragma once

#include "core/types.hpp"

namespace cfd2d {

// Primitive state W = (rho, u, v, p).
struct Prim {
    Real rho = 0.0;
    Real u = 0.0;
    Real v = 0.0;
    Real p = 0.0;
};

// Conservative state U = (rho, rho u, rho v, rho E).
// The same layout is used for fluxes, so it is also the flux type.
struct Cons {
    Real rho = 0.0;
    Real rhou = 0.0;
    Real rhov = 0.0;
    Real rhoE = 0.0;
};

inline Cons operator+(const Cons& a, const Cons& b) {
    return {a.rho + b.rho, a.rhou + b.rhou, a.rhov + b.rhov, a.rhoE + b.rhoE};
}
inline Cons operator-(const Cons& a, const Cons& b) {
    return {a.rho - b.rho, a.rhou - b.rhou, a.rhov - b.rhov, a.rhoE - b.rhoE};
}
inline Cons operator*(Real s, const Cons& a) {
    return {s * a.rho, s * a.rhou, s * a.rhov, s * a.rhoE};
}

struct GasModel {
    Real gamma = 1.4;

    // speed of sound a = sqrt(gamma p / rho)
    Real soundSpeed(const Prim& W) const { return std::sqrt(gamma * W.p / W.rho); }

    // total energy per unit mass E = p / ((gamma - 1) rho) + (u^2 + v^2) / 2
    Real totalEnergy(const Prim& W) const {
        return W.p / ((gamma - 1.0) * W.rho) + 0.5 * (W.u * W.u + W.v * W.v);
    }

    // total enthalpy per unit mass H = E + p / rho
    Real totalEnthalpy(const Prim& W) const { return totalEnergy(W) + W.p / W.rho; }

    Cons toConservative(const Prim& W) const {
        return {W.rho, W.rho * W.u, W.rho * W.v, W.rho * totalEnergy(W)};
    }

    // p = (gamma - 1) (rho E - (rho u)^2 + (rho v)^2) / (2 rho))
    Prim toPrimitive(const Cons& U) const {
        const Real u = U.rhou / U.rho;
        const Real v = U.rhov / U.rho;
        const Real p = (gamma - 1.0) * (U.rhoE - 0.5 * U.rho * (u * u + v * v));
        return {U.rho, u, v, p};
    }
};

} // namespace cfd2d

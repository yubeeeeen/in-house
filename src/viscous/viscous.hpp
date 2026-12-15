// Laminar viscous fluxes (design doc §1 `viscous`).
//
// Non-dimensionalisation (as everywhere in cfd2d): rho_inf = 1, a_inf = 1, so p_inf = 1/gamma and
// the temperature variable is T = a^2 = gamma p / rho (T_inf = 1). With reference length L = 1 the
// free-stream viscosity is mu_inf = rho_inf U_ref L / Re = U_ref / Re, U_ref = Mach (free stream or lid).
//
//   tau = mu (grad u + grad u^T - 2/3 div u I)
//   q   = -k grad T,  k = mu / (Pr (gamma - 1))      (since h = T / (gamma - 1))
//
// Face gradients: average of the two cell (Green-Gauss) gradients, with the component along the
// line between the cell centroids replaced by the direct difference (phi_R - phi_L) / |d|.
// This keeps the stencil compact and damps odd-even modes (Blazek §5.4, "edge-normal correction").
#pragma once

#include "gas/ideal_gas.hpp"

namespace cfd2d::viscous {

struct Model {
    Real muRef = 0.0;          // viscosity at T = 1; 0 = inviscid
    Real prandtl = 0.72;
    Real prandtlTurb = 0.9;    // turbulent Prandtl number (eddy conductivity mu_t / (Pr_t (gamma - 1)))
    bool sutherland = false;   // mu/muRef = T^1.5 (1 + S) / (T + S)
    Real sutherlandS = 110.4 / 288.15;  // S / T_ref
    Real gamma = 1.4;

    bool enabled() const { return muRef > 0.0; }
    Real viscosity(Real T) const;
    Real conductivity(Real mu) const { return mu / (prandtl * (gamma - 1.0)); }
};

struct Gradient {
    Vec2 u, v, T;  // gradients of u, v and T = gamma p / rho
};

inline Real temperature(const Prim& W, Real gamma) { return gamma * W.p / W.rho; }

// Face gradient from the two cell gradients and centroids (see header comment).
Gradient faceGradient(const Prim& L, const Prim& R, const Gradient& gL, const Gradient& gR, Vec2 xL, Vec2 xR,
                      Real gamma);

// Viscous flux through area vector S (to be SUBTRACTED from the inviscid flux), with the face
// state taken as the average of L and R. muT: eddy viscosity at the face (Boussinesq; mu + mu_t in
// the stress, k + mu_t / (Pr_t (gamma - 1)) in the heat flux).
Cons viscousFlux(const Prim& L, const Prim& R, const Gradient& g, Vec2 S, const Model& model, Real muT = 0.0);

// Viscous stress tensor components (txx, txy, tyy) at a face.
struct Stress { Real xx, xy, yy; };
Stress stress(const Gradient& g, Real mu);

}  // namespace cfd2d::viscous

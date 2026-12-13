// Steady compressible Euler / laminar Navier-Stokes solver on one structured block
// (design doc §1 `residual`, `time`).
//
// Residual of cell c (dU/dt = -R / V):
//   R_c = sum over the 4 faces of (F_inviscid - F_viscous) . S_out  -  V_c * (source_c + body force)
// Inviscid: Roe flux of MUSCL face states reconstructed along grid lines (stencil LL, L | R, RR).
// Viscous: central, face gradients from Green-Gauss cell gradients with edge-normal correction.
// Ghost cells (2 layers) hold the boundary conditions, so boundary faces use the same code, except
// wall faces: their inviscid flux is the wall pressure alone (no mass or energy through the wall),
// p_w from the reflection Riemann problem of the interior face state; on adiabatic wall faces the
// viscous heat flux is zero, and slip walls are frictionless.
//
// Pseudo-time: local time step; explicit 4-stage RK (Jameson coefficients) or matrix-free LU-SGS
// with a first-order Rusanov-type Jacobian plus a viscous spectral radius.
#pragma once

#include "bc/boundary.hpp"
#include "flux/roe.hpp"
#include "mesh/structured_mesh.hpp"
#include "reconstruction/muscl.hpp"
#include "viscous/viscous.hpp"

#include <array>
#include <functional>
#include <vector>

namespace cfd2d::solver {

enum class Integrator { RK4, LUSGS };

struct Options {
    bool muscl = true;                     // false: first-order (piecewise constant)
    reconstruction::MusclOptions recon{};  // limiter, variables, Venkatakrishnan K
    flux::RoeOptions roe{};
    Integrator integrator = Integrator::LUSGS;
    Real cfl = 10.0;          // target CFL number
    Real cflStart = 1.0;      // CFL of the first iteration ...
    int cflRampIterations = 100;  // ... grown linearly to `cfl` over this many iterations
    Real lusgsOmega = 1.0;    // spectral-radius over-relaxation (>= 1)
    long firstOrderIterations = 0;  // run first order for this many iterations, then MUSCL
    Vec2 bodyForce{};  // uniform force per unit volume (e.g. a mean pressure gradient -dp/dx), work f.u in energy
};

// Residual history entry.
struct Monitor {
    long iteration = 0;
    Real residual = 0.0;   // RMS of R_rho / V
    int rejected = 0;      // cells whose update was halved to zero (positivity)
};

// Integrated wall loads and per-face surface data (all wall segments).
struct SurfacePoint {
    Vec2 x;        // face centre
    Vec2 normal;   // unit normal into the fluid
    Real p;        // wall pressure (the one in the wall flux)
    Real tauWall;  // wall shear (tau . n) . t, t = (n_y, -n_x)
    int segment;
};
struct Loads {
    Vec2 force{};   // force of the fluid on the walls (pressure relative to p_inf + viscous)
    Real moment = 0.0;  // about refPoint, positive counter-clockwise
    std::vector<SurfacePoint> surface;
};

class FlowSolver {
public:
    FlowSolver(mesh::StructuredMesh mesh, bc::Conditions bcs, GasModel gas, viscous::Model visc, Options opt);

    void initialize(const Prim& W);
    void initialize(const std::function<Prim(Vec2)>& W);

    // Optional cell source (cell average), e.g. for the method of manufactured solutions.
    void setSource(std::vector<Cons> sourcePerCell) { source_ = std::move(sourcePerCell); }

    // One pseudo-time iteration; returns the residual of the state BEFORE the update.
    Monitor iterate();

    // Iterate until residual / largest residual so far < relTol, residual < absTol, or maxIter.
    // `onIteration` may return false to stop.
    long run(long maxIter, Real relTol, Real absTol = 0.0,
             const std::function<bool(const Monitor&)>& onIteration = nullptr);

    // Evaluate the residual of the current state (also refreshes primitives, ghosts, gradients).
    Real computeResidual();

    // Wall loads of the state of the last residual evaluation (run() and iterate() leave it current).
    Loads loads(Vec2 refPoint = {0.25, 0.0}) const;

    const mesh::StructuredMesh& mesh() const { return mesh_; }
    const std::vector<Cons>& conservative() const { return U_; }
    std::vector<Cons>& conservative() { return U_; }
    const std::vector<Prim>& primitive() const { return W_; }   // incl. ghost cells, valid after computeResidual
    const std::vector<Cons>& residual() const { return R_; }
    const GasModel& gas() const { return gas_; }
    const viscous::Model& viscousModel() const { return visc_; }
    const bc::Conditions& conditions() const { return bcs_; }
    bc::Conditions& conditions() { return bcs_; }
    long iteration() const { return iter_; }
    Options& options() { return opt_; }
    long residualEvaluations() const { return evals_; }

private:
    void residual(const std::vector<Cons>& U, std::vector<Cons>& R, bool firstOrder);
    void primitivesAndGhosts(const std::vector<Cons>& U);
    void computeGradients();
    void localTimeStep(Real cfl);
    int lusgs();
    Real rms(const std::vector<Cons>& R) const;
    Vec2 cellDirection(int i, int j, int dir) const;  // unit normal of the cell's i (dir 0) or j (dir 1) line

    mesh::StructuredMesh mesh_;
    bc::Conditions bcs_;
    GasModel gas_;
    viscous::Model visc_;
    Options opt_;

    std::vector<Cons> U_, U0_, R_, dU_, source_;
    std::vector<Prim> W_;
    std::vector<reconstruction::Vec4> slopeI_, slopeJ_;
    std::vector<viscous::Gradient> grad_;
    std::vector<Cons> Fi_, Fj_;
    std::vector<char> wallI_, wallJ_;   // per i-/j-face: 0 none, 1 adiabatic, 2 isothermal, 3 slip wall
    std::vector<Vec2> wallVelI_, wallVelJ_;
    std::vector<Real> wallPI_, wallPJ_;   // wall pressure of the last residual evaluation (for loads)
    std::vector<Real> dt_, diag_;
    std::vector<std::array<Real, 4>> lambda_, lambdaV_;
    long iter_ = 0;
    long evals_ = 0;
};

}  // namespace cfd2d::solver

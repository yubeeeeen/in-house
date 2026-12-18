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
// with a first-order Rusanov-type Jacobian plus a viscous spectral radius, or its line-implicit variant
// (block-tridiagonal solves along j-lines, symmetric Gauss-Seidel across them).
//
// Multigrid (FAS, Jameson 1983): optional coarse levels from every other grid line (semi-coarsening
// in a direction with an odd or small cell count), first-order
// residual, the same smoother. One iteration = one V- or W-cycle:
//   smooth on level l; restrict U (volume average) and R (sum of the children);
//   coarse forcing P = sum R_fine - R_coarse(U_coarse), so the coarse problem R_coarse + P = 0 is
//   driven by the fine residual; cycle on level l + 1 (twice for W); prolong the coarse correction
//   U_coarse - U_coarse,0 bilinearly; optional post-smoothing.
#pragma once

#include "bc/boundary.hpp"
#include "flux/riemann.hpp"
#include "flux/roe.hpp"
#include "mesh/structured_mesh.hpp"
#include "reconstruction/muscl.hpp"
#include "viscous/viscous.hpp"

#include <array>
#include <functional>
#include <memory>
#include <vector>

namespace cfd2d::solver {

enum class FluxScheme { Roe, HLLC, AusmUp };

enum class Integrator { RK4, LUSGS, LineImplicit, Newton };  // LineImplicit: LU-SGS with implicit j-lines

struct Options {
    bool muscl = true;                     // false: first-order (piecewise constant)
    // limiter freezing: once residual / max residual <= freezeLimiter, the limiter ratios phi = s / s_central
    // of every cell and direction are stored and the slopes become phi * s_central (0 = off)
    Real freezeLimiter = 0.0;
    // Spalart-Allmaras turbulence (loosely coupled: one implicit nu~ update after each mean-flow step)
    bool turbulence = false;
    bool saFt2 = false;               // ft2 term (SA); off = SA-noft2
    Real nuTildeFarfield = 3.0;       // nu~ / nu at inflow boundaries and initially (TMR: 3)
    int saSweeps = 2;                 // symmetric Gauss-Seidel sweeps of the nu~ system
    Real saCflMax = 0.0;              // CFL cap of the nu~ update (0 = the mean-flow CFL)
    // or once the residual has not reached a new minimum (10 % below the best so far) for this many
    // iterations: a limiter limit cycle (0 = off)
    int freezeStall = 0;
    reconstruction::MusclOptions recon{};  // limiter, variables, Venkatakrishnan K
    flux::RoeOptions roe{};
    FluxScheme flux = FluxScheme::Roe;  // inviscid face flux (the Newton preconditioner always uses Roe)
    flux::AusmOptions ausm{};
    Integrator integrator = Integrator::LUSGS;
    Real cfl = 10.0;          // target CFL number
    Real cflStart = 1.0;      // CFL of the first iteration ...
    int cflRampIterations = 100;  // ... grown linearly to `cfl` over this many iterations
    Real lusgsOmega = 1.0;    // spectral-radius over-relaxation (>= 1)
    long firstOrderIterations = 0;  // run first order for this many iterations, then MUSCL
    Vec2 bodyForce{};  // uniform force per unit volume (e.g. a mean pressure gradient -dp/dx), work f.u in energy
    int multigridLevels = 1;  // 1: single grid; levels are dropped where the grid or bc ranges cannot be halved
    int multigridCycle = 1;   // coarse-level visits per cycle: 1 = V, 2 = W
    int multigridPostSmooth = 0;  // smoothing steps after the coarse-grid correction
    // Closed domains (bc::isClosed): rescale U after every iteration so the total mass stays at its
    // initial value. The steady equations of a closed domain do not fix the total mass (a one-parameter
    // family of solutions), and the pseudo-time update with local time steps does not conserve it.
    bool fixTotalMass = true;
    // Newton-Krylov (Integrator::Newton): pseudo-transient continuation, (V/dt + dR/dU) dU = -R solved by
    // FGMRES with finite-difference Jacobian-vector products, preconditioned by one LU-SGS (or line) sweep.
    bool newtonLinePreconditioner = false;
    Real newtonLinearFail = 0.9;            // > 0: CFL / 4 when GMRES ends above this relative residual
    bool newtonBlockLines = false;          // block line Gauss-Seidel: j-lines solved exactly, for nu~ too
    bool newtonBlockPreconditioner = true;  // block SGS on the first-order Roe Jacobian (finite-difference blocks)
    int newtonKrylov = 30;         // Krylov vectors per step (no restart)
    int newtonPreconditionerSweeps = 2;  // symmetric Gauss-Seidel sweeps on the first-order operator
    Real newtonTolerance = 1e-2;   // relative linear tolerance (forcing term)
    Real newtonCflMax = 1e6;       // switched evolution relaxation: CFL *= r_prev / r, capped
    Real newtonMaxChange = 0.2;    // update damped to |d rho| / rho, |d p| / p <= this
    Real newtonMaxChangeTurb = 1.0;  // and |d nu~| <= this max(|nu~|, nu)
    Real multigridDamping = 0.7;  // factor on the prolonged coarse-grid correction (< 1: robust with shocks)
    // Dual time stepping (time-accurate): physical time step (nondimensional, L / a_inf; 0 = steady) and
    // order of the backward differences (1: implicit Euler, 2: BDF2; the first step is always BDF1)
    Real physicalDt = 0.0;
    int bdfOrder = 2;
};

// Residual history entry.
struct Monitor {
    long iteration = 0;
    Real residual = 0.0;   // RMS of R_rho / V
    int rejected = 0;      // cells whose update was halved to zero (positivity)
    int krylov = 0;        // Newton-Krylov: Krylov vectors of this step
    bool frozen = false;   // limiter frozen
    Real turbResidual = 0.0;  // rms of the nu~ residual / volume (turbulence only)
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

    // Grid sequencing: solve on `levels` coarser grids (every other line, same scheme) from the current
    // uniform state and interpolate up, coarsest first. Each coarse solve stops at a relative drop relTol
    // or after maxIter iterations. The convergence reference of run() stays the residual of the state
    // before the sequencing, so the tolerance means the same as without it. Call after initialize().
    // onLevel(level solver, iterations) is called after each coarse solve.
    void startFromCoarseGrids(int levels, Real relTol, long maxIter,
                              const std::function<void(const FlowSolver&, long)>& onLevel = nullptr);

    // Dual time stepping (Options::physicalDt > 0): one physical step t -> t + dt. The pseudo-time iterations
    // of the chosen integrator solve R(U) + V (a0 U - a1 U^n + a2 U^(n-1)) / dt = 0 (BDF2: 3/2, 2, 1/2)
    // until the residual of this equation has dropped by innerTol (relative to the largest of this step)
    // or after innerMax iterations. Returns the inner iterations; onIteration may return false to stop.
    // innerAbsTol > 0: also stop once the residual (and the nu~ residual) is at or below it.
    long advanceTime(long innerMax, Real innerTol, const std::function<bool(const Monitor&)>& onIteration = nullptr,
                     Real innerAbsTol = 0.0);
    Real time() const { return time_; }          // physical time (nondimensional)
    long timeStep() const { return timeStep_; }  // completed physical steps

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
    const std::vector<Cons>& fluxJ() const { return Fj_; }  // j-face fluxes of the last residual (along Sj)
    const GasModel& gas() const { return gas_; }
    const viscous::Model& viscousModel() const { return visc_; }
    const bc::Conditions& conditions() const { return bcs_; }
    bc::Conditions& conditions() { return bcs_; }
    long iteration() const { return iter_; }
    Options& options() { return opt_; }
    long residualEvaluations() const { return evals_; }
    int lastKrylovIterations() const { return lastKrylov_; }
    bool limiterFrozen() const { return freeze_ == Freeze::Frozen; }
    bool turbulent() const { return opt_.turbulence; }
    const std::vector<Real>& nuTilde() const { return nut_; }      // per cell incl. ghosts
    const std::vector<Real>& eddyViscosity() const { return muT_; }
    const std::vector<Real>& wallDistance() const { return wallDist_; }
    Real totalMass() const;  // sum of rho V over the interior cells
    bool totalMassFixed() const { return closed_ && opt_.fixTotalMass && massTarget_ > 0.0; }
    int multigridLevels() const { return coarse_ ? 1 + coarse_->multigridLevels() : 1; }

private:
    void interpolateFrom(const FlowSolver& C, int fi, int fj);
    void residual(const std::vector<Cons>& U, std::vector<Cons>& R, bool firstOrder);
    void primitivesAndGhosts(const std::vector<Cons>& U);
    void computeGradients();
    void localTimeStep(Real cfl);
    int lusgs(bool lineImplicit);
    // x = M^-1 rhs with the LU-SGS (or line-implicit) operator M ~ V / dt + J; prepare: recompute the
    // spectral radii and diagonal from W_ and dt_; linear: off-diagonal blocks applied as A(U) x
    void implicitSolve(const std::vector<Cons>& rhs, std::vector<Cons>& x, bool lineImplicit, bool linear, bool prepare);
    int smooth(Real cfl, bool firstOrder, Real* residualBefore);  // one RK or LU-SGS step
    int newtonStep(Real cfl, bool firstOrder, Real* residualBefore);
    Real dotInterior(const std::vector<Cons>& a, const std::vector<Cons>& b) const;
    // Spalart-Allmaras (flow_solver_sa.cpp)
    void initTurbulence();
    void turbulenceGhosts();
    void updateEddyViscosity();       // mu_t from nu~ and W_ (incl. ghosts)
    Real turbulenceStep();            // one implicit nu~ update with dt_; returns the rms residual before it
    void saResidual();                // nutRes_, and the implicit operator nutJac_ / nutCoef_ of the state
    Real saRms() const;
    void saSolve(const std::vector<Real>& rhs, std::vector<Real>& x, const std::vector<Real>& jac,
                 const std::vector<std::array<Real, 4>>& coef, Real dtScale) const;
    // coarse multigrid levels have no nu~ equation but carry the restricted (frozen) eddy viscosity
    Real muTFace(int a, int b) const { return muT_.empty() ? 0.0 : 0.5 * (muT_[a] + muT_[b]); }
    void approximateOperator(const std::vector<Cons>& x, std::vector<Cons>& y);  // y = (D + offdiag) x, linear
    void preconditioner(const std::vector<Cons>& b, std::vector<Cons>& x, bool prepare);
    void buildBlockJacobian();  // first-order Roe Jacobian blocks at U_ (uses W_ and dt_)
    void blockSgs(const std::vector<Cons>& b, std::vector<Cons>& x, int sweeps) const;
    void blockLineSgs(const std::vector<Cons>& b, std::vector<Cons>& x, int sweeps) const;
    std::vector<std::array<std::array<Real, 4>, 4>> blockLineUpper_;  // factored j-lines
    int cycle(Real cfl, bool firstOrder, Real* residualBefore);   // multigrid cycle from this level down
    void restrictToCoarse(bool firstOrder);
    void restrictEddyViscosity();
    int prolongCorrection();
    Real rms(const std::vector<Cons>& R) const;
    Vec2 cellDirection(int i, int j, int dir) const;  // unit normal of the cell's i (dir 0) or j (dir 1) line

    mesh::StructuredMesh mesh_;
    bc::Conditions bcs_;
    GasModel gas_;
    viscous::Model visc_;
    Options opt_;

    std::vector<Cons> U_, U0_, R_, dU_, source_, rhs_;
    std::vector<Cons> forcing_;   // multigrid forcing P of a coarse level (added to R), empty on the finest
    std::vector<Cons> Urestricted_;  // multigrid: U of a coarse level right after restriction
    std::unique_ptr<FlowSolver> coarse_;
    int fi_ = 1, fj_ = 1;  // coarsening factors to coarse_ (2, or 1 for semi-coarsening)
    std::vector<Prim> W_;
    std::vector<reconstruction::Vec4> slopeI_, slopeJ_;
    std::vector<reconstruction::Vec4> phiI_, phiJ_;  // frozen limiter ratios
    enum class Freeze { Off, Record, Frozen } freeze_ = Freeze::Off;
    Real freezeResidualMax_ = 0.0, freezeResidualBest_ = 0.0;
    long freezeSinceBest_ = 0;
    std::vector<viscous::Gradient> grad_;
    std::vector<Cons> Fi_, Fj_;
    std::vector<char> wallI_, wallJ_;   // per i-/j-face: 0 none, 1 adiabatic, 2 isothermal, 3 slip wall
    std::vector<Vec2> wallVelI_, wallVelJ_;
    std::vector<Real> wallPI_, wallPJ_;   // wall pressure of the last residual evaluation (for loads)
    std::vector<Real> dt_, diag_;
    std::vector<std::array<Real, 4>> lambda_, lambdaV_;
    std::vector<std::array<std::array<Real, 4>, 4>> lineLower_, lineDiag_, lineUpper_;  // line-implicit factors
    bool closed_ = false;
    Real massTarget_ = 0.0;  // total mass of the initial state (closed domains)
    Real newtonCfl_ = 0.0;      // current pseudo-time CFL of Newton-Krylov
    Real newtonResidualPrev_ = 0.0;
    // dual time: the two previous time levels (U^n, U^(n-1), and nu~), number of stored levels in use
    std::vector<Cons> Un_, Unm1_;
    std::vector<Real> nutn_, nutnm1_;
    int timeLevels_ = 0;
    Real time_ = 0.0;
    long timeStep_ = 0;
    bool dualTime() const { return opt_.physicalDt > 0.0 && timeLevels_ > 0; }
    Real bdfA0() const { return timeLevels_ >= 2 ? 1.5 : 1.0; }  // coefficient of U^(n+1)
    Real timeDiagonal(int c) const { return dualTime() ? bdfA0() * mesh_.volume[c] / opt_.physicalDt : 0.0; }
    template <class T> T timeDerivative(const T& u, const T& un, const T& unm1) const {  // a0 u - a1 u^n + a2 u^(n-1)
        return timeLevels_ >= 2 ? 1.5 * u - 2.0 * un + 0.5 * unm1 : u - un;
    }
    Real referenceResidual_ = -1.0, referenceTurb_ = -1.0;  // grid sequencing: residuals of the uniform start
    int lastKrylov_ = 0;
    std::vector<std::vector<Cons>> krylovV_, krylovZ_;
    std::vector<Cons> Upert_, Rpert_, pcR_, pcX_;
    std::vector<Real> nut_, muT_, wallDist_, nutRes_, nutJac_, nutDelta_;
    std::vector<Real> nutResBase_, nutJacBase_, nutSave_;        // Newton: base state
    std::vector<std::array<Real, 4>> nutCoefBase_;
    std::vector<std::vector<Real>> krylovVt_, krylovZt_;          // Newton: nu~ / nuScale_ parts
    Real nuScale_ = 1.0;
    Real turbResidualLast_ = 0.0;
    std::vector<std::array<Real, 4>> nutCoef_;  // implicit neighbour coefficients of the nu~ system
    std::vector<Vec2> nutGrad_;
    Real nuInf_ = 0.0;
    std::vector<int> ghostPartner_;  // cut ghosts: the interior cell they stand for (-1 otherwise)
    // unknown that neighbour (i, j) couples to in implicit solves: the cell itself, the cell across a
    // wake cut, or -1 (boundary ghost, held fixed)
    int implicitNeighbour(int i, int j) const {
        if (mesh_.interior(i, j)) return mesh_.cell(i, j);
        return ghostPartner_[mesh_.cell(i, j)];
    }
    Real lastCfl_ = 1.0;  // CFL of the last localTimeStep
    std::vector<std::array<std::array<Real, 4>, 4>> blockDiagInv_;                 // per cell
    std::vector<std::array<std::array<std::array<Real, 4>, 4>, 4>> blockOff_;      // per cell, neighbour k
    long iter_ = 0;
    long evals_ = 0;
};

}  // namespace cfd2d::solver

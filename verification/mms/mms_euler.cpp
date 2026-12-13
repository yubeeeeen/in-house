// MMS order-of-accuracy study for the steady 2D Euler equations.
//
// Discretization under test: cell-centred finite volume on a uniform Cartesian grid,
// face states from reconstruction::musclFaceStates (or first order), flux::roeFlux.
// Theoretical order: 1 (--scheme first) or 2 (--scheme muscl).
//
// This file is a VERIFICATION HARNESS, not part of the solver: the grid, residual loop
// and pseudo-time iteration here are the minimum needed to exercise the flux and
// reconstruction modules. They will be replaced by the mesh / residual / time modules
// (design doc stages 1-2).
//
// Boundary treatment: two layers of ghost cells holding the exact cell average.
// Source term: cell average of S(x, y) by 3x3 Gauss quadrature (6th order).
// Pseudo time (steady state), selectable to measure convergence acceleration:
//   --integrator rk4   : explicit 4-stage Runge-Kutta (alpha = 1/4, 1/3, 1/2, 1)
//   --integrator newton: Newton-Krylov with pseudo-transient continuation (PETSc TSPSEUDO, exact
//                        Jacobian of the full residual by colored finite differences, GMRES + ILU(1)).
//                        Only when built with -DCFD2D_WITH_PETSC=ON. PETSc options can be given
//                        through the PETSC_OPTIONS environment variable.
//   --integrator lusgs : implicit LU-SGS, matrix-free with the Jameson-Yoon approximate
//                        Jacobian (first-order, spectral-radius splitting); the residual keeps
//                        the full (MUSCL) discretization, so the steady solution is unchanged
//   --dt local|global  : local time step per cell, or the global minimum for all cells
//   --init exact|uniform : start from the exact cell averages or from a uniform state
//   --history FILE     : write iteration, residual, wall time and residual evaluations per iteration
//   --dump FILE        : write the final interior state with 17 significant digits
//
// usage:
//   mms_euler N [--scheme first|muscl] [--limiter none|minmod|vanalbada|venkat]
//               [--vars primitive|characteristic] [--venkat-k K]
//               [--integrator rk4|lusgs|newton] [--dt local|global] [--lusgs-omega W] [--init exact|uniform]
//               [--history FILE] [--tol 1e-12] [--max-iter 2000000] [--cfl 1.5] [--truncation]
// output (stdout, CSV, one line per conservative variable):
//   N,h,iterations,final_residual,variable,L1,L2,Linf
// With --truncation the exact cell averages are NOT iterated: the "error" printed is the
// truncation error tau = R(U_exact)/V, a diagnostic that isolates the spatial operator.
#include "flux/roe.hpp"
#include "mms/mms_euler_generated.hpp"
#include "reconstruction/muscl.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#ifdef CFD2D_WITH_PETSC
#include <petscdmda.h>
#include <petscts.h>
#endif

using namespace cfd2d;
namespace rc = cfd2d::reconstruction;

namespace {

const GasModel gas{1.4};
constexpr int kGhost = 2;  // MUSCL needs two cells on each side of a face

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

Cons exactConservative(Real x, Real y) { return gas.toConservative(mms::exactPrim(x, y, gas.gamma)); }
Cons sourceTerm(Real x, Real y) { return mms::source(x, y, gas.gamma); }

std::array<Real, 4> components(const Cons& c) { return {c.rho, c.rhou, c.rhov, c.rhoE}; }

struct Options {
    int n = 16;
    bool muscl = false;
    rc::MusclOptions recon;
    Real tol = 1e-12;
    long maxIter = 2000000;
    Real cfl = 1.5;
    bool truncationOnly = false;
    bool lusgs = false;        // false: explicit RK4
    bool newton = false;       // Newton-Krylov (PETSc)
    bool globalDt = false;     // false: local time stepping
    Real omega = 1.0;          // LU-SGS relaxation of the spectral radius
    bool uniformStart = false; // false: start from the exact cell averages
    std::string history;       // convergence history CSV (empty: none)
    std::string dump;          // final interior state, full precision (empty: none)
};

// ---- residual R = sum of outgoing face fluxes - V * S_avg (interior cells only) -------------
// Work arrays are kept between calls (no allocation per residual evaluation):
//   W        primitive state of every cell, converted once per evaluation
//   sx, sy   MUSCL slope of every cell along x and y, computed once per evaluation
// so each face only combines stored values (previously every face converted its 4 stencil
// cells and recomputed both cells' slopes).
struct ResidualWork {
    std::vector<Prim> W;
    std::vector<rc::Vec4> sx, sy;
};

void computeResidual(const Grid& g, const std::vector<Cons>& U, const std::vector<Cons>& Savg,
                     std::vector<Cons>& R, const Options& o) {
    static ResidualWork work;  // single-threaded harness
    auto& W = work.W;
    W.resize(g.size());
    for (int c = 0; c < g.size(); ++c) W[c] = gas.toPrimitive(U[c]);

    if (o.muscl) {  // slopes of all cells that touch an interior face (incl. first ghost layer)
        work.sx.resize(g.size());
        work.sy.resize(g.size());
        for (int j = 0; j < g.n; ++j)
            for (int i = -1; i <= g.n; ++i) {
                const int c = g.index(i, j);
                work.sx[c] = rc::cellSlope(W[g.index(i - 1, j)], W[c], W[g.index(i + 1, j)], {1.0, 0.0}, g.h, gas, o.recon);
            }
        for (int j = -1; j <= g.n; ++j)
            for (int i = 0; i < g.n; ++i) {
                const int c = g.index(i, j);
                work.sy[c] = rc::cellSlope(W[g.index(i, j - 1)], W[c], W[g.index(i, j + 1)], {0.0, 1.0}, g.h, gas, o.recon);
            }
    }
    auto faceFlux = [&](int L, int Rc, const std::vector<rc::Vec4>& slope, Vec2 S) {
        if (!o.muscl) return flux::roeFlux(W[L], W[Rc], S, gas);
        const rc::FaceStates f = rc::faceStatesFromSlopes(W[L], slope[L], W[Rc], slope[Rc]);
        return flux::roeFlux(f.left, f.right, S, gas);
    };

    std::fill(R.begin(), R.end(), Cons{});
    // x-faces: between (i-1, j) and (i, j), normal +x
    for (int j = 0; j < g.n; ++j)
        for (int i = 0; i <= g.n; ++i) {
            const int L = g.index(i - 1, j), Rc = g.index(i, j);
            const Cons F = faceFlux(L, Rc, work.sx, {g.h, 0.0});
            R[L] = R[L] + F;
            R[Rc] = R[Rc] - F;
        }
    // y-faces: between (i, j-1) and (i, j), normal +y
    for (int j = 0; j <= g.n; ++j)
        for (int i = 0; i < g.n; ++i) {
            const int L = g.index(i, j - 1), Rc = g.index(i, j);
            const Cons F = faceFlux(L, Rc, work.sy, {0.0, g.h});
            R[L] = R[L] + F;
            R[Rc] = R[Rc] - F;
        }
    for (int j = 0; j < g.n; ++j)
        for (int i = 0; i < g.n; ++i) {
            const int c = g.index(i, j);
            R[c] = R[c] - g.volume() * Savg[c];
        }
}

// RMS over interior cells of R/V, worst of the four equations
Real residualNorm(const Grid& g, const std::vector<Cons>& R) {
    std::array<Real, 4> s{};
    for (int j = 0; j < g.n; ++j)
        for (int i = 0; i < g.n; ++i) {
            const auto r = components(R[g.index(i, j)]);
            for (int k = 0; k < 4; ++k) s[k] += (r[k] / g.volume()) * (r[k] / g.volume());
        }
    Real worst = 0.0;
    for (int k = 0; k < 4; ++k) worst = std::max(worst, std::sqrt(s[k] / (g.n * g.n)));
    return worst;
}

// local time step: dt = CFL * h / (|u| + |v| + 2a)
Real localTimeStep(const Grid& g, const Cons& U, Real cfl) {
    const Prim W = gas.toPrimitive(U);
    const Real a = gas.soundSpeed(W);
    return cfl * g.h / (std::fabs(W.u) + std::fabs(W.v) + 2.0 * a);
}

// time step per interior cell: local, or the global minimum
void computeTimeSteps(const Grid& g, const std::vector<Cons>& U, const Options& o, std::vector<Real>& dt) {
    Real dtMin = 1e300;
    for (int j = 0; j < g.n; ++j)
        for (int i = 0; i < g.n; ++i) {
            const int c = g.index(i, j);
            dt[c] = localTimeStep(g, U[c], o.cfl);
            dtMin = std::min(dtMin, dt[c]);
        }
    if (o.globalDt)
        for (int j = 0; j < g.n; ++j)
            for (int i = 0; i < g.n; ++i) dt[g.index(i, j)] = dtMin;
}

// U += dU, halving dU until density and pressure stay positive; returns false if it never does
bool positiveUpdate(Cons& U, Cons dU) {
    for (int tries = 0; tries < 8; ++tries) {
        const Cons trial = U + dU;
        if (trial.rho > 0 && gas.toPrimitive(trial).p > 0) { U = trial; return true; }
        dU = 0.5 * dU;
    }
    return false;
}

// ---- LU-SGS (Jameson & Yoon 1987), matrix free -------------------------------------------------
// Implicit system  (V/dt + A) dU = -R  with the first-order approximate Jacobian
//   A dU_i = sum_faces 1/2 [ (A_j dU_j) . S_ij - omega lambda_ij |S| dU_j ] + 1/2 omega sum lambda |S| dU_i
// split into lower / diagonal / upper parts in the lexicographic cell order and solved by one
// forward and one backward sweep. A_j dU_j is evaluated as F(U_j + dU_j) - F(U_j).
// Ghost cells are fixed (Dirichlet), so they contribute to the diagonal only.
struct Neighbour { int di, dj; Vec2 n; };
const Neighbour kNeighbours[4] = {{-1, 0, {-1, 0}}, {1, 0, {1, 0}}, {0, -1, {0, -1}}, {0, 1, {0, 1}}};

// spectral radius |q| + a of the face between cells c and nb (arithmetic average of primitives)
Real faceSpectralRadius(const Cons& Uc, const Cons& Unb, Vec2 n) {
    const Prim a = gas.toPrimitive(Uc), b = gas.toPrimitive(Unb);
    const Prim m{0.5 * (a.rho + b.rho), 0.5 * (a.u + b.u), 0.5 * (a.v + b.v), 0.5 * (a.p + b.p)};
    return std::fabs(m.u * n.x + m.v * n.y) + gas.soundSpeed(m);
}

// off-diagonal contribution of neighbour nb to the row of cell c
Cons offDiagonal(const Cons& Unb, const Cons& dUnb, Real lambda, Vec2 n, Real h, Real omega) {
    const Vec2 S = h * n;  // area vector from c towards nb
    const Cons dF = flux::physicalFlux(gas.toPrimitive(Unb + dUnb), S, gas) - flux::physicalFlux(gas.toPrimitive(Unb), S, gas);
    return 0.5 * (dF - (omega * lambda * h) * dUnb);
}

// returns the number of cells whose update had to be skipped (non-positive)
int lusgsUpdate(const Grid& g, std::vector<Cons>& U, const std::vector<Cons>& R, const std::vector<Real>& dt,
                Real omega, std::vector<Cons>& dU, std::vector<Real>& diag, std::vector<std::array<Real, 4>>& lambda) {
    std::fill(dU.begin(), dU.end(), Cons{});
    for (int j = 0; j < g.n; ++j)
        for (int i = 0; i < g.n; ++i) {
            const int c = g.index(i, j);
            Real sum = 0.0;
            for (int k = 0; k < 4; ++k) {
                const auto& nb = kNeighbours[k];
                lambda[c][k] = faceSpectralRadius(U[c], U[g.index(i + nb.di, j + nb.dj)], nb.n);
                sum += lambda[c][k] * g.h;
            }
            diag[c] = g.volume() / dt[c] + 0.5 * omega * sum;
        }
    auto interior = [&](int i, int j) { return i >= 0 && i < g.n && j >= 0 && j < g.n; };
    // forward sweep: neighbours already visited are west (k = 0) and south (k = 2)
    for (int j = 0; j < g.n; ++j)
        for (int i = 0; i < g.n; ++i) {
            const int c = g.index(i, j);
            Cons rhs = -1.0 * R[c];
            for (int k : {0, 2}) {
                const auto& nb = kNeighbours[k];
                if (!interior(i + nb.di, j + nb.dj)) continue;
                const int m = g.index(i + nb.di, j + nb.dj);
                rhs = rhs - offDiagonal(U[m], dU[m], lambda[c][k], nb.n, g.h, omega);
            }
            dU[c] = (1.0 / diag[c]) * rhs;
        }
    // backward sweep: east (k = 1) and north (k = 3)
    for (int j = g.n - 1; j >= 0; --j)
        for (int i = g.n - 1; i >= 0; --i) {
            const int c = g.index(i, j);
            Cons corr{};
            for (int k : {1, 3}) {
                const auto& nb = kNeighbours[k];
                if (!interior(i + nb.di, j + nb.dj)) continue;
                const int m = g.index(i + nb.di, j + nb.dj);
                corr = corr + offDiagonal(U[m], dU[m], lambda[c][k], nb.n, g.h, omega);
            }
            dU[c] = dU[c] - (1.0 / diag[c]) * corr;
        }
    int bad = 0;
    for (int j = 0; j < g.n; ++j)
        for (int i = 0; i < g.n; ++i) {
            const int c = g.index(i, j);
            if (!positiveUpdate(U[c], dU[c])) ++bad;
        }
    return bad;
}


#ifdef CFD2D_WITH_PETSC
// ---- Newton-Krylov with pseudo-transient continuation (PETSc) ---------------------------------
// Unknowns: the interior cell averages, 4 per cell, on a DMDA with a width-2 star stencil (the
// MUSCL stencil), so PETSc can color the Jacobian and compute it by finite differences of the
// FULL residual. Each pseudo step solves (I/dt - df/dU) dU = f(U) with f = -R/V once (SNES
// "ksponly"), i.e. one Newton step per pseudo time step; dt grows as dt0 * |f0| / |f| (SER).
struct NewtonContext {
    const Grid* g = nullptr;
    const std::vector<Cons>* Savg = nullptr;
    const Options* o = nullptr;
    std::vector<Cons> U, R;  // full arrays incl. the fixed exact ghost cells
    long evals = 0;
    long iter = 0;
    Real res = 0.0;
    std::FILE* hist = nullptr;
    std::chrono::steady_clock::time_point t0;
};

PetscErrorCode loadState(DM da, Vec X, NewtonContext& c) {
    const PetscScalar*** x;
    PetscFunctionBeginUser;
    PetscCall(DMDAVecGetArrayDOFRead(da, X, &x));
    for (int j = 0; j < c.g->n; ++j)
        for (int i = 0; i < c.g->n; ++i)
            c.U[c.g->index(i, j)] = Cons{x[j][i][0], x[j][i][1], x[j][i][2], x[j][i][3]};
    PetscCall(DMDAVecRestoreArrayDOFRead(da, X, &x));
    PetscFunctionReturn(PETSC_SUCCESS);
}

bool statesPositive(const NewtonContext& c) {
    for (int j = 0; j < c.g->n; ++j)
        for (int i = 0; i < c.g->n; ++i) {
            const Cons& U = c.U[c.g->index(i, j)];
            if (!(U.rho > 0) || !(gas.toPrimitive(U).p > 0)) return false;
        }
    return true;
}

// dU/dt = f(U) = -R(U) / V
PetscErrorCode newtonRhs(TS ts, PetscReal, Vec X, Vec F, void* ctx) {
    auto& c = *static_cast<NewtonContext*>(ctx);
    DM da;
    PetscScalar*** f;
    PetscFunctionBeginUser;
    PetscCall(TSGetDM(ts, &da));
    PetscCall(loadState(da, X, c));
    PetscCall(DMDAVecGetArrayDOF(da, F, &f));
    if (!statesPositive(c)) {  // let the step be rejected instead of evaluating sqrt of negatives
        for (int j = 0; j < c.g->n; ++j)
            for (int i = 0; i < c.g->n; ++i)
                for (int k = 0; k < 4; ++k) f[j][i][k] = 1e30;
    } else {
        computeResidual(*c.g, c.U, *c.Savg, c.R, *c.o);
        ++c.evals;
        const Real iv = 1.0 / c.g->volume();
        for (int j = 0; j < c.g->n; ++j)
            for (int i = 0; i < c.g->n; ++i) {
                const Cons& r = c.R[c.g->index(i, j)];
                f[j][i][0] = -iv * r.rho;
                f[j][i][1] = -iv * r.rhou;
                f[j][i][2] = -iv * r.rhov;
                f[j][i][3] = -iv * r.rhoE;
            }
    }
    PetscCall(DMDAVecRestoreArrayDOF(da, F, &f));
    PetscFunctionReturn(PETSC_SUCCESS);
}

// reject a pseudo step that made a density or pressure non-positive, retry with half the step
PetscErrorCode newtonVerify(TS ts, Vec X, void* ctx, PetscReal* newdt, PetscBool* accept) {
    auto& c = *static_cast<NewtonContext*>(ctx);
    DM da;
    PetscReal dt;
    PetscFunctionBeginUser;
    PetscCall(TSGetDM(ts, &da));
    PetscCall(loadState(da, X, c));
    PetscCall(TSGetTimeStep(ts, &dt));
    *accept = statesPositive(c) ? PETSC_TRUE : PETSC_FALSE;
    if (!*accept) *newdt = 0.5 * dt;
    else PetscCall(TSPseudoVerifyTimeStepDefault(ts, X, nullptr, newdt, accept));
    PetscFunctionReturn(PETSC_SUCCESS);
}

// same residual norm and stopping test as the RK4 / LU-SGS loop
PetscErrorCode newtonMonitor(TS ts, PetscInt step, PetscReal, Vec X, void* ctx) {
    auto& c = *static_cast<NewtonContext*>(ctx);
    DM da;
    PetscFunctionBeginUser;
    PetscCall(TSGetDM(ts, &da));
    PetscCall(loadState(da, X, c));
    computeResidual(*c.g, c.U, *c.Savg, c.R, *c.o);
    ++c.evals;
    c.res = residualNorm(*c.g, c.R);
    c.iter = step + 1;
    if (c.hist) {
        const Real sec = std::chrono::duration<Real>(std::chrono::steady_clock::now() - c.t0).count();
        std::fprintf(c.hist, "%ld,%.6e,%.6e,%ld\n", c.iter, c.res, sec, c.evals);
    }
    if (c.res < c.o->tol || !std::isfinite(c.res)) PetscCall(TSSetConvergedReason(ts, TS_CONVERGED_USER));
    PetscFunctionReturn(PETSC_SUCCESS);
}

void setDefaultOption(const char* name, const char* value) {
    PetscBool set = PETSC_FALSE;
    PetscOptionsHasName(nullptr, nullptr, name, &set);
    if (!set) PetscOptionsSetValue(nullptr, name, value);
}

PetscErrorCode runNewtonKrylov(const Grid& g, const std::vector<Cons>& Savg, std::vector<Cons>& U, const Options& o,
                               std::FILE* hist, long& iter, Real& res, long& evals) {
    PetscFunctionBeginUser;
    // defaults, overridable through PETSC_OPTIONS
    setDefaultOption("-snes_type", "ksponly");
    setDefaultOption("-snes_fd_color", nullptr);
    setDefaultOption("-ksp_type", "gmres");
    setDefaultOption("-ksp_gmres_restart", "60");
    setDefaultOption("-ksp_rtol", "1e-3");
    setDefaultOption("-ksp_max_it", "300");
    setDefaultOption("-pc_type", "ilu");
    setDefaultOption("-pc_factor_levels", "1");             // ILU(0) hit zero pivots at 128^2
    setDefaultOption("-pc_factor_shift_type", "nonzero");
    setDefaultOption("-ts_max_reject", "20");
    setDefaultOption("-ts_pseudo_increment_dt_from_initial_dt", nullptr);
    setDefaultOption("-ts_pseudo_increment", "1.0");

    DM da;
    PetscCall(DMDACreate2d(PETSC_COMM_SELF, DM_BOUNDARY_NONE, DM_BOUNDARY_NONE, DMDA_STENCIL_STAR, g.n, g.n, 1, 1, 4, 2,
                           nullptr, nullptr, &da));
    PetscCall(DMSetFromOptions(da));
    PetscCall(DMSetUp(da));

    NewtonContext c;
    c.g = &g;
    c.Savg = &Savg;
    c.o = &o;
    c.U = U;
    c.R.assign(U.size(), Cons{});
    c.hist = hist;
    c.t0 = std::chrono::steady_clock::now();

    Vec X;
    PetscCall(DMCreateGlobalVector(da, &X));
    {
        PetscScalar*** x;
        PetscCall(DMDAVecGetArrayDOF(da, X, &x));
        for (int j = 0; j < g.n; ++j)
            for (int i = 0; i < g.n; ++i) {
                const Cons& u = U[g.index(i, j)];
                x[j][i][0] = u.rho; x[j][i][1] = u.rhou; x[j][i][2] = u.rhov; x[j][i][3] = u.rhoE;
            }
        PetscCall(DMDAVecRestoreArrayDOF(da, X, &x));
    }

    // initial pseudo time step from the CFL number (global, like the explicit stability limit)
    Real dt0 = 1e300;
    for (int j = 0; j < g.n; ++j)
        for (int i = 0; i < g.n; ++i) dt0 = std::min(dt0, localTimeStep(g, U[g.index(i, j)], o.cfl));

    TS ts;
    PetscCall(TSCreate(PETSC_COMM_SELF, &ts));
    PetscCall(TSSetDM(ts, da));
    PetscCall(TSSetProblemType(ts, TS_NONLINEAR));
    PetscCall(TSSetType(ts, TSPSEUDO));
    PetscCall(TSSetRHSFunction(ts, nullptr, newtonRhs, &c));
    PetscCall(TSPseudoSetVerifyTimeStep(ts, newtonVerify, &c));
    PetscCall(TSSetTimeStep(ts, dt0));
    PetscCall(TSSetMaxSteps(ts, o.maxIter));
    PetscCall(TSSetMaxTime(ts, 1e300));
    PetscCall(TSSetExactFinalTime(ts, TS_EXACTFINALTIME_STEPOVER));
    PetscCall(TSMonitorSet(ts, newtonMonitor, &c, nullptr));
    PetscCall(TSSetFromOptions(ts));
    PetscCall(TSSolve(ts, X));

    PetscCall(loadState(da, X, c));
    U = c.U;
    iter = c.iter;
    res = c.res;
    evals = c.evals;
    PetscCall(TSDestroy(&ts));
    PetscCall(VecDestroy(&X));
    PetscCall(DMDestroy(&da));
    PetscFunctionReturn(PETSC_SUCCESS);
}
#endif

[[noreturn]] void usage(const char* prog) {
    std::fprintf(stderr,
                 "usage: %s N [--scheme first|muscl] [--limiter none|minmod|vanalbada|venkat]\n"
                 "          [--vars primitive|characteristic] [--venkat-k K] [--integrator rk4|lusgs]\n"
                 "          [--dt local|global] [--lusgs-omega W] [--init exact|uniform] [--history FILE]\n"
                 "          [--tol T] [--max-iter K] [--cfl C] [--truncation]\n",
                 prog);
    std::exit(1);
}

Options parse(int argc, char** argv) {
    if (argc < 2) usage(argv[0]);
    Options o;
    o.n = std::atoi(argv[1]);
    for (int a = 2; a < argc; ++a) {
        const std::string s = argv[a];
        const bool hasValue = a + 1 < argc;
        if (s == "--scheme" && hasValue) {
            const std::string v = argv[++a];
            if (v == "first") o.muscl = false;
            else if (v == "muscl") o.muscl = true;
            else usage(argv[0]);
        } else if (s == "--limiter" && hasValue) {
            const std::string v = argv[++a];
            if (v == "none") o.recon.limiter = rc::Limiter::None;
            else if (v == "minmod") o.recon.limiter = rc::Limiter::Minmod;
            else if (v == "vanalbada") o.recon.limiter = rc::Limiter::VanAlbada;
            else if (v == "venkat") o.recon.limiter = rc::Limiter::Venkatakrishnan;
            else usage(argv[0]);
        } else if (s == "--vars" && hasValue) {
            const std::string v = argv[++a];
            if (v == "primitive") o.recon.variables = rc::Variables::Primitive;
            else if (v == "characteristic") o.recon.variables = rc::Variables::Characteristic;
            else usage(argv[0]);
        } else if (s == "--venkat-k" && hasValue) o.recon.venkatK = std::atof(argv[++a]);
        else if (s == "--tol" && hasValue) o.tol = std::atof(argv[++a]);
        else if (s == "--max-iter" && hasValue) o.maxIter = std::atol(argv[++a]);
        else if (s == "--cfl" && hasValue) o.cfl = std::atof(argv[++a]);
        else if (s == "--truncation") o.truncationOnly = true;
        else if (s == "--integrator" && hasValue) {
            const std::string v = argv[++a];
            if (v == "rk4") o.lusgs = false;
            else if (v == "lusgs") o.lusgs = true;
            else if (v == "newton") {
#ifdef CFD2D_WITH_PETSC
                o.newton = true;
#else
                std::fprintf(stderr, "--integrator newton needs a build with -DCFD2D_WITH_PETSC=ON\n");
                std::exit(1);
#endif
            }
            else usage(argv[0]);
        } else if (s == "--dt" && hasValue) {
            const std::string v = argv[++a];
            if (v == "local") o.globalDt = false;
            else if (v == "global") o.globalDt = true;
            else usage(argv[0]);
        } else if (s == "--init" && hasValue) {
            const std::string v = argv[++a];
            if (v == "exact") o.uniformStart = false;
            else if (v == "uniform") o.uniformStart = true;
            else usage(argv[0]);
        } else if (s == "--lusgs-omega" && hasValue) o.omega = std::atof(argv[++a]);
        else if (s == "--history" && hasValue) o.history = argv[++a];
        else if (s == "--dump" && hasValue) o.dump = argv[++a];
        else usage(argv[0]);
    }
    return o;
}

} // namespace

int main(int argc, char** argv) {
    const Options opt = parse(argc, argv);
    const Grid g(opt.n);

    // exact cell averages (interior + ghosts) and source averages
    std::vector<Cons> Uexact(g.size()), Savg(g.size()), U(g.size()), R(g.size());
    for (int j = -kGhost; j < g.n + kGhost; ++j)
        for (int i = -kGhost; i < g.n + kGhost; ++i) {
            const int c = g.index(i, j);
            Uexact[c] = cellAverage(g, i, j, exactConservative);
            Savg[c] = cellAverage(g, i, j, sourceTerm);
        }
    U = Uexact;  // ghosts stay exact (Dirichlet)
    if (opt.uniformStart) {  // interior starts from the mean manufactured state
        const Cons Ubar = gas.toConservative(Prim{1.0, 0.4, 0.3, 1.0 / gas.gamma});
        for (int j = 0; j < g.n; ++j)
            for (int i = 0; i < g.n; ++i) U[g.index(i, j)] = Ubar;
    }

    long iter = 0;
    Real res = 0.0;
    std::vector<Cons> error(g.size());

    if (opt.truncationOnly) {
        computeResidual(g, Uexact, Savg, R, opt);
        res = residualNorm(g, R);
        for (int c = 0; c < g.size(); ++c) error[c] = (1.0 / g.volume()) * R[c];
    } else {
        std::FILE* hist = opt.history.empty() ? nullptr : std::fopen(opt.history.c_str(), "w");
        if (hist) std::fprintf(hist, "iteration,residual,wall_seconds,residual_evaluations\n");
        const auto t0 = std::chrono::steady_clock::now();
        long evals = 0;

#ifdef CFD2D_WITH_PETSC
        long nkIterations = 0;
        if (opt.newton) {
            if (PetscInitializeNoArguments() != PETSC_SUCCESS) return 3;
            if (runNewtonKrylov(g, Savg, U, opt, hist, nkIterations, res, evals) != PETSC_SUCCESS) return 3;
            PetscFinalize();
        }
#endif
        const Real alpha[4] = {0.25, 1.0 / 3.0, 0.5, 1.0};
        std::vector<Cons> U0(g.size()), dU(g.size());
        std::vector<Real> dt(g.size(), 0.0), diag(g.size(), 0.0);
        std::vector<std::array<Real, 4>> lambda(g.size());
        for (iter = opt.newton ? opt.maxIter + 1 : 1; iter <= opt.maxIter; ++iter) {  // skipped for Newton
            computeTimeSteps(g, U, opt, dt);
            computeResidual(g, U, Savg, R, opt);
            ++evals;
            res = residualNorm(g, R);
            if (hist) {
                const Real sec = std::chrono::duration<Real>(std::chrono::steady_clock::now() - t0).count();
                std::fprintf(hist, "%ld,%.6e,%.6e,%ld\n", iter, res, sec, evals);
            }
            if (!std::isfinite(res)) { std::fprintf(stderr, "diverged at iteration %ld\n", iter); return 2; }
            if (res < opt.tol) break;

            if (opt.lusgs) {
                const int bad = lusgsUpdate(g, U, R, dt, opt.omega, dU, diag, lambda);
                if (bad > 0) std::fprintf(stderr, "iteration %ld: %d cells kept their old state (non-positive update)\n", iter, bad);
            } else {
                U0 = U;
                for (int stage = 0; stage < 4; ++stage) {
                    if (stage > 0) { computeResidual(g, U, Savg, R, opt); ++evals; }
                    for (int j = 0; j < g.n; ++j)
                        for (int i = 0; i < g.n; ++i) {
                            const int c = g.index(i, j);
                            U[c] = U0[c] - (alpha[stage] * dt[c] / g.volume()) * R[c];
                        }
                }
            }
        }
        if (hist) std::fclose(hist);
#ifdef CFD2D_WITH_PETSC
        if (opt.newton) iter = nkIterations;
#endif
        if (res >= opt.tol)
            std::fprintf(stderr, "warning: N=%d not converged, residual %.3e after %ld iterations\n", g.n, res,
                         opt.maxIter);
        for (int c = 0; c < g.size(); ++c) error[c] = U[c] - Uexact[c];
        if (!opt.dump.empty()) {  // for bit-level comparisons between code versions
            std::FILE* f = std::fopen(opt.dump.c_str(), "w");
            for (int j = 0; j < g.n; ++j)
                for (int i = 0; i < g.n; ++i) {
                    const Cons& u = U[g.index(i, j)];
                    std::fprintf(f, "%.17e %.17e %.17e %.17e\n", u.rho, u.rhou, u.rhov, u.rhoE);
                }
            std::fclose(f);
        }
    }

    // error norms over interior cells (uniform cells, so plain means)
    const char* names[4] = {"rho", "rhou", "rhov", "rhoE"};
    for (int k = 0; k < 4; ++k) {
        Real l1 = 0, l2 = 0, linf = 0;
        for (int j = 0; j < g.n; ++j)
            for (int i = 0; i < g.n; ++i) {
                const Real e = std::fabs(components(error[g.index(i, j)])[k]);
                l1 += e;
                l2 += e * e;
                linf = std::max(linf, e);
            }
        const Real cells = static_cast<Real>(g.n) * g.n;
        std::printf("%d,%.10e,%ld,%.3e,%s,%.10e,%.10e,%.10e\n", g.n, g.h, iter, res, names[k], l1 / cells,
                    std::sqrt(l2 / cells), linf);
    }
    return 0;
}

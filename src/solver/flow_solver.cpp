#include "solver/flow_solver.hpp"

#include "core/small_matrix.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

namespace cfd2d::solver {

using reconstruction::Vec4;

namespace {

bool positiveUpdate(Cons& U, Cons dU, const GasModel& gas) {
    for (int tries = 0; tries < 8; ++tries) {  // halve the update at most 8 times (1/256)
        const Cons trial = U + dU;
        if (trial.rho > 0.0 && gas.toPrimitive(trial).p > 0.0) {
            U = trial;
            return true;
        }
        dU = 0.5 * dU;
    }
    return false;
}

Prim average(const Prim& a, const Prim& b) {
    return {0.5 * (a.rho + b.rho), 0.5 * (a.u + b.u), 0.5 * (a.v + b.v), 0.5 * (a.p + b.p)};
}

Vec2 unit(Vec2 a) { return (1.0 / norm(a)) * a; }

// Impermeable wall: only the wall pressure acts, F = (0, p_w S, p_w u_w . S). p_w solves the reflection
// Riemann problem of the interior face state Wi (linear acoustic for compression, isentropic for
// expansion). A ghost-cell Roe flux would also pass mass and energy ~ (p_ghost - p_interior) / 2a
// through the wall. interiorRight: the interior cell is on the right of the face (S points into it).
Cons wallFlux(const Prim& Wi, Vec2 S, Vec2 uw, bool interiorRight, const GasModel& gas, Real& pw) {
    const Real dS = norm(S);
    const Vec2 n = (1.0 / dS) * S;
    const Real qOut = (interiorRight ? -1.0 : 1.0) * ((Wi.u - uw.x) * n.x + (Wi.v - uw.y) * n.y);  // towards the wall
    const Real a = gas.soundSpeed(Wi);
    const Real g = gas.gamma;
    pw = qOut >= 0.0 ? Wi.p + Wi.rho * a * qOut
                     : Wi.p * std::pow(std::fmax(1.0 + 0.5 * (g - 1.0) * qOut / a, 0.0), 2.0 * g / (g - 1.0));
    return {0.0, pw * S.x, pw * S.y, pw * (uw.x * S.x + uw.y * S.y)};
}

}  // namespace

FlowSolver::FlowSolver(mesh::StructuredMesh mesh, bc::Conditions bcs, GasModel gas, viscous::Model visc, Options opt)
    : mesh_(std::move(mesh)), bcs_(std::move(bcs)), gas_(gas), visc_(visc), opt_(opt) {
    bc::validate(mesh_, bcs_);
    closed_ = bc::isClosed(bcs_);
    // C-grid wake cut: ghost cells are the cells across the cut (geometry included, so that face
    // gradients and distances see the real neighbour)
    ghostPartner_.assign(mesh_.cellCount(), -1);
    for (const auto& seg : bcs_.segments) {
        if (seg.type != bc::Type::Cut) continue;
        const int end = seg.end < 0 ? bc::sideLength(mesh_, seg.side) : seg.end;
        for (int k = seg.begin; k < end; ++k)
            for (int layer = 0; layer < mesh::kGhost; ++layer) {
                const int g = bc::ghostCell(mesh_, seg.side, k, layer), p = bc::cutPartner(mesh_, seg.side, k, layer);
                ghostPartner_[g] = p;
                mesh_.centroid[g] = mesh_.centroid[p];
                mesh_.volume[g] = mesh_.volume[p];
            }
    }
    visc_.gamma = gas_.gamma;
    const int n = mesh_.cellCount();
    U_.assign(n, Cons{});
    R_.assign(n, Cons{});
    dU_.assign(n, Cons{});
    W_.assign(n, Prim{});
    slopeI_.assign(n, Vec4{});
    slopeJ_.assign(n, Vec4{});
    grad_.assign(n, viscous::Gradient{});
    dt_.assign(n, 0.0);
    diag_.assign(n, 0.0);
    lambda_.assign(n, {});
    lambdaV_.assign(n, {});
    Fi_.assign((mesh_.ni + 1) * mesh_.nj, Cons{});
    Fj_.assign(mesh_.ni * (mesh_.nj + 1), Cons{});
    wallI_.assign(Fi_.size(), 0);
    wallJ_.assign(Fj_.size(), 0);
    wallVelI_.assign(Fi_.size(), Vec2{});
    wallVelJ_.assign(Fj_.size(), Vec2{});
    wallPI_.assign(Fi_.size(), 0.0);
    wallPJ_.assign(Fj_.size(), 0.0);
    const auto& m = mesh_;
    for (const auto& seg : bcs_.segments) {
        if (!bc::isWall(seg.type)) continue;
        const int end = seg.end < 0 ? bc::sideLength(m, seg.side) : seg.end;
        for (int k = seg.begin; k < end; ++k) {
            const Vec2 uw = seg.type == bc::Type::NoSlipWall ? bc::wallVelocity(seg, bc::faceCentre(m, seg.side, k)) : Vec2{};
            int f = -1;
            bool iSide = true;
            switch (seg.side) {
                case bc::Side::IMin: f = m.iface(0, k); break;
                case bc::Side::IMax: f = m.iface(m.ni, k); break;
                case bc::Side::JMin: f = m.jface(k, 0); iSide = false; break;
                case bc::Side::JMax: f = m.jface(k, m.nj); iSide = false; break;
            }
            // 1: adiabatic no-slip, 2: isothermal no-slip, 3: slip wall (frictionless, adiabatic)
            (iSide ? wallI_ : wallJ_)[f] = seg.type == bc::Type::SlipWall ? 3 : seg.wallTemperature > 0.0 ? 2 : 1;
            (iSide ? wallVelI_ : wallVelJ_)[f] = uw;
        }
    }
    if (opt_.turbulence) {
        if (!visc_.enabled()) throw std::runtime_error("solver: turbulence needs a viscous flow (reynolds)");
        if (opt_.multigridLevels > 1 && opt_.integrator == Integrator::Newton)
            throw std::runtime_error("solver: turbulence with integrator = newton does not combine with multigrid");
        initTurbulence();
    }
    if (opt_.physicalDt > 0.0 && opt_.multigridLevels > 1)
        throw std::runtime_error("solver: dual time stepping does not combine with multigrid yet");
    fi_ = mesh::coarseningFactor(mesh_.ni);
    fj_ = mesh::coarseningFactor(mesh_.nj);
    if (opt_.multigridLevels > 1 && fi_ * fj_ > 1 && bc::canCoarsen(bcs_, fi_, fj_)) {
        Options co = opt_;
        co.muscl = false;  // coarse levels: first-order residual
        co.firstOrderIterations = 0;
        co.turbulence = false;  // nu~ is solved on the finest grid only
        co.multigridLevels = opt_.multigridLevels - 1;
        coarse_ = std::make_unique<FlowSolver>(mesh::coarsen(mesh_, fi_, fj_), bc::coarsen(bcs_, fi_, fj_), gas_, visc, co);
    }
}

void FlowSolver::initialize(const Prim& W) {
    initialize([&](Vec2) { return W; });
}

void FlowSolver::initialize(const std::function<Prim(Vec2)>& W) {
    for (int j = 0; j < mesh_.nj; ++j)
        for (int i = 0; i < mesh_.ni; ++i) {
            const int c = mesh_.cell(i, j);
            U_[c] = gas_.toConservative(W(mesh_.centroid[c]));
        }
    iter_ = 0;
    timeLevels_ = 0;
    time_ = 0.0;
    timeStep_ = 0;
    referenceResidual_ = referenceTurb_ = -1.0;
    newtonCfl_ = 0.0;
    newtonResidualPrev_ = 0.0;
    if (opt_.turbulence) {
        // nu~ = nuTildeFarfield nu_inf everywhere; mu_t of the initial state
        for (int j = 0; j < mesh_.nj; ++j)
            for (int i = 0; i < mesh_.ni; ++i) nut_[mesh_.cell(i, j)] = opt_.nuTildeFarfield * nuInf_;
        primitivesAndGhosts(U_);
        turbulenceGhosts();
        updateEddyViscosity();
    }
    freeze_ = Freeze::Off;
    freezeResidualMax_ = 0.0;
    freezeResidualBest_ = 0.0;
    freezeSinceBest_ = 0;
    massTarget_ = totalMass();
}

void FlowSolver::interpolateFrom(const FlowSolver& C, int fi, int fj) {
    // bilinear in index space (3/4 own coarse cell, 1/4 the nearer neighbour), primitive variables. Ghost
    // cells take part in j and i, so that wall values (u = 0, nu~ = 0) and a wake cut are respected.
    const auto& m = mesh_;
    const auto& mc = C.mesh_;
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int I = i / fi, J = j / fj;
            const int In = fi == 1 ? I : I + (i % 2 == 0 ? -1 : 1), Jn = fj == 1 ? J : J + (j % 2 == 0 ? -1 : 1);
            // corner ghosts are not set: the diagonal neighbour is clamped to the interior in i
            const int Id = std::clamp(In, 0, mc.ni - 1);
            const int k[4] = {mc.cell(I, J), mc.cell(In, J), mc.cell(I, Jn), mc.cell(Id, Jn)};
            const Real w[4] = {0.5625, 0.1875, 0.1875, 0.0625};
            Prim P{0.0, 0.0, 0.0, 0.0};
            Real nt = 0.0;
            for (int q = 0; q < 4; ++q) {
                const Prim& W = C.W_[k[q]];
                P.rho += w[q] * W.rho;
                P.u += w[q] * W.u;
                P.v += w[q] * W.v;
                P.p += w[q] * W.p;
                if (opt_.turbulence) nt += w[q] * C.nut_[k[q]];
            }
            const int c = m.cell(i, j);
            U_[c] = gas_.toConservative(P);
            if (opt_.turbulence) nut_[c] = nt;
        }
}

void FlowSolver::startFromCoarseGrids(int levels, Real relTol, long maxIter,
                                      const std::function<void(const FlowSolver&, long)>& onLevel) {
    if (levels <= 0) return;
    if (!source_.empty()) throw std::runtime_error("solver: grid sequencing does not support a cell source");
    const int fi = mesh::coarseningFactor(mesh_.ni), fj = mesh::coarseningFactor(mesh_.nj);
    if (fi * fj == 1 || !bc::canCoarsen(bcs_, fi, fj))
        throw std::runtime_error("solver: grid_sequence: the grid or its boundary segments cannot be coarsened this often");
    const Real ref = computeResidual();
    const Real refT = opt_.turbulence && opt_.integrator == Integrator::Newton ? saRms() : -1.0;
    FlowSolver C(mesh::coarsen(mesh_, fi, fj), bc::coarsen(bcs_, fi, fj), gas_, visc_, opt_);
    C.initialize(gas_.toPrimitive(U_[mesh_.cell(0, 0)]));
    C.startFromCoarseGrids(levels - 1, relTol, maxIter, onLevel);
    const long n = C.run(maxIter, relTol);
    if (onLevel) onLevel(C, n);
    interpolateFrom(C, fi, fj);
    bcs_.vortex = C.bcs_.vortex;
    if (opt_.turbulence) {
        primitivesAndGhosts(U_);
        turbulenceGhosts();
        updateEddyViscosity();
    }
    // SER raises the CFL only as fast as the residual falls, and an interpolated state starts with a small
    // residual already: start from the CFL that SER would have reached at this residual
    if (opt_.integrator == Integrator::Newton) {
        const Real res = computeResidual();
        if (res > 0.0) newtonCfl_ = std::clamp(opt_.cflStart * ref / res, opt_.cflStart, std::max(opt_.cflStart, opt_.newtonCflMax));
    }
    referenceResidual_ = ref;
    referenceTurb_ = refT;
}

Real FlowSolver::totalMass() const {
    Real m = 0.0;
    for (int j = 0; j < mesh_.nj; ++j)
        for (int i = 0; i < mesh_.ni; ++i) {
            const int c = mesh_.cell(i, j);
            m += mesh_.volume[c] * U_[c].rho;
        }
    return m;
}

Vec2 FlowSolver::cellDirection(int i, int j, int dir) const {
    const auto& m = mesh_;
    if (dir == 0) {
        const int jj = std::clamp(j, 0, m.nj - 1);
        const int a = std::clamp(i, 0, m.ni), b = std::clamp(i + 1, 0, m.ni);
        return unit(m.Si[m.iface(a, jj)] + m.Si[m.iface(b, jj)]);
    }
    const int ii = std::clamp(i, 0, m.ni - 1);
    const int a = std::clamp(j, 0, m.nj), b = std::clamp(j + 1, 0, m.nj);
    return unit(m.Sj[m.jface(ii, a)] + m.Sj[m.jface(ii, b)]);
}

void FlowSolver::primitivesAndGhosts(const std::vector<Cons>& U) {
    const auto& m = mesh_;
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            W_[c] = gas_.toPrimitive(U[c]);
        }
    bc::apply(m, bcs_, gas_, W_);
}

void FlowSolver::computeGradients() {
    const auto& m = mesh_;
    const Real g = gas_.gamma;
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            viscous::Gradient sum{};
            auto add = [&](int nb, Vec2 S) {  // S points out of c
                const Prim& a = W_[c];
                const Prim& b = W_[nb];
                const Real uf = 0.5 * (a.u + b.u), vf = 0.5 * (a.v + b.v);
                const Real Tf = 0.5 * (viscous::temperature(a, g) + viscous::temperature(b, g));
                sum.u = sum.u + uf * S;
                sum.v = sum.v + vf * S;
                sum.T = sum.T + Tf * S;
            };
            add(m.cell(i - 1, j), -m.Si[m.iface(i, j)]);
            add(m.cell(i + 1, j), m.Si[m.iface(i + 1, j)]);
            add(m.cell(i, j - 1), -m.Sj[m.jface(i, j)]);
            add(m.cell(i, j + 1), m.Sj[m.jface(i, j + 1)]);
            const Real inv = 1.0 / m.volume[c];
            grad_[c] = {inv * sum.u, inv * sum.v, inv * sum.T};
        }
    // first ghost layer: gradient of the cell on the other side (periodic) or of the adjacent cell
    for (int j = 0; j < m.nj; ++j) {
        grad_[m.cell(-1, j)] = grad_[m.cell(m.periodicI ? m.ni - 1 : 0, j)];
        grad_[m.cell(m.ni, j)] = grad_[m.cell(m.periodicI ? 0 : m.ni - 1, j)];
    }
    for (int i = 0; i < m.ni; ++i) {
        const int lo = m.cell(i, -1), hi = m.cell(i, m.nj);
        grad_[lo] = grad_[ghostPartner_[lo] >= 0 ? ghostPartner_[lo] : m.cell(i, 0)];
        grad_[hi] = grad_[ghostPartner_[hi] >= 0 ? ghostPartner_[hi] : m.cell(i, m.nj - 1)];
    }
}

void FlowSolver::residual(const std::vector<Cons>& U, std::vector<Cons>& R, bool firstOrder) {
    ++evals_;
    const auto& m = mesh_;
    primitivesAndGhosts(U);
    if (opt_.turbulence) {
        // mu_t of this state (nu~ from nut_, which Newton perturbs together with U)
        turbulenceGhosts();
        updateEddyViscosity();
    }
    const bool muscl = opt_.muscl && !firstOrder;

    if (muscl) {
        reconstruction::MusclOptions central = opt_.recon;
        central.limiter = reconstruction::Limiter::None;
        const bool record = freeze_ == Freeze::Record, frozen = freeze_ == Freeze::Frozen;
        if (record) {
            phiI_.assign(m.cellCount(), Vec4{1, 1, 1, 1});
            phiJ_.assign(m.cellCount(), Vec4{1, 1, 1, 1});
        }
        // limited slope, or (frozen) phi * central slope; record: phi = limited / central, in [0, 2]
        auto slope = [&](const Prim& Wm, const Prim& W, const Prim& Wp, Vec2 n, Real h, Vec4& phi) {
            if (frozen) {
                Vec4 sc = reconstruction::cellSlope(Wm, W, Wp, n, h, gas_, central);
                for (int q = 0; q < 4; ++q) sc[q] *= phi[q];
                return sc;
            }
            const Vec4 s = reconstruction::cellSlope(Wm, W, Wp, n, h, gas_, opt_.recon);
            if (record) {
                const Vec4 sc = reconstruction::cellSlope(Wm, W, Wp, n, h, gas_, central);
                const Real scale[4] = {W.rho, std::sqrt(gas_.gamma * W.p / W.rho), std::sqrt(gas_.gamma * W.p / W.rho), W.p};
                for (int q = 0; q < 4; ++q)
                    phi[q] = std::fabs(sc[q]) > 1e-12 * scale[q] ? std::clamp(s[q] / sc[q], 0.0, 2.0) : 1.0;
            }
            return s;
        };
        static Vec4 unused;
        for (int j = 0; j < m.nj; ++j)
            for (int i = -1; i <= m.ni; ++i) {
                const int c = m.cell(i, j);
                slopeI_[c] = slope(W_[m.cell(i - 1, j)], W_[c], W_[m.cell(i + 1, j)], cellDirection(i, j, 0),
                                   std::sqrt(m.volume[c]), record || frozen ? phiI_[c] : unused);
            }
        for (int j = -1; j <= m.nj; ++j)
            for (int i = 0; i < m.ni; ++i) {
                const int c = m.cell(i, j);
                slopeJ_[c] = slope(W_[m.cell(i, j - 1)], W_[c], W_[m.cell(i, j + 1)], cellDirection(i, j, 1),
                                   std::sqrt(m.volume[c]), record || frozen ? phiJ_[c] : unused);
            }
        if (record) freeze_ = Freeze::Frozen;
    }
    if (visc_.enabled()) computeGradients();
    if (opt_.turbulence && opt_.integrator == Integrator::Newton) saResidual();  // strongly coupled

    // interiorRight: the interior cell is on the right of the face (wall on a min side)
    auto faceFlux = [&](int L, int Rc, const Vec4& sL, const Vec4& sR, Vec2 S, char wall, Vec2 uw, bool interiorRight,
                        Real& pWall) {
        reconstruction::FaceStates st = muscl ? reconstruction::faceStatesFromSlopes(W_[L], sL, W_[Rc], sR)
                                              : reconstruction::FaceStates{W_[L], W_[Rc]};
        Cons F;
        if (wall) {
            F = wallFlux(interiorRight ? st.right : st.left, S, uw, interiorRight, gas_, pWall);
        } else {
            switch (opt_.flux) {
                case FluxScheme::Roe: F = flux::roeFlux(st.left, st.right, S, gas_, opt_.roe); break;
                case FluxScheme::HLLC: F = flux::hllcFlux(st.left, st.right, S, gas_); break;
                case FluxScheme::AusmUp: F = flux::ausmUpFlux(st.left, st.right, S, gas_, opt_.ausm); break;
            }
        }
        if (visc_.enabled()) {
            const auto gf = viscous::faceGradient(W_[L], W_[Rc], grad_[L], grad_[Rc], m.centroid[L], m.centroid[Rc], gas_.gamma);
            Cons Fv = viscous::viscousFlux(W_[L], W_[Rc], gf, S, visc_, (wall == 1 || wall == 2) ? 0.0 : muTFace(L, Rc));
            if (wall == 1) {
                // adiabatic wall: no heat flux. The face gradient of T on a skewed wall face picks up
                // tangential components even though the ghost T equals the interior T.
                const Real uf = 0.5 * (W_[L].u + W_[Rc].u), vf = 0.5 * (W_[L].v + W_[Rc].v);
                Fv.rhoE = Fv.rhou * uf + Fv.rhov * vf;
            } else if (wall == 3) {
                // slip wall in a viscous flow: frictionless (normal stress only) and adiabatic; the face
                // velocity is tangential, so the wall does no work
                const Real nx = S.x / norm(S), ny = S.y / norm(S);
                const Real fn = Fv.rhou * nx + Fv.rhov * ny;
                Fv = {0.0, fn * nx, fn * ny, 0.0};
            }
            F = F - Fv;
        }
        return F;
    };
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i <= m.ni; ++i) {
            const int L = m.cell(i - 1, j), Rc = m.cell(i, j);
            const int f = m.iface(i, j);
            Fi_[f] = faceFlux(L, Rc, slopeI_[L], slopeI_[Rc], m.Si[f], wallI_[f], wallVelI_[f], i == 0, wallPI_[f]);
        }
    for (int j = 0; j <= m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int L = m.cell(i, j - 1), Rc = m.cell(i, j);
            const int f = m.jface(i, j);
            Fj_[f] = faceFlux(L, Rc, slopeJ_[L], slopeJ_[Rc], m.Sj[f], wallJ_[f], wallVelJ_[f], j == 0, wallPJ_[f]);
        }
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            Cons r = Fi_[m.iface(i + 1, j)] - Fi_[m.iface(i, j)] + Fj_[m.jface(i, j + 1)] - Fj_[m.jface(i, j)];
            if (!source_.empty()) r = r - m.volume[c] * source_[c];
            if (opt_.bodyForce.x != 0.0 || opt_.bodyForce.y != 0.0) {
                const Vec2 f = opt_.bodyForce;
                const Prim& W = W_[c];
                r = r - m.volume[c] * Cons{0.0, f.x, f.y, f.x * W.u + f.y * W.v};
            }
            if (!forcing_.empty()) r = r + forcing_[c];
            if (dualTime()) r = r + (m.volume[c] / opt_.physicalDt) * timeDerivative(U[c], Un_[c], Unm1_[c]);
            R[c] = r;
        }
}

Real FlowSolver::rms(const std::vector<Cons>& R) const {
    Real s = 0.0;
    for (int j = 0; j < mesh_.nj; ++j)
        for (int i = 0; i < mesh_.ni; ++i) {
            const int c = mesh_.cell(i, j);
            const Real r = R[c].rho / mesh_.volume[c];
            s += r * r;
        }
    return std::sqrt(s / (static_cast<Real>(mesh_.ni) * mesh_.nj));
}

Real FlowSolver::computeResidual() {
    residual(U_, R_, iter_ < opt_.firstOrderIterations);
    return rms(R_);
}

void FlowSolver::localTimeStep(Real cfl) {
    const auto& m = mesh_;
    lastCfl_ = cfl;
    const Real visFactor = std::max(4.0 / 3.0, gas_.gamma / visc_.prandtl);
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            const Prim& W = W_[c];
            const Real a = gas_.soundSpeed(W);
            const Vec2 Si = 0.5 * (m.Si[m.iface(i, j)] + m.Si[m.iface(i + 1, j)]);
            const Vec2 Sj = 0.5 * (m.Sj[m.jface(i, j)] + m.Sj[m.jface(i, j + 1)]);
            const Real lc = std::fabs(W.u * Si.x + W.v * Si.y) + a * norm(Si) + std::fabs(W.u * Sj.x + W.v * Sj.y) + a * norm(Sj);
            Real lv = 0.0;
            if (visc_.enabled()) {
                const Real mu = visc_.viscosity(viscous::temperature(W, gas_.gamma)) + (muT_.empty() ? 0.0 : muT_[c]);
                lv = visFactor * mu / W.rho * (dot(Si, Si) + dot(Sj, Sj)) / m.volume[c];
            }
            dt_[c] = cfl * m.volume[c] / (lc + 4.0 * lv);
        }
}

void FlowSolver::implicitSolve(const std::vector<Cons>& rhsIn, std::vector<Cons>& x, bool lineImplicit, bool linear,
                               bool prepare) {
    const auto& m = mesh_;
    const Real omega = opt_.lusgsOmega;
    const Real visFactor = std::max(4.0 / 3.0, gas_.gamma / visc_.prandtl);
    // neighbours: 0 = (i-1), 1 = (i+1), 2 = (j-1), 3 = (j+1); area vector out of the cell
    auto area = [&](int i, int j, int k) -> Vec2 {
        switch (k) {
            case 0: return -m.Si[m.iface(i, j)];
            case 1: return m.Si[m.iface(i + 1, j)];
            case 2: return -m.Sj[m.jface(i, j)];
            default: return m.Sj[m.jface(i, j + 1)];
        }
    };
    const int di[4] = {-1, 1, 0, 0}, dj[4] = {0, 0, -1, 1};
    for (int j = 0; prepare && j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            Real sum = 0.0, sumV = 0.0;
            for (int k = 0; k < 4; ++k) {
                const Vec2 S = area(i, j, k);
                const Prim f = average(W_[c], W_[m.cell(i + di[k], j + dj[k])]);
                lambda_[c][k] = std::fabs(f.u * S.x + f.v * S.y) + gas_.soundSpeed(f) * norm(S);
                lambdaV_[c][k] = 0.0;
                if (visc_.enabled()) {
                    const Real mu = visc_.viscosity(viscous::temperature(f, gas_.gamma)) + muTFace(c, m.cell(i + di[k], j + dj[k]));
                    lambdaV_[c][k] = visFactor * mu / f.rho * dot(S, S) / m.volume[c];
                }
                sum += lambda_[c][k];
                sumV += lambdaV_[c][k];
            }
            diag_[c] = m.volume[c] / dt_[c] + timeDiagonal(c) + 0.5 * omega * sum + sumV;
        }
    // off-diagonal block times dU of interior neighbour nb, seen from cell c through face k
    // linear: A(U_nb) x_nb (a fixed linear operator, for use as a Krylov preconditioner); otherwise the flux
    // difference F(U_nb + x_nb) - F(U_nb) of matrix-free LU-SGS
    auto offDiagonal = [&](int c, int k, int nb, Vec2 S) {
        const Prim Wn = gas_.toPrimitive(U_[nb]);
        Cons dF;
        if (linear) {
            const auto A = flux::fluxJacobian(Wn, S, gas_);
            const Real v[4] = {x[nb].rho, x[nb].rhou, x[nb].rhov, x[nb].rhoE};
            Real y[4] = {0, 0, 0, 0};
            for (int r = 0; r < 4; ++r)
                for (int q = 0; q < 4; ++q) y[r] += A[r][q] * v[q];
            dF = {y[0], y[1], y[2], y[3]};
        } else {
            const Prim Wp = gas_.toPrimitive(U_[nb] + x[nb]);
            dF = flux::physicalFlux(Wp, S, gas_) - flux::physicalFlux(Wn, S, gas_);
        }
        return 0.5 * (dF - (omega * lambda_[c][k]) * x[nb]) - lambdaV_[c][k] * x[nb];
    };
    x.assign(rhsIn.size(), Cons{});
    if (!lineImplicit) {
        for (int j = 0; j < m.nj; ++j)
            for (int i = 0; i < m.ni; ++i) {
                const int c = m.cell(i, j);
                Cons rhs = rhsIn[c];
                for (int k : {0, 2}) {
                    if (!m.interior(i + di[k], j + dj[k])) continue;
                    rhs = rhs - offDiagonal(c, k, m.cell(i + di[k], j + dj[k]), area(i, j, k));
                }
                x[c] = (1.0 / diag_[c]) * rhs;
            }
        for (int j = m.nj - 1; j >= 0; --j)
            for (int i = m.ni - 1; i >= 0; --i) {
                const int c = m.cell(i, j);
                Cons corr{};
                for (int k : {1, 3}) {
                    if (!m.interior(i + di[k], j + dj[k])) continue;
                    corr = corr + offDiagonal(c, k, m.cell(i + di[k], j + dj[k]), area(i, j, k));
                }
                x[c] = x[c] - (1.0 / diag_[c]) * corr;
            }
    } else {
        // Line-implicit symmetric Gauss-Seidel: the j-lines (wall-normal on the usual grids) are solved
        // as block-tridiagonal systems with the same first-order Jacobian, linearized:
        //   block of neighbour nb through face k = 1/2 (A(U_nb) S_k - omega lambda_k I) - lambdaV_k I,
        // the i-neighbours enter matrix-free as in LU-SGS: forward sweep (D_line + L) dU* = -R, backward
        // sweep (D_line + U) dU = D_line dU*.
        // The factors of every line are kept from the forward sweep for the backward sweep.
        const int n = m.nj;
        lineLower_.resize(static_cast<size_t>(m.ni) * n);
        lineDiag_.resize(lineLower_.size());
        lineUpper_.resize(lineLower_.size());
        std::vector<Mat4> lower(n), diagB(n), upper(n);
        std::vector<Vec4> rhs(n);
        auto toVec = [](const Cons& a) { return Vec4{a.rho, a.rhou, a.rhov, a.rhoE}; };
        auto toCons = [](const Vec4& a) { return Cons{a[0], a[1], a[2], a[3]}; };
        for (int i = 0; i < m.ni; ++i) {
            for (int j = 0; j < n; ++j) {
                const int c = m.cell(i, j);
                diagB[j] = identity4(diag_[c]);
                for (int k : {2, 3}) {
                    if (!m.interior(i, j + dj[k])) continue;
                    const int nb = m.cell(i, j + dj[k]);
                    Mat4 b = flux::fluxJacobian(gas_.toPrimitive(U_[nb]), area(i, j, k), gas_);
                    for (int r = 0; r < 4; ++r) {
                        for (int q = 0; q < 4; ++q) b[r][q] *= 0.5;
                        b[r][r] -= 0.5 * omega * lambda_[c][k] + lambdaV_[c][k];
                    }
                    (k == 2 ? lower : upper)[j] = b;
                }
            }
            factorBlockTridiagonal(lower, diagB, upper);
            for (int j = 0; j < n; ++j) {
                const int c = m.cell(i, j);
                Cons r = rhsIn[c];
                if (m.interior(i - 1, j)) r = r - offDiagonal(c, 0, m.cell(i - 1, j), area(i, j, 0));
                rhs[j] = toVec(r);
            }
            solveFactoredBlockTridiagonal(lower, diagB, upper, rhs);
            for (int j = 0; j < n; ++j) {
                x[m.cell(i, j)] = toCons(rhs[j]);
                lineLower_[i * n + j] = lower[j];
                lineDiag_[i * n + j] = diagB[j];
                lineUpper_[i * n + j] = upper[j];
            }
        }
        for (int i = m.ni - 2; i >= 0; --i) {  // last line: dU = dU*
            for (int j = 0; j < n; ++j) {
                rhs[j] = toVec(offDiagonal(m.cell(i, j), 1, m.cell(i + 1, j), area(i, j, 1)));
                lower[j] = lineLower_[i * n + j];
                diagB[j] = lineDiag_[i * n + j];
                upper[j] = lineUpper_[i * n + j];
            }
            solveFactoredBlockTridiagonal(lower, diagB, upper, rhs);
            for (int j = 0; j < n; ++j) x[m.cell(i, j)] = x[m.cell(i, j)] - toCons(rhs[j]);
        }
    }
}

int FlowSolver::lusgs(bool lineImplicit) {
    const auto& m = mesh_;
    rhs_.resize(R_.size());
    for (size_t c = 0; c < R_.size(); ++c) rhs_[c] = -1.0 * R_[c];
    implicitSolve(rhs_, dU_, lineImplicit, false, true);
    int bad = 0;
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            if (!positiveUpdate(U_[c], dU_[c], gas_)) ++bad;
        }
    return bad;
}

Real FlowSolver::dotInterior(const std::vector<Cons>& a, const std::vector<Cons>& b) const {
    Real s = 0.0;
    for (int j = 0; j < mesh_.nj; ++j)
        for (int i = 0; i < mesh_.ni; ++i) {
            const int c = mesh_.cell(i, j);
            s += a[c].rho * b[c].rho + a[c].rhou * b[c].rhou + a[c].rhov * b[c].rhov + a[c].rhoE * b[c].rhoE;
        }
    return s;
}

void FlowSolver::approximateOperator(const std::vector<Cons>& x, std::vector<Cons>& y) {
    // the first-order operator whose LU-SGS factorization is the preconditioner:
    //   y_c = diag_c x_c + sum_k [1/2 (A(U_nb) S_k - omega lambda_k) - lambdaV_k] x_nb   (interior nb)
    const auto& m = mesh_;
    const Real omega = opt_.lusgsOmega;
    y.assign(x.size(), Cons{});
    const int di[4] = {-1, 1, 0, 0}, dj[4] = {0, 0, -1, 1};
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            Cons r = diag_[c] * x[c];
            for (int k = 0; k < 4; ++k) {
                if (!m.interior(i + di[k], j + dj[k])) continue;
                const int nb = m.cell(i + di[k], j + dj[k]);
                const Vec2 S = k == 0 ? -m.Si[m.iface(i, j)] : k == 1 ? m.Si[m.iface(i + 1, j)]
                             : k == 2 ? -m.Sj[m.jface(i, j)] : m.Sj[m.jface(i, j + 1)];
                const auto A = flux::fluxJacobian(gas_.toPrimitive(U_[nb]), S, gas_);
                const Real v[4] = {x[nb].rho, x[nb].rhou, x[nb].rhov, x[nb].rhoE};
                Real a[4] = {0, 0, 0, 0};
                for (int q = 0; q < 4; ++q)
                    for (int t = 0; t < 4; ++t) a[q] += A[q][t] * v[t];
                const Cons Ax{a[0], a[1], a[2], a[3]};
                r = r + 0.5 * (Ax - (omega * lambda_[c][k]) * x[nb]) - lambdaV_[c][k] * x[nb];
            }
            y[c] = r;
        }
}

void FlowSolver::buildBlockJacobian() {
    // dR_c/dU of the first-order residual: Roe face fluxes of the cell states (wall faces: wall pressure
    // flux), each 4 x 4 block by forward differences of the flux function in conservative variables.
    // Ghost states are held fixed (boundary faces contribute to the diagonal only). Viscous terms enter
    // as the scalar spectral radius, as in LU-SGS.
    const auto& m = mesh_;
    const int n = m.cellCount();
    blockDiagInv_.assign(n, Mat4{});
    blockOff_.assign(n, {});
    std::vector<Mat4> diag(n, Mat4{});
    const Real visFactor = std::max(4.0 / 3.0, gas_.gamma / visc_.prandtl);
    // the low-Mach fix lowers the acoustic dissipation, and its first-order Jacobian is no longer
    // diagonally dominant (block Gauss-Seidel diverges); the preconditioner uses the standard Roe flux
    flux::RoeOptions roe = opt_.roe;
    roe.lowMachFix = false;
    auto fdBlock = [&](const std::function<Cons(const Prim&)>& f, const Prim& W) {
        const Cons U = gas_.toConservative(W);
        const Cons F0 = f(W);
        Mat4 J{};
        for (int q = 0; q < 4; ++q) {
            Real u[4] = {U.rho, U.rhou, U.rhov, U.rhoE};
            const Real h = 1e-7 * (1.0 + std::fabs(u[q]));
            u[q] += h;
            const Cons Fp = f(gas_.toPrimitive(Cons{u[0], u[1], u[2], u[3]}));
            const Real d[4] = {(Fp.rho - F0.rho) / h, (Fp.rhou - F0.rhou) / h, (Fp.rhov - F0.rhov) / h, (Fp.rhoE - F0.rhoE) / h};
            for (int r = 0; r < 4; ++r) J[r][q] = d[r];
        }
        return J;
    };
    auto addTo = [](Mat4& a, const Mat4& b, Real s) {
        for (int r = 0; r < 4; ++r)
            for (int q = 0; q < 4; ++q) a[r][q] += s * b[r][q];
    };
    // face between L and R (area vector S from L to R); kL: index of R as neighbour of L, kR: of L as neighbour of R
    auto face = [&](int iL, int jL, int iR, int jR, Vec2 S, char wall, Vec2 uw, int kL, int kR) {
        const bool inL = m.interior(iL, jL), inR = m.interior(iR, jR);
        const int L = m.cell(iL, jL), R = m.cell(iR, jR);
        if (wall) {
            const bool interiorRight = inR;
            const int c = interiorRight ? R : L;
            Real pw;
            const Mat4 J = fdBlock([&](const Prim& W) { return wallFlux(W, S, uw, interiorRight, gas_, pw); }, W_[c]);
            addTo(diag[c], J, interiorRight ? -1.0 : 1.0);
            return;
        }
        const Prim WL = W_[L], WR = W_[R];
        // across a wake cut the ghost stands for an interior cell: couple to it (the same physical face is
        // visited again from the other side, which fills that cell's rows)
        const bool cplL = inL || ghostPartner_[L] >= 0, cplR = inR || ghostPartner_[R] >= 0;
        if (cplL && (inL || inR)) {
            const Mat4 JL = fdBlock([&](const Prim& W) { return flux::roeFlux(W, WR, S, gas_, roe); }, WL);
            if (inL) addTo(diag[L], JL, 1.0);
            if (inR) addTo(blockOff_[R][kR], JL, -1.0);
        }
        if (cplR && (inL || inR)) {
            const Mat4 JR = fdBlock([&](const Prim& W) { return flux::roeFlux(WL, W, S, gas_, roe); }, WR);
            if (inR) addTo(diag[R], JR, -1.0);
            if (inL) addTo(blockOff_[L][kL], JR, 1.0);
        }
    };
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i <= m.ni; ++i) {
            const int f = m.iface(i, j);
            face(i - 1, j, i, j, m.Si[f], wallI_[f], wallVelI_[f], 1, 0);
        }
    for (int j = 0; j <= m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int f = m.jface(i, j);
            face(i, j - 1, i, j, m.Sj[f], wallJ_[f], wallVelJ_[f], 3, 2);
        }
    const int di[4] = {-1, 1, 0, 0}, dj[4] = {0, 0, -1, 1};
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            Real sumV = 0.0;
            if (visc_.enabled())
                for (int k = 0; k < 4; ++k) {
                    const Vec2 S = k == 0 ? m.Si[m.iface(i, j)] : k == 1 ? m.Si[m.iface(i + 1, j)]
                                 : k == 2 ? m.Sj[m.jface(i, j)] : m.Sj[m.jface(i, j + 1)];
                    const Prim f = average(W_[c], W_[m.cell(i + di[k], j + dj[k])]);
                    const Real mu = visc_.viscosity(viscous::temperature(f, gas_.gamma)) + muTFace(c, m.cell(i + di[k], j + dj[k]));
                    const Real lv = visFactor * mu / f.rho * dot(S, S) / m.volume[c];
                    sumV += lv;
                    if (implicitNeighbour(i + di[k], j + dj[k]) >= 0)
                        for (int r = 0; r < 4; ++r) blockOff_[c][k][r][r] -= lv;
                }
            for (int r = 0; r < 4; ++r) diag[c][r][r] += m.volume[c] / dt_[c] + timeDiagonal(c) + sumV;
            if (opt_.newtonBlockLines && j > 0)
                diag[c] = sub(diag[c], mul(blockOff_[c][2], blockLineUpper_[m.cell(i, j - 1)]));
            blockDiagInv_[c] = inverse(diag[c]);
            if (opt_.newtonBlockLines) {  // block Thomas factors of the j-line through c
                if (j == 0 && i == 0) blockLineUpper_.assign(n, Mat4{});
                if (j < m.nj - 1) blockLineUpper_[c] = mul(blockDiagInv_[c], blockOff_[c][3]);
            }
        }
}

void FlowSolver::blockSgs(const std::vector<Cons>& b, std::vector<Cons>& x, int sweeps) const {
    const auto& m = mesh_;
    const int di[4] = {-1, 1, 0, 0}, dj[4] = {0, 0, -1, 1};
    x.assign(b.size(), Cons{});
    auto relax = [&](int i, int j) {
        const int c = m.cell(i, j);
        Vec4 r{b[c].rho, b[c].rhou, b[c].rhov, b[c].rhoE};
        for (int k = 0; k < 4; ++k) {
            const int nb = implicitNeighbour(i + di[k], j + dj[k]);
            if (nb < 0) continue;
            const Cons& xn = x[nb];
            r = sub(r, mul(blockOff_[c][k], Vec4{xn.rho, xn.rhou, xn.rhov, xn.rhoE}));
        }
        const Vec4 y = mul(blockDiagInv_[c], r);
        x[c] = {y[0], y[1], y[2], y[3]};
    };
    for (int s = 0; s < sweeps; ++s) {
        for (int j = 0; j < m.nj; ++j)
            for (int i = 0; i < m.ni; ++i) relax(i, j);
        for (int j = m.nj - 1; j >= 0; --j)
            for (int i = m.ni - 1; i >= 0; --i) relax(i, j);
    }
}

void FlowSolver::blockLineSgs(const std::vector<Cons>& b, std::vector<Cons>& x, int sweeps) const {
    const auto& m = mesh_;
    x.assign(b.size(), Cons{});
    std::vector<Vec4> y(m.nj);
    auto sub4 = [&](Vec4& r, const Mat4& A, const Cons& v) { r = sub(r, mul(A, Vec4{v.rho, v.rhou, v.rhov, v.rhoE})); };
    auto line = [&](int i) {
        for (int j = 0; j < m.nj; ++j) {
            const int c = m.cell(i, j);
            Vec4 r{b[c].rho, b[c].rhou, b[c].rhov, b[c].rhoE};
            const int nb[4] = {implicitNeighbour(i - 1, j), implicitNeighbour(i + 1, j), j > 0 ? -1 : implicitNeighbour(i, -1),
                               j < m.nj - 1 ? -1 : implicitNeighbour(i, m.nj)};
            for (int k = 0; k < 4; ++k)
                if (nb[k] >= 0) sub4(r, blockOff_[c][k], x[nb[k]]);
            if (j > 0) r = sub(r, mul(blockOff_[c][2], y[j - 1]));
            y[j] = mul(blockDiagInv_[c], r);
        }
        for (int j = m.nj - 2; j >= 0; --j) y[j] = sub(y[j], mul(blockLineUpper_[m.cell(i, j)], y[j + 1]));
        for (int j = 0; j < m.nj; ++j) x[m.cell(i, j)] = {y[j][0], y[j][1], y[j][2], y[j][3]};
    };
    for (int s = 0; s < sweeps; ++s) {
        for (int i = 0; i < m.ni; ++i) line(i);
        for (int i = m.ni - 1; i >= 0; --i) line(i);
    }
}

void FlowSolver::preconditioner(const std::vector<Cons>& b, std::vector<Cons>& x, bool prepare) {
    if (opt_.newtonBlockPreconditioner) {
        if (prepare) buildBlockJacobian();
        const int sweeps = std::max(1, opt_.newtonPreconditionerSweeps);
        if (opt_.newtonBlockLines) blockLineSgs(b, x, sweeps);
        else blockSgs(b, x, sweeps);
        return;
    }
    // x = M^-1 b, then (sweeps - 1) defect corrections x += M^-1 (b - A1 x) on the first-order operator A1
    implicitSolve(b, x, opt_.newtonLinePreconditioner, true, prepare);
    for (int s = 1; s < opt_.newtonPreconditionerSweeps; ++s) {
        approximateOperator(x, pcR_);
        for (size_t c = 0; c < b.size(); ++c) pcR_[c] = b[c] - pcR_[c];
        implicitSolve(pcR_, pcX_, opt_.newtonLinePreconditioner, true, false);
        for (size_t c = 0; c < b.size(); ++c) x[c] = x[c] + pcX_[c];
    }
}

int FlowSolver::newtonStep(Real cfl, bool firstOrder, Real* residualBefore) {
    // One pseudo-transient Newton step (Knoll & Keyes, J. Comput. Phys. 193, 2004):
    //   (I / dt + V^-1 dR/dU) dU = -R / V,  local dt from CFL_n = cfl * max_k r_k / r_n (SER), capped.
    // GMRES(m), no restart, with right preconditioning z = M^-1 V v; M ~ V / dt + J_1st-order is solved
    // approximately by block symmetric Gauss-Seidel on the first-order Roe Jacobian (default) or by one
    // LU-SGS / line sweep. Jacobian-vector products by forward differences
    //   J z ~ (R(U + eps z) - R(U)) / eps,  eps = sqrt(eps_mach) sqrt(1 + |U|^2) / |z|.
    // The difference quotient differentiates the full residual (MUSCL, viscous, boundary conditions).
    const auto& m = mesh_;
    residual(U_, R_, firstOrder);
    const Real res = rms(R_);
    if (residualBefore) *residualBefore = res;
    if (!std::isfinite(res)) return 0;
    // SER (Mulder & van Leer 1985): CFL_n = CFL_(n-1) r_(n-1) / r_n, growth at most x2 per step; reduced
    // after a damped update (below). cfl (the ramped input CFL) is the floor.
    if (newtonCfl_ <= 0.0) newtonCfl_ = cfl;
    else if (newtonResidualPrev_ > 0.0) newtonCfl_ *= std::clamp(newtonResidualPrev_ / std::max(res, 1e-300), 0.5, 2.0);
    newtonCfl_ = std::clamp(newtonCfl_, cfl, opt_.newtonCflMax);
    newtonResidualPrev_ = res;
    const Real cflN = newtonCfl_;
    localTimeStep(cflN);
    const int n = m.cellCount();
    const int kmax = std::max(1, opt_.newtonKrylov);
    // turbulence (strongly coupled): the unknown is (U, nu~ / nuScale_); rows of nu~ scaled the same way
    const bool turb = opt_.turbulence;
    krylovV_.assign(kmax + 1, std::vector<Cons>(n, Cons{}));
    krylovZ_.assign(kmax, std::vector<Cons>(n, Cons{}));
    krylovVt_.assign(turb ? kmax + 1 : 0, std::vector<Real>(n, 0.0));
    krylovZt_.assign(turb ? kmax : 0, std::vector<Real>(n, 0.0));
    std::vector<Cons> b(n, Cons{}), w(n, Cons{}), tmp(n, Cons{});
    std::vector<Real> bt(turb ? n : 0, 0.0), wt(turb ? n : 0, 0.0), tmpt(turb ? n : 0, 0.0);
    if (turb) {
        turbResidualLast_ = saRms();
        nutResBase_ = nutRes_;
        nutJacBase_ = nutJac_;
        nutCoefBase_ = nutCoef_;
        nuScale_ = 100.0 * nuInf_;
    }
    auto dotT = [&](const std::vector<Real>& a, const std::vector<Real>& c) {
        Real sum = 0.0;
        for (int j = 0; j < m.nj; ++j)
            for (int i = 0; i < m.ni; ++i) sum += a[m.cell(i, j)] * c[m.cell(i, j)];
        return sum;
    };
    auto dot5 = [&](const std::vector<Cons>& a, const std::vector<Real>& at, const std::vector<Cons>& c,
                    const std::vector<Real>& ct) { return dotInterior(a, c) + (turb ? dotT(at, ct) : 0.0); };
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            b[c] = (-1.0 / m.volume[c]) * R_[c];
            if (turb) bt[c] = -nutResBase_[c] / (m.volume[c] * nuScale_);
        }
    const Real beta = std::sqrt(dot5(b, bt, b, bt));
    lastKrylov_ = 0;
    if (!(beta > 0.0)) return 0;
    Real normU2 = dotInterior(U_, U_);
    if (turb)
        for (int j = 0; j < m.nj; ++j)
            for (int i = 0; i < m.ni; ++i) normU2 += std::pow(nut_[m.cell(i, j)] / nuScale_, 2);
    const Real normU = std::sqrt(normU2);
    std::vector<std::vector<Real>> H(kmax + 1, std::vector<Real>(kmax, 0.0));
    std::vector<Real> cs(kmax, 0.0), sn(kmax, 0.0), g(kmax + 1, 0.0);
    g[0] = beta;
    for (int c = 0; c < n; ++c) krylovV_[0][c] = (1.0 / beta) * b[c];
    if (turb)
        for (int c = 0; c < n; ++c) krylovVt_[0][c] = bt[c] / beta;
    static const std::vector<Real> none;
    int k = 0;
    for (; k < kmax; ++k) {
        // z = M^-1 (V v), block diagonal: mean flow and nu~ (scalar SGS on the base-state SA operator)
        for (int c = 0; c < n; ++c) tmp[c] = m.volume[c] * krylovV_[k][c];
        preconditioner(tmp, krylovZ_[k], k == 0);
        auto& z = krylovZ_[k];
        if (turb) {
            for (int c = 0; c < n; ++c) tmpt[c] = m.volume[c] * krylovVt_[k][c];
            saSolve(tmpt, krylovZt_[k], nutJacBase_, nutCoefBase_, 1.0);
        }
        const auto& zt = turb ? krylovZt_[k] : none;
        // w = z / dt + (R(U + eps z) - R(U)) / (eps V)
        const Real nz = std::sqrt(dot5(z, zt, z, zt));
        const Real eps = 1.49e-8 * std::sqrt(1.0 + normU * normU) / std::max(nz, 1e-300);
        Upert_ = U_;
        for (int j = 0; j < m.nj; ++j)
            for (int i = 0; i < m.ni; ++i) {
                const int c = m.cell(i, j);
                Upert_[c] = U_[c] + eps * z[c];
            }
        if (turb) {
            nutSave_ = nut_;
            for (int j = 0; j < m.nj; ++j)
                for (int i = 0; i < m.ni; ++i) nut_[m.cell(i, j)] += eps * nuScale_ * zt[m.cell(i, j)];
        }
        Rpert_.resize(n);
        residual(Upert_, Rpert_, firstOrder);
        if (turb) nut_ = nutSave_;
        for (int j = 0; j < m.nj; ++j)
            for (int i = 0; i < m.ni; ++i) {
                const int c = m.cell(i, j);
                w[c] = (1.0 / dt_[c]) * z[c] + (1.0 / (eps * m.volume[c])) * (Rpert_[c] - R_[c]);
                if (turb) wt[c] = zt[c] / dt_[c] + (nutRes_[c] - nutResBase_[c]) / (eps * m.volume[c] * nuScale_);
            }
        // modified Gram-Schmidt
        for (int q = 0; q <= k; ++q) {
            H[q][k] = dot5(w, wt, krylovV_[q], turb ? krylovVt_[q] : none);
            for (int c = 0; c < n; ++c) w[c] = w[c] - H[q][k] * krylovV_[q][c];
            if (turb)
                for (int c = 0; c < n; ++c) wt[c] -= H[q][k] * krylovVt_[q][c];
        }
        H[k + 1][k] = std::sqrt(dot5(w, wt, w, wt));
        if (H[k + 1][k] > 0.0) {
            for (int c = 0; c < n; ++c) krylovV_[k + 1][c] = (1.0 / H[k + 1][k]) * w[c];
            if (turb)
                for (int c = 0; c < n; ++c) krylovVt_[k + 1][c] = wt[c] / H[k + 1][k];
        }
        // Givens rotations
        for (int q = 0; q < k; ++q) {
            const Real t = cs[q] * H[q][k] + sn[q] * H[q + 1][k];
            H[q + 1][k] = -sn[q] * H[q][k] + cs[q] * H[q + 1][k];
            H[q][k] = t;
        }
        const Real den = std::hypot(H[k][k], H[k + 1][k]);
        cs[k] = H[k][k] / den;
        sn[k] = H[k + 1][k] / den;
        H[k][k] = den;
        H[k + 1][k] = 0.0;
        g[k + 1] = -sn[k] * g[k];
        g[k] = cs[k] * g[k];
        if (std::fabs(g[k + 1]) <= opt_.newtonTolerance * beta || H[k][k] == 0.0) {
            ++k;
            break;
        }
    }
    lastKrylov_ = k;
    const Real linRes = std::fabs(g[k]) / beta;
    std::vector<Real> y(k, 0.0);
    for (int q = k - 1; q >= 0; --q) {
        Real t = g[q];
        for (int r = q + 1; r < k; ++r) t -= H[q][r] * y[r];
        y[q] = t / H[q][q];
    }
    std::fill(dU_.begin(), dU_.end(), Cons{});
    for (int q = 0; q < k; ++q)
        for (int c = 0; c < n; ++c) dU_[c] = dU_[c] + y[q] * krylovZ_[q][c];
    if (turb) {
        nutDelta_.assign(n, 0.0);
        for (int q = 0; q < k; ++q)
            for (int c = 0; c < n; ++c) nutDelta_[c] += nuScale_ * y[q] * krylovZt_[q][c];
    }
    // global damping: relative change of density and pressure at most newtonMaxChange in every cell
    // (one factor for the whole update keeps the Newton direction)
    Real alpha = 1.0;
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            const Prim W0 = W_[c];
            const Real drho = std::fabs(dU_[c].rho) / W0.rho;
            if (drho * alpha > opt_.newtonMaxChange) alpha = opt_.newtonMaxChange / drho;
            const Cons t = U_[c] + alpha * dU_[c];
            const Real p1 = t.rho > 0.0 ? gas_.toPrimitive(t).p : -W0.p;
            const Real dp = std::fabs(p1 - W0.p) / W0.p;
            if (dp > opt_.newtonMaxChange) alpha *= opt_.newtonMaxChange / dp;
        }
    const Real alphaMean = alpha;
    if (turb) {
        // nu~: |d nu~| <= newtonMaxChangeTurb max(|nu~|, nu) (growth from the free-stream level takes
        // several steps; without it a boundary-layer edge cell jumped by 1e9 nu on the NACA 0012)
        for (int j = 0; j < m.nj; ++j)
            for (int i = 0; i < m.ni; ++i) {
                const int c = m.cell(i, j);
                const Real nu = visc_.viscosity(viscous::temperature(W_[c], gas_.gamma)) / W_[c].rho;
                const Real lim = opt_.newtonMaxChangeTurb * std::max(std::fabs(nut_[c]), nu);
                if (std::fabs(nutDelta_[c]) * alpha > lim) alpha = lim / std::fabs(nutDelta_[c]);
            }
    }
    // CFL reduced only by the mean-flow limit: the nu~ limit is active for many steps while the boundary
    // layer grows from the free-stream level, and reducing the CFL each time kept it at the floor
    // a failed linear solve gives a step of almost zero: the residual ratio stays 1 and SER alone would
    // keep the CFL at the level GMRES cannot handle
    if (opt_.newtonLinearFail > 0.0 && linRes > opt_.newtonLinearFail) newtonCfl_ = std::max(cfl, 0.25 * newtonCfl_);
    if (alphaMean < 1.0) newtonCfl_ = std::max(cfl, 0.5 * newtonCfl_ * std::max(alphaMean, 0.1));
    int bad = 0;
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            if (!positiveUpdate(U_[c], alpha * dU_[c], gas_)) ++bad;
            if (turb) nut_[c] += alpha * nutDelta_[c];
        }
    return bad;
}

int FlowSolver::smooth(Real cfl, bool firstOrder, Real* residualBefore) {
    if (opt_.integrator == Integrator::Newton) return newtonStep(cfl, firstOrder, residualBefore);
    residual(U_, R_, firstOrder);
    if (residualBefore) *residualBefore = rms(R_);
    localTimeStep(cfl);
    if (opt_.integrator == Integrator::LUSGS) return lusgs(false);
    if (opt_.integrator == Integrator::LineImplicit) return lusgs(true);
    static const Real alpha[4] = {0.25, 1.0 / 3.0, 0.5, 1.0};
    int rejected = 0;
    U0_ = U_;
    for (int stage = 0; stage < 4; ++stage) {
        if (stage > 0) residual(U_, R_, firstOrder);
        for (int j = 0; j < mesh_.nj; ++j)
            for (int i = 0; i < mesh_.ni; ++i) {
                const int c = mesh_.cell(i, j);
                Cons next = U0_[c] - (alpha[stage] * dt_[c] / mesh_.volume[c]) * R_[c];
                if (!(next.rho > 0.0 && gas_.toPrimitive(next).p > 0.0)) {
                    ++rejected;
                    next = U_[c];
                }
                U_[c] = next;
            }
    }
    return rejected;
}

void FlowSolver::restrictToCoarse(bool firstOrder) {
    residual(U_, R_, firstOrder);  // fine residual (incl. this level's forcing) at the smoothed state
    FlowSolver& C = *coarse_;
    const auto& m = mesh_;
    const auto& mc = C.mesh_;
    C.bcs_.vortex = bcs_.vortex;
    C.forcing_.clear();
    if (!muT_.empty()) restrictEddyViscosity();
    std::vector<Cons> Rsum(mc.cellCount(), Cons{});
    for (int J = 0; J < mc.nj; ++J)
        for (int I = 0; I < mc.ni; ++I) {
            Cons us{}, rs{};
            Real vs = 0.0;
            for (int b = 0; b < fj_; ++b)
                for (int a = 0; a < fi_; ++a) {
                    const int f = m.cell(fi_ * I + a, fj_ * J + b);
                    us = us + m.volume[f] * U_[f];
                    rs = rs + R_[f];
                    vs += m.volume[f];
                }
            const int c = mc.cell(I, J);
            C.U_[c] = (1.0 / vs) * us;
            Rsum[c] = rs;
        }
    C.residual(C.U_, C.R_, true);
    C.forcing_.assign(mc.cellCount(), Cons{});
    for (int J = 0; J < mc.nj; ++J)
        for (int I = 0; I < mc.ni; ++I) {
            const int c = mc.cell(I, J);
            C.forcing_[c] = Rsum[c] - C.R_[c];
        }
    C.Urestricted_ = C.U_;
}

void FlowSolver::restrictEddyViscosity() {
    FlowSolver& C = *coarse_;
    const auto& m = mesh_;
    const auto& mc = C.mesh_;
    if (C.muT_.empty()) C.muT_.assign(mc.cellCount(), 0.0);
    // volume average in the interior; the first ghost layer is the average of the fine ghost cells it covers
    // (copied to the second layer, which only the next coarser level reads)
    auto average = [&](int I, int J) {
        Real sum = 0.0, vol = 0.0;
        for (int b = 0; b < fj_; ++b)
            for (int a = 0; a < fi_; ++a) {
                const int i = fi_ * I + a, j = fj_ * J + b, f = m.cell(i, j);
                const Real w = m.interior(i, j) ? m.volume[f] : 1.0;
                sum += w * muT_[f];
                vol += w;
            }
        return sum / vol;
    };
    for (int J = 0; J < mc.nj; ++J)
        for (int I = 0; I < mc.ni; ++I) C.muT_[mc.cell(I, J)] = average(I, J);
    for (int J = 0; J < mc.nj; ++J) {
        C.muT_[mc.cell(-1, J)] = C.muT_[mc.cell(-2, J)] = average(-1, J);
        // high side: fine index fi * ni is the first ghost layer
        C.muT_[mc.cell(mc.ni, J)] = C.muT_[mc.cell(mc.ni + 1, J)] = average(mc.ni, J);
    }
    for (int I = 0; I < mc.ni; ++I) {
        C.muT_[mc.cell(I, -1)] = C.muT_[mc.cell(I, -2)] = average(I, -1);
        C.muT_[mc.cell(I, mc.nj)] = C.muT_[mc.cell(I, mc.nj + 1)] = average(I, mc.nj);
    }
}

int FlowSolver::prolongCorrection() {
    const FlowSolver& C = *coarse_;
    const auto& m = mesh_;
    const auto& mc = C.mesh_;
    auto corr = [&](int I, int J) {
        if (mc.periodicI) I = (I + mc.ni) % mc.ni;
        else I = std::clamp(I, 0, mc.ni - 1);
        J = std::clamp(J, 0, mc.nj - 1);
        const int c = mc.cell(I, J);
        return C.U_[c] - C.Urestricted_[c];
    };
    int bad = 0;
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            // bilinear in index space: per coarsened direction 3/4 own coarse cell, 1/4 the nearer neighbour
            const int I = i / fi_, J = j / fj_;
            const int a = fi_ == 1 ? 0 : (i % 2 == 0 ? -1 : 1), b = fj_ == 1 ? 0 : (j % 2 == 0 ? -1 : 1);
            const Real wi = fi_ == 1 ? 1.0 : 0.75, wj = fj_ == 1 ? 1.0 : 0.75;
            const Cons d = (wi * wj) * corr(I, J) + ((1.0 - wi) * wj) * corr(I + a, J) + (wi * (1.0 - wj)) * corr(I, J + b) +
                           ((1.0 - wi) * (1.0 - wj)) * corr(I + a, J + b);
            if (!positiveUpdate(U_[m.cell(i, j)], opt_.multigridDamping * d, gas_)) ++bad;
        }
    return bad;
}

int FlowSolver::cycle(Real cfl, bool firstOrder, Real* residualBefore) {
    int bad = smooth(cfl, firstOrder, residualBefore);
    if (residualBefore && !std::isfinite(*residualBefore)) return bad;
    if (!coarse_) return bad;
    restrictToCoarse(firstOrder);
    for (int k = 0; k < std::max(1, opt_.multigridCycle); ++k) bad += coarse_->cycle(cfl, true, nullptr);
    bad += prolongCorrection();
    for (int k = 0; k < opt_.multigridPostSmooth; ++k) bad += smooth(cfl, firstOrder, nullptr);
    return bad;
}

Monitor FlowSolver::iterate() {
    const bool firstOrder = iter_ < opt_.firstOrderIterations;
    if (bcs_.vortex.enabled && iter_ > 0) {
        // Kutta-Joukowski: Gamma = L / (rho_inf U_inf), lift normal to the free stream (rho_inf = 1)
        const Prim& f = bcs_.freeStream;
        const Real U = std::sqrt(f.u * f.u + f.v * f.v);
        const Vec2 F = loads(bcs_.vortex.centre).force;
        bcs_.vortex.circulation = (-F.x * f.v + F.y * f.u) / (U * U);
    }
    const Real ramp = opt_.cflRampIterations > 0 ? std::min(1.0, static_cast<Real>(iter_) / opt_.cflRampIterations) : 1.0;
    const Real cfl = opt_.cflStart + (opt_.cfl - opt_.cflStart) * ramp;
    Monitor mon;
    mon.iteration = iter_;
    mon.rejected = cycle(cfl, firstOrder, &mon.residual);
    mon.krylov = lastKrylov_;
    if (!std::isfinite(mon.residual)) throw std::runtime_error("solver: residual is not finite (diverged)");
    if (opt_.freezeLimiter > 0.0 && opt_.muscl && !firstOrder && freeze_ == Freeze::Off) {
        // the limiter ratios of the next residual evaluation are stored (at the start of the next step)
        freezeResidualMax_ = std::max(freezeResidualMax_, mon.residual);
        if (mon.residual <= opt_.freezeLimiter * freezeResidualMax_) freeze_ = Freeze::Record;
    }
    if (opt_.freezeStall > 0 && opt_.muscl && !firstOrder && freeze_ == Freeze::Off) {
        if (freezeResidualBest_ <= 0.0 || mon.residual < 0.9 * freezeResidualBest_) {
            freezeResidualBest_ = mon.residual;
            freezeSinceBest_ = 0;
        } else if (++freezeSinceBest_ >= opt_.freezeStall) {
            freeze_ = Freeze::Record;
        }
    }
    mon.frozen = freeze_ != Freeze::Off;
    if (opt_.turbulence)
        mon.turbResidual = opt_.integrator == Integrator::Newton ? turbResidualLast_ : turbulenceStep();
    if (totalMassFixed() && opt_.physicalDt <= 0.0) {
        // u and T unchanged, rho and p scaled: selects the member of the steady family with the initial mass
        const Real f = massTarget_ / totalMass();
        for (int j = 0; j < mesh_.nj; ++j)
            for (int i = 0; i < mesh_.ni; ++i) U_[mesh_.cell(i, j)] = f * U_[mesh_.cell(i, j)];
    }
    ++iter_;
    return mon;
}

long FlowSolver::advanceTime(long innerMax, Real innerTol, const std::function<bool(const Monitor&)>& onIteration,
                             Real innerAbsTol) {
    if (!(opt_.physicalDt > 0.0)) throw std::runtime_error("solver: advanceTime needs a physical time step");
    if (timeLevels_ >= 1) {
        Unm1_ = Un_;
        if (opt_.turbulence) nutnm1_ = nutn_;
    }
    Un_ = U_;
    if (opt_.turbulence) nutn_ = nut_;
    timeLevels_ = std::min(timeLevels_ + 1, std::clamp(opt_.bdfOrder, 1, 2));
    if (Unm1_.empty()) Unm1_ = Un_;
    if (opt_.turbulence && nutnm1_.empty()) nutnm1_ = nutn_;
    newtonCfl_ = 0.0;  // pseudo-time CFL restarts from the input CFL in every physical step
    newtonResidualPrev_ = 0.0;
    Real first = -1.0, firstT = -1.0;
    long n = 0;
    while (n < innerMax) {
        const Monitor mon = iterate();
        ++n;
        first = std::max(first, mon.residual);
        firstT = std::max(firstT, mon.turbResidual);
        if (onIteration && !onIteration(mon)) break;
        const bool turbDone = !opt_.turbulence || firstT <= 0.0 || mon.turbResidual / firstT <= innerTol;
        if (turbDone && first > 0.0 && mon.residual / first <= innerTol) break;
        if (innerAbsTol > 0.0 && mon.residual <= innerAbsTol && (!opt_.turbulence || mon.turbResidual <= innerAbsTol)) break;
    }
    time_ += opt_.physicalDt;
    ++timeStep_;
    computeResidual();
    return n;
}

long FlowSolver::run(long maxIter, Real relTol, Real absTol, const std::function<bool(const Monitor&)>& onIteration) {
    Real first = referenceResidual_, firstT = referenceTurb_;  // -1 without grid sequencing
    long n = 0;
    while (n < maxIter) {
        const Monitor mon = iterate();
        ++n;
        // reference for the relative drop: largest residual so far (a fluid at rest driven by a moving
        // wall or a body force starts with R_rho = 0 or round-off), reset when the scheme switches to MUSCL
        if (opt_.firstOrderIterations > 0 && mon.iteration == opt_.firstOrderIterations) first = mon.residual;
        else first = std::max(first, mon.residual);
        firstT = std::max(firstT, mon.turbResidual);
        if (onIteration && !onIteration(mon)) break;
        // turbulence: the nu~ residual must have dropped by relTol as well
        const bool turbDone = !opt_.turbulence || firstT <= 0.0 || mon.turbResidual / firstT <= relTol;
        if (turbDone && ((absTol > 0.0 && mon.residual <= absTol) || (first > 0.0 && mon.residual / first <= relTol))) break;
    }
    computeResidual();  // leave primitives, ghosts and gradients consistent with the final state
    return n;
}

Loads FlowSolver::loads(Vec2 refPoint) const {
    Loads out;
    const auto& m = mesh_;
    const Real pInf = bcs_.freeStream.p;
    for (int s = 0; s < static_cast<int>(bcs_.segments.size()); ++s) {
        const auto& seg = bcs_.segments[s];
        if (!bc::isWall(seg.type)) continue;
        const int end = seg.end < 0 ? bc::sideLength(m, seg.side) : seg.end;
        for (int k = seg.begin; k < end; ++k) {
            const Vec2 S = bc::inwardArea(m, seg.side, k);
            const Vec2 n = (1.0 / norm(S)) * S;
            const int ci = bc::interiorCell(m, seg.side, k, 0), cg = bc::ghostCell(m, seg.side, k, 0);
            const Prim& Wi = W_[ci];
            const Prim& Wg = W_[cg];
            // the wall pressure of the flux (consistent with the residual)
            Real p = 0.0;
            switch (seg.side) {
                case bc::Side::IMin: p = wallPI_[m.iface(0, k)]; break;
                case bc::Side::IMax: p = wallPI_[m.iface(m.ni, k)]; break;
                case bc::Side::JMin: p = wallPJ_[m.jface(k, 0)]; break;
                case bc::Side::JMax: p = wallPJ_[m.jface(k, m.nj)]; break;
            }
            Vec2 traction = -(p - pInf) * S;
            Real tauWall = 0.0;
            if (visc_.enabled() && seg.type == bc::Type::NoSlipWall) {
                const auto g = viscous::faceGradient(Wi, Wg, grad_[ci], grad_[cg], m.centroid[ci], m.centroid[cg], gas_.gamma);
                const Real T = 0.5 * (viscous::temperature(Wi, gas_.gamma) + viscous::temperature(Wg, gas_.gamma));
                const auto t = viscous::stress(g, visc_.viscosity(T));
                const Vec2 tn{t.xx * n.x + t.xy * n.y, t.xy * n.x + t.yy * n.y};
                traction = traction + norm(S) * tn;
                tauWall = dot(tn, Vec2{n.y, -n.x});
            }
            const Vec2 xf = bc::faceCentre(m, seg.side, k);
            out.force = out.force + traction;
            out.moment += cross(xf - refPoint, traction);
            out.surface.push_back({xf, n, p, tauWall, s});
        }
    }
    return out;
}

}  // namespace cfd2d::solver

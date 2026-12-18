// Spalart-Allmaras transport of nu~ in FlowSolver (loosely coupled).
//
// After each mean-flow step the nu~ equation is advanced once, implicitly, with the mean-flow local
// time step and the new mean-flow state. Discretization (cell-centred, per cell c with volume V):
//   R_c = sum_f min(U_f, 0) (nu~_nb - nu~_c)                         first-order upwind convection,
//                                                                   non-conservative form (U_f = u_f . S)
//       - 1/sigma sum_f D_f grad(nu~)_f . S                          D_f = nu_f + nu~_f (SA-neg: fn)
//       - V [ cb2/sigma |grad nu~_c|^2 + P - D ]                     sources (turbulence::source)
//   (V/dt + dR/dnu~) dnu~ = -R, dR/dnu~ ~ upwind + diffusion coefficients and the negative part of
//   d(P - D)/dnu~ (by a difference), solved by symmetric Gauss-Seidel.
// Face gradients as for the mean-flow viscous terms (average of Green-Gauss cell gradients with the
// component along the centroid line replaced by the direct difference).
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "bc/boundary.hpp"
#include "solver/flow_solver.hpp"
#include "turbulence/spalart_allmaras.hpp"

namespace cfd2d::solver {

namespace {

Real pointSegmentDistance(Vec2 p, Vec2 a, Vec2 b) {
    const Vec2 ab = b - a, ap = p - a;
    const Real t = std::clamp(dot(ap, ab) / dot(ab, ab), 0.0, 1.0);
    return norm(ap - t * ab);
}

}  // namespace

void FlowSolver::initTurbulence() {
    const auto& m = mesh_;
    const int n = m.cellCount();
    nut_.assign(n, 0.0);
    muT_.assign(n, 0.0);
    nutRes_.assign(n, 0.0);
    nutJac_.assign(n, 0.0);
    nutDelta_.assign(n, 0.0);
    nutCoef_.assign(n, {});
    nutGrad_.assign(n, Vec2{});
    nuInf_ = visc_.viscosity(1.0) / bcs_.freeStream.rho;
    // wall distance: to the nearest no-slip wall face (brute force over the wall faces)
    std::vector<std::pair<Vec2, Vec2>> faces;
    for (const auto& seg : bcs_.segments) {
        if (seg.type != bc::Type::NoSlipWall) continue;
        const int end = seg.end < 0 ? bc::sideLength(m, seg.side) : seg.end;
        for (int k = seg.begin; k < end; ++k) {
            switch (seg.side) {
                case bc::Side::IMin: faces.push_back({m.node(0, k), m.node(0, k + 1)}); break;
                case bc::Side::IMax: faces.push_back({m.node(m.ni, k), m.node(m.ni, k + 1)}); break;
                case bc::Side::JMin: faces.push_back({m.node(k, 0), m.node(k + 1, 0)}); break;
                case bc::Side::JMax: faces.push_back({m.node(k, m.nj), m.node(k + 1, m.nj)}); break;
            }
        }
    }
    if (faces.empty()) throw std::runtime_error("solver: turbulence needs a no-slip wall");
    wallDist_.assign(n, 0.0);
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            Real d = std::numeric_limits<Real>::max();
            for (const auto& f : faces) d = std::min(d, pointSegmentDistance(m.centroid[c], f.first, f.second));
            wallDist_[c] = d;
        }
}

void FlowSolver::turbulenceGhosts() {
    const auto& m = mesh_;
    const Real nutInf = opt_.nuTildeFarfield * nuInf_;
    for (const auto& seg : bcs_.segments) {
        const int end = seg.end < 0 ? bc::sideLength(m, seg.side) : seg.end;
        for (int k = seg.begin; k < end; ++k) {
            const Vec2 Sin = bc::inwardArea(m, seg.side, k);
            for (int layer = 0; layer < mesh::kGhost; ++layer) {
                const int g = bc::ghostCell(m, seg.side, k, layer);
                const int in = bc::interiorCell(m, seg.side, k, layer);
                const int in0 = bc::interiorCell(m, seg.side, k, 0);
                Real v = nut_[in0];
                switch (seg.type) {
                    case bc::Type::NoSlipWall: v = -nut_[in]; break;  // nu~ = 0 at the wall face
                    case bc::Type::Farfield:
                    case bc::Type::SupersonicInflow:
                    case bc::Type::Dirichlet: {
                        const Prim& W = W_[in0];
                        if (W.u * Sin.x + W.v * Sin.y > 0.0 || seg.type != bc::Type::Farfield) v = nutInf;  // inflow
                        break;
                    }
                    case bc::Type::Periodic:
                        v = nut_[seg.side == bc::Side::IMin ? m.cell(m.ni - 1 - layer, k) : m.cell(layer, k)];
                        break;
                    case bc::Type::Cut: v = nut_[bc::cutPartner(m, seg.side, k, layer)]; break;
                    default: v = nut_[in]; break;  // symmetry, slip wall, outlets: zero normal gradient
                }
                nut_[g] = v;
            }
        }
    }
}

void FlowSolver::updateEddyViscosity() {
    const auto& m = mesh_;
    for (int j = -mesh::kGhost; j < m.nj + mesh::kGhost; ++j)
        for (int i = -mesh::kGhost; i < m.ni + mesh::kGhost; ++i) {
            if ((i < 0 || i >= m.ni) && (j < 0 || j >= m.nj)) continue;  // corners
            const int c = m.cell(i, j);
            const Prim& W = W_[c];
            if (!(W.rho > 0.0)) continue;
            const Real nu = visc_.viscosity(viscous::temperature(W, gas_.gamma)) / W.rho;
            muT_[c] = turbulence::eddyViscosity(W.rho, nut_[c], nu);
        }
}

void FlowSolver::saResidual() {
    // needs W_ (incl. ghosts), grad_ (velocity gradients) and the nu~ ghosts of the current state
    using C = turbulence::SAConstants;
    const auto& m = mesh_;
    auto nuOf = [&](int c) { return visc_.viscosity(viscous::temperature(W_[c], gas_.gamma)) / W_[c].rho; };
    // Green-Gauss gradient of nu~
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            Vec2 sum{};
            sum = sum - 0.5 * (nut_[c] + nut_[m.cell(i - 1, j)]) * m.Si[m.iface(i, j)];
            sum = sum + 0.5 * (nut_[c] + nut_[m.cell(i + 1, j)]) * m.Si[m.iface(i + 1, j)];
            sum = sum - 0.5 * (nut_[c] + nut_[m.cell(i, j - 1)]) * m.Sj[m.jface(i, j)];
            sum = sum + 0.5 * (nut_[c] + nut_[m.cell(i, j + 1)]) * m.Sj[m.jface(i, j + 1)];
            nutGrad_[c] = (1.0 / m.volume[c]) * sum;
        }
    for (int i = 0; i < m.ni; ++i)
        for (int g : {m.cell(i, -1), m.cell(i, m.nj)})
            if (ghostPartner_[g] >= 0) nutGrad_[g] = nutGrad_[ghostPartner_[g]];
    const int di[4] = {-1, 1, 0, 0}, dj[4] = {0, 0, -1, 1};
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            const Real V = m.volume[c];
            const Real nuc = nuOf(c);
            Real R = 0.0, jac = 0.0;
            for (int k = 0; k < 4; ++k) {
                const int nb = m.cell(i + di[k], j + dj[k]);
                const Vec2 S = k == 0 ? -m.Si[m.iface(i, j)] : k == 1 ? m.Si[m.iface(i + 1, j)]
                             : k == 2 ? -m.Sj[m.jface(i, j)] : m.Sj[m.jface(i, j + 1)];
                const Real Un = 0.5 * ((W_[c].u + W_[nb].u) * S.x + (W_[c].v + W_[nb].v) * S.y);
                const Real conv = std::min(Un, 0.0);
                R += conv * (nut_[nb] - nut_[c]);
                // diffusion: face gradient with the edge-normal correction
                const Vec2 d = m.centroid[nb] - m.centroid[c];
                const Real dd = norm(d);
                const Vec2 e = (1.0 / dd) * d;
                const bool interiorNb = m.interior(i + di[k], j + dj[k]);
                const Vec2 gAvg = 0.5 * (nutGrad_[c] + (interiorNb || ghostPartner_[nb] >= 0 ? nutGrad_[nb] : nutGrad_[c]));
                const Vec2 gf = gAvg + ((nut_[nb] - nut_[c]) / dd - dot(gAvg, e)) * e;
                const Real D = turbulence::diffusivity(0.5 * (nut_[c] + nut_[nb]), 0.5 * (nuc + nuOf(nb))) / C::sigma;
                R -= D * dot(gf, S);
                const Real a = -conv + D * dot(S, S) / std::max(dot(S, d), 1e-300);
                nutCoef_[c][k] = interiorNb || ghostPartner_[nb] >= 0 ? a : 0.0;
                jac += a;
            }
            // sources: vorticity magnitude from the mean-flow cell gradients
            const Real Sv = std::fabs(grad_[c].v.x - grad_[c].u.y);
            const Real dw = wallDist_[c];
            const Real src = turbulence::source(nut_[c], nuc, Sv, dw, opt_.saFt2);
            const Real h = 1e-6 * (std::fabs(nut_[c]) + nuc);
            const Real dsrc = (turbulence::source(nut_[c] + h, nuc, Sv, dw, opt_.saFt2) - src) / h;
            R -= V * (C::cb2 / C::sigma * dot(nutGrad_[c], nutGrad_[c]) + src);
            if (dualTime()) {
                R += V / opt_.physicalDt * timeDerivative(nut_[c], nutn_[c], nutnm1_[c]);
                jac += timeDiagonal(c);
            }
            nutRes_[c] = R;
            nutJac_[c] = jac + V * std::max(0.0, -dsrc);
        }
}

Real FlowSolver::saRms() const {
    const auto& m = mesh_;
    Real sum2 = 0.0;
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            const Real r = nutRes_[c] / m.volume[c];
            sum2 += r * r;
        }
    return std::sqrt(sum2 / (static_cast<Real>(m.ni) * m.nj));
}

void FlowSolver::saSolve(const std::vector<Real>& rhs, std::vector<Real>& x, const std::vector<Real>& jac,
                         const std::vector<std::array<Real, 4>>& coef, Real dtScale) const {
    // (V / (dtScale dt) + jac) x - sum_nb coef x_nb = rhs, symmetric Gauss-Seidel
    const auto& m = mesh_;
    const int di[4] = {-1, 1, 0, 0}, dj[4] = {0, 0, -1, 1};
    x.assign(rhs.size(), 0.0);
    auto relax = [&](int i, int j) {
        const int c = m.cell(i, j);
        Real r = rhs[c];
        for (int k = 0; k < 4; ++k)
            if (coef[c][k] != 0.0) r += coef[c][k] * x[implicitNeighbour(i + di[k], j + dj[k])];
        x[c] = r / (m.volume[c] / (dtScale * dt_[c]) + jac[c]);
    };
    if (opt_.integrator == Integrator::Newton && opt_.newtonBlockLines) {  // symmetric line Gauss-Seidel, each j-line solved exactly
        std::vector<Real> up(m.nj), y(m.nj);
        auto line = [&](int i) {
            for (int j = 0; j < m.nj; ++j) {
                const int c = m.cell(i, j);
                Real r = rhs[c], d = m.volume[c] / (dtScale * dt_[c]) + jac[c];
                for (int k = 0; k < 4; ++k) {
                    if (coef[c][k] == 0.0 || (k == 2 && j > 0) || (k == 3 && j < m.nj - 1)) continue;
                    r += coef[c][k] * x[implicitNeighbour(i + di[k], j + dj[k])];
                }
                if (j > 0) {
                    r += coef[c][2] * y[j - 1];
                    d -= coef[c][2] * up[j - 1];
                }
                y[j] = r / d;
                up[j] = coef[c][3] / d;
            }
            for (int j = m.nj - 2; j >= 0; --j) y[j] += up[j] * y[j + 1];
            for (int j = 0; j < m.nj; ++j) x[m.cell(i, j)] = y[j];
        };
        for (int s = 0; s < opt_.saSweeps; ++s) {
            for (int i = 0; i < m.ni; ++i) line(i);
            for (int i = m.ni - 1; i >= 0; --i) line(i);
        }
        return;
    }
    for (int s = 0; s < opt_.saSweeps; ++s) {
        for (int j = 0; j < m.nj; ++j)
            for (int i = 0; i < m.ni; ++i) relax(i, j);
        for (int j = m.nj - 1; j >= 0; --j)
            for (int i = m.ni - 1; i >= 0; --i) relax(i, j);
    }
}

Real FlowSolver::turbulenceStep() {
    // loosely coupled: one implicit nu~ update at the new mean-flow state
    const auto& m = mesh_;
    primitivesAndGhosts(U_);
    computeGradients();
    turbulenceGhosts();
    saResidual();
    const Real res = saRms();
    const Real dtScale = opt_.saCflMax > 0.0 && lastCfl_ > opt_.saCflMax ? opt_.saCflMax / lastCfl_ : 1.0;
    std::vector<Real> rhs(nutRes_.size());
    for (size_t c = 0; c < rhs.size(); ++c) rhs[c] = -nutRes_[c];
    saSolve(rhs, nutDelta_, nutJac_, nutCoef_, dtScale);
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) nut_[m.cell(i, j)] += nutDelta_[m.cell(i, j)];
    turbulenceGhosts();
    updateEddyViscosity();
    return res;
}

}  // namespace cfd2d::solver

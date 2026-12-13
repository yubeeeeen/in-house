// MPI version of the MMS harness (docs/mpi_design.md).
//
// Same problem, discretization and pseudo-time schemes as verification/mms/mms_euler.cpp, on a
// domain split over MPI ranks (block or METIS partition, halo width 2).
//
// Bitwise reproducibility: every rank computes the faces of its cells from the same inputs, and
// each cell sums its face fluxes in the fixed order W, E, S, N -- the same order in which the
// serial harness accumulates them -- so explicit runs give the serial result bit for bit on any
// number of ranks. LU-SGS becomes block-Jacobi across ranks (neighbours on other ranks are
// treated explicitly), so only its converged solution matches the serial one.
//
// usage:
//   mpiexec -n P mms_mpi N [--scheme ...] [--limiter ...] [--vars ...] [--venkat-k K]
//        [--integrator rk4|lusgs] [--dt local|global] [--cfl C] [--lusgs-omega W]
//        [--init exact|uniform] [--tol T] [--max-iter K]
//        [--partition block|metis] [--no-overlap] [--dump FILE] [--timing]
// stdout (rank 0): the same CSV as mms_euler (N,h,iterations,residual,variable,L1,L2,Linf)
#include "common/scheme_options.hpp"
#include "flux/roe.hpp"
#include "mms/mms_problem.hpp"
#include "parallel/local_mesh.hpp"
#include "reconstruction/muscl.hpp"

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using namespace cfd2d;
using namespace cfd2d::mmsproblem;
namespace rc = cfd2d::reconstruction;
namespace par = cfd2d::parallel;

namespace {

static_assert(sizeof(Cons) == 4 * sizeof(double), "Cons is sent as 4 contiguous doubles");

struct Options {
    int n = 16;
    verification::SchemeOptions scheme;
    bool lusgs = false;
    bool globalDt = false;
    Real cfl = 1.5;
    Real omega = 1.0;
    Real tol = 1e-12;
    long maxIter = 2000000;
    bool uniformStart = false;
    std::string partition = "block";
    bool overlap = true;
    std::string dump;
    bool timing = false;
};

[[noreturn]] void usage(const char* prog, int rank) {
    if (rank == 0)
        std::fprintf(stderr,
                     "usage: mpiexec -n P %s N [--scheme first|muscl] [--limiter ...] [--vars ...] [--venkat-k K]\n"
                     "       [--integrator rk4|lusgs] [--dt local|global] [--cfl C] [--lusgs-omega W]\n"
                     "       [--init exact|uniform] [--tol T] [--max-iter K] [--partition block|metis]\n"
                     "       [--no-overlap] [--dump FILE] [--timing]\n",
                     prog);
    MPI_Finalize();
    std::exit(1);
}

Options parse(int argc, char** argv, int rank) {
    if (argc < 2) usage(argv[0], rank);
    Options o;
    o.n = std::atoi(argv[1]);
    for (int a = 2; a < argc; ++a) {
        const std::string s = argv[a];
        const bool hasValue = a + 1 < argc;
        bool bad = false;
        if (verification::parseSchemeOption(argc, argv, a, o.scheme, bad)) {
            if (bad) usage(argv[0], rank);
        } else if (s == "--integrator" && hasValue) {
            const std::string v = argv[++a];
            if (v == "rk4") o.lusgs = false;
            else if (v == "lusgs") o.lusgs = true;
            else usage(argv[0], rank);
        } else if (s == "--dt" && hasValue) {
            const std::string v = argv[++a];
            if (v == "local") o.globalDt = false;
            else if (v == "global") o.globalDt = true;
            else usage(argv[0], rank);
        } else if (s == "--init" && hasValue) {
            const std::string v = argv[++a];
            if (v == "exact") o.uniformStart = false;
            else if (v == "uniform") o.uniformStart = true;
            else usage(argv[0], rank);
        } else if (s == "--partition" && hasValue) {
            o.partition = argv[++a];
            if (o.partition != "block" && o.partition != "metis") usage(argv[0], rank);
        } else if (s == "--cfl" && hasValue) o.cfl = std::atof(argv[++a]);
        else if (s == "--lusgs-omega" && hasValue) o.omega = std::atof(argv[++a]);
        else if (s == "--tol" && hasValue) o.tol = std::atof(argv[++a]);
        else if (s == "--max-iter" && hasValue) o.maxIter = std::atol(argv[++a]);
        else if (s == "--dump" && hasValue) o.dump = argv[++a];
        else if (s == "--no-overlap") o.overlap = false;
        else if (s == "--timing") o.timing = true;
        else usage(argv[0], rank);
    }
    return o;
}

// ---- halo exchange: owned cells -> neighbours' halo blocks (received in place) ---------------
class HaloExchange {
public:
    explicit HaloExchange(const par::LocalMesh& m) : m_(m), sendBuf_(4 * m.sendCells.size()) {}

    void begin(std::vector<Cons>& U) {
        requests_.clear();
        for (size_t k = 0; k < m_.nbrRank.size(); ++k) {
            const int first = m_.recvOffset[k], count = m_.recvOffset[k + 1] - first;
            requests_.emplace_back();
            MPI_Irecv(&U[first].rho, 4 * count, MPI_DOUBLE, m_.nbrRank[k], 0, MPI_COMM_WORLD, &requests_.back());
        }
        for (size_t s = 0; s < m_.sendCells.size(); ++s) {
            const Cons& u = U[m_.sendCells[s]];
            sendBuf_[4 * s] = u.rho;
            sendBuf_[4 * s + 1] = u.rhou;
            sendBuf_[4 * s + 2] = u.rhov;
            sendBuf_[4 * s + 3] = u.rhoE;
        }
        for (size_t k = 0; k < m_.nbrRank.size(); ++k) {
            const int first = m_.sendOffset[k], count = m_.sendOffset[k + 1] - first;
            requests_.emplace_back();
            MPI_Isend(&sendBuf_[4 * first], 4 * count, MPI_DOUBLE, m_.nbrRank[k], 0, MPI_COMM_WORLD, &requests_.back());
        }
    }
    void end() { MPI_Waitall(static_cast<int>(requests_.size()), requests_.data(), MPI_STATUSES_IGNORE); }

private:
    const par::LocalMesh& m_;
    std::vector<double> sendBuf_;
    std::vector<MPI_Request> requests_;
};

// Send every owned cell's global id through the halo plan and check what arrives.
bool verifyHalo(const par::LocalMesh& m) {
    std::vector<Cons> ids(m.nLocal());
    for (int c = 0; c < m.nLocal(); ++c) ids[c] = Cons{static_cast<double>(m.globalId[c]), 0, 0, 0};
    for (int c = m.nOwned; c < m.nOwned + m.nHalo; ++c) ids[c].rho = -1.0;
    HaloExchange x(m);
    x.begin(ids);
    x.end();
    bool ok = true;
    for (int c = m.nOwned; c < m.nOwned + m.nHalo; ++c) ok &= ids[c].rho == static_cast<double>(m.globalId[c]);
    int okInt = ok ? 1 : 0, all = 0;
    MPI_Allreduce(&okInt, &all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    return all == 1;
}

// ---- residual on the local mesh, overlapping the halo exchange with interior work ------------
class Residual {
public:
    Residual(const par::LocalMesh& m, const Options& o, const Grid& g) : m_(m), o_(o), g_(g), halo_(m) {
        W_.resize(m.nLocal());
        for (auto& s : slope_) s.resize(m.nLocal());
        F_.resize(m.faces.size());
        for (int f = 0; f < static_cast<int>(m.faces.size()); ++f)
            (m.faces[f].usesHalo ? lateFaces_ : earlyFaces_).push_back(f);
    }

    void compute(std::vector<Cons>& U, const std::vector<Cons>& Savg, std::vector<Cons>& R) {
        halo_.begin(U);
        if (!o_.overlap) halo_.end();
        for (int c = 0; c < m_.nOwned; ++c) W_[c] = gas.toPrimitive(U[c]);
        for (int c = m_.nOwned + m_.nHalo; c < m_.nLocal(); ++c) W_[c] = gas.toPrimitive(U[c]);
        slopes(m_.slopeEarly);
        for (int f : earlyFaces_) F_[f] = faceFlux(m_.faces[f]);
        if (o_.overlap) halo_.end();
        for (int c = m_.nOwned; c < m_.nOwned + m_.nHalo; ++c) W_[c] = gas.toPrimitive(U[c]);
        slopes(m_.slopeLate);
        for (int f : lateFaces_) F_[f] = faceFlux(m_.faces[f]);

        // gather in the fixed order W, E, S, N (same rounding as the serial face loop)
        for (int c = 0; c < m_.nOwned; ++c) {
            const auto& cf = m_.cellFaces[c];
            Cons r{};
            r = r - F_[cf[0]];
            r = r + F_[cf[1]];
            r = r - F_[cf[2]];
            r = r + F_[cf[3]];
            R[c] = r - g_.volume() * Savg[c];
        }
    }

private:
    void slopes(const std::array<std::vector<int>, 2>& cells) {
        if (!o_.scheme.muscl) return;
        for (int dir = 0; dir < 2; ++dir) {
            const Vec2 n = dir == 0 ? Vec2{1.0, 0.0} : Vec2{0.0, 1.0};
            for (int c : cells[dir]) {
                const int i = m_.ci[c], j = m_.cj[c];
                const int di = dir == 0 ? 1 : 0, dj = dir == 1 ? 1 : 0;
                const int lo = localOf(i - di, j - dj), hi = localOf(i + di, j + dj);
                slope_[dir][c] = rc::cellSlope(W_[lo], W_[c], W_[hi], n, g_.h, gas, o_.scheme.recon);
            }
        }
    }
    int localOf(int i, int j) {  // neighbours of slope cells are always local
        if (localIndex_.empty()) {
            localIndex_.assign(static_cast<size_t>(g_.size()), -1);
            for (int c = 0; c < m_.nLocal(); ++c) localIndex_[static_cast<size_t>(m_.globalId[c])] = c;
        }
        return localIndex_[static_cast<size_t>(g_.index(i, j))];
    }
    Cons faceFlux(const par::LocalFace& f) const {
        const Vec2 S = f.dir == 0 ? Vec2{g_.h, 0.0} : Vec2{0.0, g_.h};
        if (!o_.scheme.muscl) return flux::roeFlux(W_[f.L], W_[f.R], S, gas);
        const rc::FaceStates s =
            rc::faceStatesFromSlopes(W_[f.L], slope_[f.dir][f.L], W_[f.R], slope_[f.dir][f.R]);
        return flux::roeFlux(s.left, s.right, S, gas);
    }

    const par::LocalMesh& m_;
    const Options& o_;
    const Grid& g_;
    HaloExchange halo_;
    std::vector<Prim> W_;
    std::array<std::vector<rc::Vec4>, 2> slope_;
    std::vector<Cons> F_;
    std::vector<int> earlyFaces_, lateFaces_;
    std::vector<int> localIndex_;
};

Real residualNorm(const par::LocalMesh& m, const Grid& g, const std::vector<Cons>& R) {
    double s[4] = {0, 0, 0, 0}, all[4];
    for (int c = 0; c < m.nOwned; ++c) {
        const auto r = components(R[c]);
        for (int k = 0; k < 4; ++k) s[k] += (r[k] / g.volume()) * (r[k] / g.volume());
    }
    MPI_Allreduce(s, all, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    Real worst = 0.0;
    for (int k = 0; k < 4; ++k) worst = std::max(worst, std::sqrt(all[k] / (g.n * g.n)));
    return worst;
}

void timeSteps(const par::LocalMesh& m, const Grid& g, const std::vector<Cons>& U, const Options& o,
               std::vector<Real>& dt) {
    Real dtMin = 1e300;
    for (int c = 0; c < m.nOwned; ++c) {
        dt[c] = localTimeStep(g, U[c], o.cfl);
        dtMin = std::min(dtMin, dt[c]);
    }
    if (o.globalDt) {
        Real all = 0;
        MPI_Allreduce(&dtMin, &all, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
        for (int c = 0; c < m.nOwned; ++c) dt[c] = all;
    }
}

// LU-SGS with block-Jacobi coupling between ranks: only owned neighbours enter the sweeps.
// On one rank this is the serial lusgsUpdate operation for operation.
int lusgsUpdate(const par::LocalMesh& m, const Grid& g, std::vector<Cons>& U, const std::vector<Cons>& R,
                const std::vector<Real>& dt, Real omega, std::vector<Cons>& dU, std::vector<Real>& diag,
                std::vector<std::array<Real, 4>>& lambda) {
    std::fill(dU.begin(), dU.end(), Cons{});
    for (int c = 0; c < m.nOwned; ++c) {
        Real sum = 0.0;
        for (int k = 0; k < 4; ++k) {
            lambda[c][k] = faceSpectralRadius(U[c], U[m.cellNbr[c][k]], kNeighbours[k].n);
            sum += lambda[c][k] * g.h;
        }
        diag[c] = g.volume() / dt[c] + 0.5 * omega * sum;
    }
    for (int c = 0; c < m.nOwned; ++c) {  // forward: west and south neighbours
        Cons rhs = -1.0 * R[c];
        for (int k : {0, 2}) {
            const int nb = m.cellNbr[c][k];
            if (!m.isOwned(nb)) continue;
            rhs = rhs - offDiagonal(U[nb], dU[nb], lambda[c][k], kNeighbours[k].n, g.h, omega);
        }
        dU[c] = (1.0 / diag[c]) * rhs;
    }
    for (int c = m.nOwned - 1; c >= 0; --c) {  // backward: east and north neighbours
        Cons corr{};
        for (int k : {1, 3}) {
            const int nb = m.cellNbr[c][k];
            if (!m.isOwned(nb)) continue;
            corr = corr + offDiagonal(U[nb], dU[nb], lambda[c][k], kNeighbours[k].n, g.h, omega);
        }
        dU[c] = dU[c] - (1.0 / diag[c]) * corr;
    }
    int bad = 0;
    for (int c = 0; c < m.nOwned; ++c)
        if (!positiveUpdate(U[c], dU[c])) ++bad;
    return bad;
}

} // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    const Options opt = parse(argc, argv, rank);
    const Grid g(opt.n);

    // ---- partition on rank 0, broadcast ------------------------------------------------------
    std::vector<int> part(static_cast<size_t>(opt.n) * opt.n);
    if (rank == 0) {
        if (opt.partition == "metis" && !par::metisAvailable()) {
            std::fprintf(stderr, "built without METIS\n");
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        part = opt.partition == "metis" ? par::metisPartition(opt.n, size) : par::blockPartition(opt.n, size);
    }
    MPI_Bcast(part.data(), static_cast<int>(part.size()), MPI_INT, 0, MPI_COMM_WORLD);
    const par::LocalMesh m = par::buildLocalMesh(opt.n, part, rank);
    if (!verifyHalo(m)) {
        if (rank == 0) std::fprintf(stderr, "halo plan verification failed\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    // ---- initial state, exact ghosts, source ---------------------------------------------------
    std::vector<Cons> U(m.nLocal()), Savg(m.nLocal()), R(m.nLocal());
    for (int c = 0; c < m.nLocal(); ++c) {
        U[c] = cellAverage(g, m.ci[c], m.cj[c], exactConservative);
        Savg[c] = cellAverage(g, m.ci[c], m.cj[c], sourceTerm);
    }
    if (opt.uniformStart) {
        const Cons Ubar = gas.toConservative(Prim{1.0, 0.4, 0.3, 1.0 / gas.gamma});
        for (int c = 0; c < m.nOwned + m.nHalo; ++c) U[c] = Ubar;
    }

    // ---- pseudo-time iteration (same structure as the serial harness) -------------------------
    Residual residual(m, opt, g);
    const Real alpha[4] = {0.25, 1.0 / 3.0, 0.5, 1.0};
    std::vector<Cons> U0(m.nLocal()), dU(m.nLocal());
    std::vector<Real> dt(m.nLocal(), 0.0), diag(m.nLocal(), 0.0);
    std::vector<std::array<Real, 4>> lambda(m.nLocal());
    long iter = 0;
    Real res = 0.0;
    MPI_Barrier(MPI_COMM_WORLD);
    const double t0 = MPI_Wtime();
    for (iter = 1; iter <= opt.maxIter; ++iter) {
        timeSteps(m, g, U, opt, dt);
        residual.compute(U, Savg, R);
        res = residualNorm(m, g, R);
        if (!std::isfinite(res)) {
            if (rank == 0) std::fprintf(stderr, "diverged at iteration %ld\n", iter);
            MPI_Abort(MPI_COMM_WORLD, 2);
        }
        if (res < opt.tol) break;
        if (opt.lusgs) {
            lusgsUpdate(m, g, U, R, dt, opt.omega, dU, diag, lambda);
        } else {
            U0 = U;
            for (int stage = 0; stage < 4; ++stage) {
                if (stage > 0) residual.compute(U, Savg, R);
                for (int c = 0; c < m.nOwned; ++c) U[c] = U0[c] - (alpha[stage] * dt[c] / g.volume()) * R[c];
            }
        }
    }
    MPI_Barrier(MPI_COMM_WORLD);
    const double seconds = MPI_Wtime() - t0;
    const long done = std::min(iter, opt.maxIter);
    if (rank == 0 && opt.timing)
        std::fprintf(stderr, "timing ranks=%d n=%d iterations=%ld seconds=%.6f per_iteration=%.6e\n", size, opt.n,
                     done, seconds, seconds / static_cast<double>(done));
    if (rank == 0 && res >= opt.tol && opt.tol > 0)
        std::fprintf(stderr, "warning: N=%d not converged, residual %.3e after %ld iterations\n", opt.n, res,
                     opt.maxIter);

    // ---- gather the owned states to rank 0 (by global id) --------------------------------------
    const int nOwned = m.nOwned;
    std::vector<int> counts(size), displs(size);
    MPI_Gather(&nOwned, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);
    int total = 0;
    for (int r = 0; r < size; ++r) { displs[r] = total; total += counts[r]; }
    std::vector<int> gids(rank == 0 ? total : 0);
    std::vector<Cons> states(rank == 0 ? total : 0);
    MPI_Gatherv(m.globalId.data(), nOwned, MPI_INT, gids.data(), counts.data(), displs.data(), MPI_INT, 0,
                MPI_COMM_WORLD);
    std::vector<int> counts4(size), displs4(size);
    for (int r = 0; r < size; ++r) { counts4[r] = 4 * counts[r]; displs4[r] = 4 * displs[r]; }
    MPI_Gatherv(&U[0].rho, 4 * nOwned, MPI_DOUBLE, rank == 0 ? &states[0].rho : nullptr, counts4.data(),
                displs4.data(), MPI_DOUBLE, 0, MPI_COMM_WORLD);

    if (rank == 0) {
        std::vector<Cons> full(static_cast<size_t>(g.size()));
        for (int k = 0; k < total; ++k) full[static_cast<size_t>(gids[k])] = states[k];
        if (!opt.dump.empty()) {  // same format and order as mms_euler --dump
            std::FILE* f = std::fopen(opt.dump.c_str(), "w");
            for (int j = 0; j < g.n; ++j)
                for (int i = 0; i < g.n; ++i) {
                    const Cons& u = full[g.index(i, j)];
                    std::fprintf(f, "%.17e %.17e %.17e %.17e\n", u.rho, u.rhou, u.rhov, u.rhoE);
                }
            std::fclose(f);
        }
        const char* names[4] = {"rho", "rhou", "rhov", "rhoE"};
        for (int k = 0; k < 4; ++k) {
            Real l1 = 0, l2 = 0, linf = 0;
            for (int j = 0; j < g.n; ++j)
                for (int i = 0; i < g.n; ++i) {
                    const Cons e = full[g.index(i, j)] - cellAverage(g, i, j, exactConservative);
                    const Real v = std::fabs(components(e)[k]);
                    l1 += v;
                    l2 += v * v;
                    linf = std::max(linf, v);
                }
            const Real cells = static_cast<Real>(g.n) * g.n;
            std::printf("%d,%.10e,%ld,%.3e,%s,%.10e,%.10e,%.10e\n", g.n, g.h, iter, res, names[k], l1 / cells,
                        std::sqrt(l2 / cells), linf);
        }
    }
    MPI_Finalize();
    return 0;
}

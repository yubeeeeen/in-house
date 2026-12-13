#include "parallel/local_mesh.hpp"

#include "mms/mms_problem.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>

#ifdef CFD2D_WITH_METIS
#include <metis.h>
#endif

namespace cfd2d::parallel {

namespace {

// offsets of the cells a residual on cell (i, j) can touch: star stencil of radius 2
const int kStar[8][2] = {{-1, 0}, {1, 0}, {-2, 0}, {2, 0}, {0, -1}, {0, 1}, {0, -2}, {0, 2}};

bool interior(int n, int i, int j) { return i >= 0 && i < n && j >= 0 && j < n; }

} // namespace

// ---------------------------------------------------------------------------------------------
// partitioning
// ---------------------------------------------------------------------------------------------
std::vector<int> blockPartition(int n, int nranks) {
    // px * py = nranks with px and py as close as possible
    int px = static_cast<int>(std::sqrt(static_cast<double>(nranks)));
    while (nranks % px != 0) --px;
    const int py = nranks / px;
    std::vector<int> part(static_cast<size_t>(n) * n);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const int bx = static_cast<int>(static_cast<long>(i) * px / n);
            const int by = static_cast<int>(static_cast<long>(j) * py / n);
            part[static_cast<size_t>(j) * n + i] = by * px + bx;
        }
    return part;
}

bool metisAvailable() {
#ifdef CFD2D_WITH_METIS
    return true;
#else
    return false;
#endif
}

std::vector<int> metisPartition(int n, int nranks) {
    std::vector<int> part(static_cast<size_t>(n) * n, 0);
    if (nranks == 1) return part;
#ifdef CFD2D_WITH_METIS
    // 4-neighbour graph of the interior cells, vertex = j * n + i
    std::vector<idx_t> xadj{0}, adjncy;
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const int nb[4][2] = {{i - 1, j}, {i + 1, j}, {i, j - 1}, {i, j + 1}};
            for (const auto& q : nb)
                if (interior(n, q[0], q[1])) adjncy.push_back(static_cast<idx_t>(q[1]) * n + q[0]);
            xadj.push_back(static_cast<idx_t>(adjncy.size()));
        }
    idx_t nv = static_cast<idx_t>(n) * n, ncon = 1, np = nranks, cut = 0;
    idx_t options[METIS_NOPTIONS];
    METIS_SetDefaultOptions(options);
    options[METIS_OPTION_SEED] = 1;  // deterministic
    std::vector<idx_t> p(static_cast<size_t>(nv));
    const int status = METIS_PartGraphKway(&nv, &ncon, xadj.data(), adjncy.data(), nullptr, nullptr, nullptr, &np,
                                           nullptr, nullptr, options, &cut, p.data());
    if (status != METIS_OK) throw std::runtime_error("METIS_PartGraphKway failed");
    for (size_t c = 0; c < p.size(); ++c) part[c] = static_cast<int>(p[c]);
    return part;
#else
    throw std::runtime_error("built without METIS (configure with -DCFD2D_METIS_DIR=...)");
#endif
}

// ---------------------------------------------------------------------------------------------
// local mesh
// ---------------------------------------------------------------------------------------------
LocalMesh buildLocalMesh(int n, const std::vector<int>& part, int rank) {
    const mmsproblem::Grid g(n);
    auto owner = [&](int i, int j) { return part[static_cast<size_t>(j) * n + i]; };

    LocalMesh m;
    m.n = n;
    m.rank = rank;

    // owned cells in lexicographic order; collect every cell the residual stencils touch
    std::vector<std::pair<int, int>> owned;
    std::set<std::tuple<int, int, int>> halo;  // (owner rank, global id, packed ij)
    std::set<int> boundary;                    // global id
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            if (owner(i, j) != rank) continue;
            owned.emplace_back(i, j);
            for (const auto& d : kStar) {
                const int ii = i + d[0], jj = j + d[1];
                if (!interior(n, ii, jj)) boundary.insert(g.index(ii, jj));
                else if (owner(ii, jj) != rank) halo.insert({owner(ii, jj), g.index(ii, jj), 0});
            }
        }

    std::vector<int> local(static_cast<size_t>(g.size()), -1);  // global id -> local index
    auto add = [&](int gid) {
        local[static_cast<size_t>(gid)] = static_cast<int>(m.globalId.size());
        m.globalId.push_back(gid);
        const int w = n + 2 * mmsproblem::kGhost;
        m.ci.push_back(gid % w - mmsproblem::kGhost);
        m.cj.push_back(gid / w - mmsproblem::kGhost);
    };
    for (const auto& [i, j] : owned) add(g.index(i, j));
    m.nOwned = static_cast<int>(owned.size());
    int lastRank = -1;
    for (const auto& [r, gid, unused] : halo) {
        (void)unused;
        if (r != lastRank) {
            m.nbrRank.push_back(r);
            m.recvOffset.push_back(static_cast<int>(m.globalId.size()));
            lastRank = r;
        }
        add(gid);
    }
    m.recvOffset.push_back(static_cast<int>(m.globalId.size()));
    m.nHalo = static_cast<int>(halo.size());
    for (int gid : boundary) add(gid);
    m.nBoundary = static_cast<int>(boundary.size());
    auto L = [&](int i, int j) { return local[static_cast<size_t>(g.index(i, j))]; };

    // faces touching owned cells, each stored once; per owned cell W, E, S, N
    std::map<std::tuple<int, int, int>, int> faceOf;  // (dir, i of R, j of R) -> face
    auto face = [&](int dir, int iR, int jR) {
        const auto key = std::make_tuple(dir, iR, jR);
        auto it = faceOf.find(key);
        if (it != faceOf.end()) return it->second;
        LocalFace f;
        f.dir = dir;
        const int di = dir == 0 ? 1 : 0, dj = dir == 1 ? 1 : 0;
        f.LL = L(iR - 2 * di, jR - 2 * dj);
        f.L = L(iR - di, jR - dj);
        f.R = L(iR, jR);
        f.RR = L(iR + di, jR + dj);
        if (f.LL < 0 || f.L < 0 || f.R < 0 || f.RR < 0) throw std::logic_error("face stencil cell missing");
        f.usesHalo = m.isHalo(f.LL) || m.isHalo(f.L) || m.isHalo(f.R) || m.isHalo(f.RR);
        const int idx = static_cast<int>(m.faces.size());
        m.faces.push_back(f);
        faceOf.emplace(key, idx);
        return idx;
    };
    for (const auto& [i, j] : owned) {
        m.cellFaces.push_back({face(0, i, j), face(0, i + 1, j), face(1, i, j), face(1, i, j + 1)});
        m.cellNbr.push_back({L(i - 1, j), L(i + 1, j), L(i, j - 1), L(i, j + 1)});
    }

    // cells that need a slope along each direction (L or R of a face in that direction)
    for (int dir = 0; dir < 2; ++dir) {
        std::set<int> cells;
        for (const auto& f : m.faces)
            if (f.dir == dir) { cells.insert(f.L); cells.insert(f.R); }
        const int di = dir == 0 ? 1 : 0, dj = dir == 1 ? 1 : 0;
        for (int c : cells) {
            const int i = m.ci[c], j = m.cj[c];
            const bool late = m.isHalo(c) || m.isHalo(L(i - di, j - dj)) || m.isHalo(L(i + di, j + dj));
            (late ? m.slopeLate : m.slopeEarly)[dir].push_back(c);
        }
    }

    // send plan: an owned cell goes to every other rank owning a cell within its star stencil
    // (the stencil relation is symmetric, so this is exactly that rank's halo from us)
    std::map<int, std::vector<int>> send;
    for (int c = 0; c < m.nOwned; ++c) {
        std::set<int> ranks;
        for (const auto& d : kStar) {
            const int ii = m.ci[c] + d[0], jj = m.cj[c] + d[1];
            if (interior(n, ii, jj) && owner(ii, jj) != rank) ranks.insert(owner(ii, jj));
        }
        for (int r : ranks) send[r].push_back(c);  // ascending local index = ascending global id
    }
    std::vector<int> sendRanks;
    for (const auto& [r, cells] : send) sendRanks.push_back(r);
    if (sendRanks != m.nbrRank) throw std::logic_error("halo neighbours are not symmetric");
    m.sendOffset.push_back(0);
    for (int r : m.nbrRank) {
        m.sendCells.insert(m.sendCells.end(), send[r].begin(), send[r].end());
        m.sendOffset.push_back(static_cast<int>(m.sendCells.size()));
    }
    return m;
}

} // namespace cfd2d::parallel

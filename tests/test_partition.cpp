// Partition / halo consistency for the MPI decomposition (verification/parallel/local_mesh.*).
// Builds the local meshes of all ranks in one process and checks them against each other.
#include "parallel/local_mesh.hpp"

#include "doctest/doctest.h"

#include <set>
#include <vector>

using namespace cfd2d::parallel;

namespace {

void checkDecomposition(int n, const std::vector<int>& part, int nranks) {
    std::vector<LocalMesh> mesh;
    for (int r = 0; r < nranks; ++r) mesh.push_back(buildLocalMesh(n, part, r));

    // every interior cell is owned exactly once
    std::multiset<int> owned;
    for (const auto& m : mesh)
        for (int c = 0; c < m.nOwned; ++c) owned.insert(m.globalId[c]);
    CHECK(owned.size() == static_cast<size_t>(n) * n);
    CHECK(std::set<int>(owned.begin(), owned.end()).size() == owned.size());

    for (const auto& m : mesh) {
        CAPTURE(m.rank);
        if (nranks == 1) CHECK(m.nHalo == 0);
        // what rank r sends to q is exactly q's halo block from r, in the same order
        for (size_t k = 0; k < m.nbrRank.size(); ++k) {
            const LocalMesh& q = mesh[static_cast<size_t>(m.nbrRank[k])];
            std::vector<int> sent;
            for (int s = m.sendOffset[k]; s < m.sendOffset[k + 1]; ++s) sent.push_back(m.globalId[m.sendCells[s]]);
            std::vector<int> expected;
            for (size_t kq = 0; kq < q.nbrRank.size(); ++kq)
                if (q.nbrRank[kq] == m.rank)
                    for (int c = q.recvOffset[kq]; c < q.recvOffset[kq + 1]; ++c) expected.push_back(q.globalId[c]);
            CHECK(sent == expected);
            CHECK(!sent.empty());
        }
        // faces of an owned cell: W and S have the cell on the right, E and N on the left
        for (int c = 0; c < m.nOwned; ++c) {
            const auto& f = m.cellFaces[c];
            CHECK(m.faces[f[0]].R == c);
            CHECK(m.faces[f[1]].L == c);
            CHECK(m.faces[f[2]].R == c);
            CHECK(m.faces[f[3]].L == c);
            CHECK(m.faces[f[0]].dir == 0);
            CHECK(m.faces[f[2]].dir == 1);
        }
    }
}

} // namespace

TEST_CASE("block partition covers the grid with near-equal rectangles") {
    for (int np : {1, 2, 3, 4, 6, 8}) {
        const auto part = blockPartition(16, np);
        std::vector<int> count(np, 0);
        for (int r : part) {
            REQUIRE(r >= 0);
            REQUIRE(r < np);
            ++count[r];
        }
        for (int c : count) CHECK(c >= 16 * 16 / np - 16);  // no empty or tiny block
    }
}

TEST_CASE("block decomposition is consistent on 1, 2, 4, 8 ranks") {
    for (int np : {1, 2, 4, 8}) {
        CAPTURE(np);
        checkDecomposition(12, blockPartition(12, np), np);
    }
}

TEST_CASE("METIS decomposition is consistent on 1, 2, 4, 8 ranks") {
    if (!metisAvailable()) {
        MESSAGE("built without METIS: skipped");
        return;
    }
    for (int np : {1, 2, 4, 8}) {
        CAPTURE(np);
        checkDecomposition(12, metisPartition(12, np), np);
    }
}

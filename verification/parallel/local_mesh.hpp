// Domain decomposition of the MMS grid for MPI (docs/mpi_design.md).
//
// Nothing here calls MPI: given the global grid size, the owner rank of every interior cell
// and one rank, buildLocalMesh() returns that rank's piece of the grid and its halo plan.
// This makes partition consistency testable in the serial unit tests.
//
// Local cell numbering:
//   [0, nOwned)                    owned cells, ascending global id (= lexicographic j, i)
//   [nOwned, nOwned + nHalo)       halo cells owned by other ranks, grouped by owner rank
//                                  (ascending rank, then global id) -> receives need no unpack
//   [nOwned + nHalo, nLocal)       physical ghost cells (exact solution, never change)
// Global cell id = mmsproblem::Grid::index(i, j) of the padded grid (two ghost layers).
#pragma once

#include "core/types.hpp"

#include <array>
#include <vector>

namespace cfd2d::parallel {

// ---- partitioning: owner rank of interior cell (i, j) stored at [j * n + i] ------------------
std::vector<int> blockPartition(int n, int nranks);  // px x py rectangles, px*py = nranks
std::vector<int> metisPartition(int n, int nranks);  // METIS k-way on the 4-neighbour graph
bool metisAvailable();

struct LocalFace {
    int dir = 0;                 // 0: x-face (normal +x), 1: y-face (normal +y)
    int LL = -1, L = -1, R = -1, RR = -1;  // local cell indices of the stencil along dir
    bool usesHalo = false;       // any stencil cell is a halo cell (compute after the exchange)
};

struct LocalMesh {
    int n = 0;                   // global cells per direction
    int rank = 0;
    int nOwned = 0, nHalo = 0, nBoundary = 0;
    std::vector<int> globalId;   // local -> global (padded index)
    std::vector<int> ci, cj;     // local -> (i, j) in [-2, n + 1]

    std::vector<LocalFace> faces;
    std::vector<std::array<int, 4>> cellFaces;  // owned cell -> face index, order W, E, S, N
    std::vector<std::array<int, 4>> cellNbr;    // owned cell -> neighbour local index, W, E, S, N

    // cells whose slope along x / y is needed, split by whether the slope stencil uses halo cells
    std::array<std::vector<int>, 2> slopeEarly, slopeLate;

    // halo plan
    std::vector<int> nbrRank;
    std::vector<int> recvOffset;               // halo block of nbrRank[k]: [recvOffset[k], recvOffset[k+1])
    std::vector<int> sendOffset, sendCells;    // CSR: owned cells sent to nbrRank[k]

    int nLocal() const { return nOwned + nHalo + nBoundary; }
    bool isOwned(int c) const { return c < nOwned; }
    bool isHalo(int c) const { return c >= nOwned && c < nOwned + nHalo; }
};

LocalMesh buildLocalMesh(int n, const std::vector<int>& part, int rank);

} // namespace cfd2d::parallel

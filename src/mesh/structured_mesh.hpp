// Single-block structured (curvilinear) mesh with two ghost-cell layers (design doc §1 `mesh`).
//
// Nodes (i, j), i = 0..ni, j = 0..nj, i fastest. Cell (i, j) is bounded by nodes (i, j), (i+1, j),
// (i+1, j+1), (i, j+1) and must be counter-clockwise (positive area), i.e. +i x +j points out of
// the plane. Cell indices run over i = -2..ni+1, j = -2..nj+1 including ghost cells.
//
//   i-face (i, j): between cells (i-1, j) and (i, j), i = 0..ni, j = 0..nj-1, area vector along +i
//   j-face (i, j): between cells (i, j-1) and (i, j), i = 0..ni-1, j = 0..nj, area vector along +j
//
// Ghost-cell geometry: point reflection of the interior cells through the boundary-face midpoint
// (grid lines continued straight), except across a periodic i-boundary (O-grid), where the ghost
// cells are the real cells on the other side, shifted by the period (zero for an O-grid, the
// channel length for a translationally periodic channel).
#pragma once

#include "core/types.hpp"

#include <string>
#include <vector>

namespace cfd2d::mesh {

constexpr int kGhost = 2;

struct StructuredMesh {
    int ni = 0;  // cells in i
    int nj = 0;  // cells in j
    bool periodicI = false;  // i-direction periodic: O-grid or translationally periodic channel
    Vec2 period{};           // node (ni, j) - node (0, j), the same for all j (zero for an O-grid)

    std::vector<Vec2> nodes;     // (ni+1)(nj+1)
    std::vector<Vec2> centroid;  // per cell, incl. ghosts
    std::vector<Real> volume;    // per cell (area in 2D), incl. ghosts
    std::vector<Vec2> Si;        // i-face area vectors, (ni+1) nj
    std::vector<Vec2> Sj;        // j-face area vectors, ni (nj+1)

    int stride() const { return ni + 2 * kGhost; }
    int cellCount() const { return stride() * (nj + 2 * kGhost); }  // incl. ghosts
    int cell(int i, int j) const { return (j + kGhost) * stride() + (i + kGhost); }
    int iface(int i, int j) const { return j * (ni + 1) + i; }
    int jface(int i, int j) const { return j * ni + i; }
    Vec2 node(int i, int j) const { return nodes[j * (ni + 1) + i]; }
    bool interior(int i, int j) const { return i >= 0 && i < ni && j >= 0 && j < nj; }
};

// Compute face area vectors, volumes and centroids (incl. ghost geometry) from the nodes.
// Throws std::runtime_error for a cell with non-positive area (wrong orientation or folded grid), and
// for periodicI when node (ni, j) - node (0, j) is not the same translation for every j.
StructuredMesh buildMesh(int ni, int nj, std::vector<Vec2> nodes, bool periodicI = false);

// Rectangle [x0, x1] x [y0, y1]; ratioX / ratioY > 1 stretches geometrically towards x0 / y0
// (ratio = size of the last cell / size of the first cell).
StructuredMesh cartesianMesh(int ni, int nj, Real x0, Real x1, Real y0, Real y1, Real ratioX = 1.0,
                             Real ratioY = 1.0, bool periodicI = false);

// 2D Plot3D, single block, ASCII ("1\n ni nj\n x... y..." with node counts, i fastest; the leading
// block count line is optional). periodicI is detected when the first and last i-lines coincide.
StructuredMesh readPlot3d(const std::string& path);
void writePlot3d(const std::string& path, const StructuredMesh& m);

// Multigrid: the mesh of every fi-th i-line and fj-th j-line (fi, fj = 1 or 2; each coarse cell the union
// of fi x fj fine cells, straight edges). coarseningFactor: 2 if n is even and n >= 4, else 1
// (semi-coarsening of thin channels).
int coarseningFactor(int n);
StructuredMesh coarsen(const StructuredMesh& m, int fi, int fj);

// Geometric node distribution on [0, 1] with n intervals and last/first interval ratio `ratio`.
std::vector<Real> stretchedDistribution(int n, Real ratio);

}  // namespace cfd2d::mesh

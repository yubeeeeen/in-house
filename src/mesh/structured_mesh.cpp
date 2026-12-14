#include "mesh/structured_mesh.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace cfd2d::mesh {

namespace {

// Area (shoelace) and centroid of the quadrilateral a, b, c, d (counter-clockwise).
void quadGeometry(Vec2 a, Vec2 b, Vec2 c, Vec2 d, Real& area, Vec2& centroid) {
    const Vec2 p[4] = {a, b, c, d};
    Real A = 0.0, cx = 0.0, cy = 0.0;
    for (int k = 0; k < 4; ++k) {
        const Vec2 q = p[k], r = p[(k + 1) % 4];
        const Real w = cross(q, r);
        A += w;
        cx += (q.x + r.x) * w;
        cy += (q.y + r.y) * w;
    }
    area = 0.5 * A;
    centroid = area != 0.0 ? Vec2{cx / (6.0 * area), cy / (6.0 * area)} : Vec2{};
}

// Point reflection of p through the midpoint of the boundary face a-b. This continues the grid line
// straight across the boundary (linear extrapolation in index space), which keeps MUSCL and the
// face gradients second-order on non-orthogonal grids. A mirror image across the face would kink
// the grid line there and leave an O(1) truncation error in the boundary cells.
Vec2 reflect(Vec2 p, Vec2 a, Vec2 b) {
    const Vec2 mid = 0.5 * (a + b);
    return mid + (mid - p);
}

}  // namespace

std::vector<Real> stretchedDistribution(int n, Real ratio) {
    std::vector<Real> s(n + 1, 0.0);
    if (n == 0) return s;
    if (std::fabs(ratio - 1.0) < 1e-12) {
        for (int k = 0; k <= n; ++k) s[k] = static_cast<Real>(k) / n;
        return s;
    }
    const Real r = std::pow(ratio, 1.0 / (n - 1 > 0 ? n - 1 : 1));  // growth per interval
    Real d = 1.0, sum = 0.0;
    for (int k = 1; k <= n; ++k) { sum += d; s[k] = sum; d *= r; }
    for (auto& v : s) v /= sum;
    return s;
}

StructuredMesh buildMesh(int ni, int nj, std::vector<Vec2> nodes, bool periodicI) {
    if (ni < 2 || nj < 2) throw std::runtime_error("mesh: need at least 2 x 2 cells");
    if (static_cast<int>(nodes.size()) != (ni + 1) * (nj + 1)) throw std::runtime_error("mesh: node count mismatch");
    StructuredMesh m;
    m.ni = ni;
    m.nj = nj;
    m.periodicI = periodicI;
    m.nodes = std::move(nodes);
    m.centroid.assign(m.cellCount(), Vec2{});
    m.volume.assign(m.cellCount(), 0.0);
    m.Si.resize((ni + 1) * nj);
    m.Sj.resize(ni * (nj + 1));

    for (int j = 0; j < nj; ++j)
        for (int i = 0; i <= ni; ++i) {
            const Vec2 e = m.node(i, j + 1) - m.node(i, j);
            m.Si[m.iface(i, j)] = {e.y, -e.x};
        }
    for (int j = 0; j <= nj; ++j)
        for (int i = 0; i < ni; ++i) {
            const Vec2 e = m.node(i + 1, j) - m.node(i, j);
            m.Sj[m.jface(i, j)] = {-e.y, e.x};
        }
    for (int j = 0; j < nj; ++j)
        for (int i = 0; i < ni; ++i) {
            const int c = m.cell(i, j);
            quadGeometry(m.node(i, j), m.node(i + 1, j), m.node(i + 1, j + 1), m.node(i, j + 1), m.volume[c], m.centroid[c]);
            if (!(m.volume[c] > 0.0)) {
                std::ostringstream msg;
                msg << "mesh: cell (" << i << ", " << j << ") has non-positive area " << m.volume[c]
                    << " (nodes must run counter-clockwise: +i x +j out of the plane)";
                throw std::runtime_error(msg.str());
            }
        }

    if (periodicI) {
        m.period = m.node(ni, 0) - m.node(0, 0);
        Real scale = 0.0;
        for (int j = 0; j < nj; ++j) scale = std::fmax(scale, norm(m.node(1, j) - m.node(0, j)));
        for (int j = 0; j <= nj; ++j)
            if (norm(m.node(ni, j) - m.node(0, j) - m.period) > 1e-10 * scale + 1e-14)
                throw std::runtime_error("mesh: periodic i-boundaries are not a translation of each other");
    }
    // ghost geometry, i-direction
    for (int j = 0; j < nj; ++j)
        for (int g = 1; g <= kGhost; ++g) {
            const int lo = m.cell(-g, j), hi = m.cell(ni - 1 + g, j);
            if (periodicI) {
                const int srcLo = m.cell(ni - g, j), srcHi = m.cell(g - 1, j);
                m.centroid[lo] = m.centroid[srcLo] - m.period;
                m.centroid[hi] = m.centroid[srcHi] + m.period;
                m.volume[lo] = m.volume[srcLo];
                m.volume[hi] = m.volume[srcHi];
            } else {
                const int mirLo = m.cell(g - 1, j), mirHi = m.cell(ni - g, j);
                m.centroid[lo] = reflect(m.centroid[mirLo], m.node(0, j), m.node(0, j + 1));
                m.centroid[hi] = reflect(m.centroid[mirHi], m.node(ni, j), m.node(ni, j + 1));
                m.volume[lo] = m.volume[mirLo];
                m.volume[hi] = m.volume[mirHi];
            }
        }
    // ghost geometry, j-direction (always mirrored)
    for (int i = 0; i < ni; ++i)
        for (int g = 1; g <= kGhost; ++g) {
            const int lo = m.cell(i, -g), hi = m.cell(i, nj - 1 + g);
            const int mirLo = m.cell(i, g - 1), mirHi = m.cell(i, nj - g);
            m.centroid[lo] = reflect(m.centroid[mirLo], m.node(i, 0), m.node(i + 1, 0));
            m.centroid[hi] = reflect(m.centroid[mirHi], m.node(i, nj), m.node(i + 1, nj));
            m.volume[lo] = m.volume[mirLo];
            m.volume[hi] = m.volume[mirHi];
        }
    return m;
}

StructuredMesh cartesianMesh(int ni, int nj, Real x0, Real x1, Real y0, Real y1, Real ratioX, Real ratioY,
                             bool periodicI) {
    const auto sx = stretchedDistribution(ni, ratioX), sy = stretchedDistribution(nj, ratioY);
    std::vector<Vec2> nodes;
    nodes.reserve((ni + 1) * (nj + 1));
    for (int j = 0; j <= nj; ++j)
        for (int i = 0; i <= ni; ++i) nodes.push_back({x0 + (x1 - x0) * sx[i], y0 + (y1 - y0) * sy[j]});
    return buildMesh(ni, nj, std::move(nodes), periodicI);
}

StructuredMesh readPlot3d(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("mesh: cannot open " + path);
    std::vector<long> header;
    std::string line;
    // header: either "nblocks\n ni nj" or just "ni nj"
    while (header.size() < 2 && std::getline(in, line)) {
        std::istringstream ls(line);
        long v;
        while (ls >> v) header.push_back(v);
    }
    long ni, nj;
    if (header.size() == 1) {
        if (header[0] != 1) throw std::runtime_error("mesh: only single-block Plot3D is supported");
        if (!(in >> ni >> nj)) throw std::runtime_error("mesh: bad Plot3D header in " + path);
    } else if (header.size() == 2) {
        ni = header[0];
        nj = header[1];
    } else {
        if (header[0] != 1) throw std::runtime_error("mesh: only single-block Plot3D is supported");
        ni = header[1];
        nj = header[2];
    }
    const long n = ni * nj;
    std::vector<Vec2> nodes(n);
    for (long k = 0; k < n; ++k)
        if (!(in >> nodes[k].x)) throw std::runtime_error("mesh: truncated Plot3D file " + path);
    for (long k = 0; k < n; ++k)
        if (!(in >> nodes[k].y)) throw std::runtime_error("mesh: truncated Plot3D file " + path);
    Real gap = 0.0, scale = 0.0;
    for (long j = 0; j < nj; ++j) {
        gap = std::fmax(gap, norm(nodes[j * ni] - nodes[j * ni + ni - 1]));
        scale = std::fmax(scale, norm(nodes[j * ni + 1] - nodes[j * ni]));
    }
    const bool periodic = gap < 1e-10 * std::fmax(scale, 1e-300) + 1e-14;
    return buildMesh(static_cast<int>(ni - 1), static_cast<int>(nj - 1), std::move(nodes), periodic);
}

void writePlot3d(const std::string& path, const StructuredMesh& m) {
    std::ofstream out(path);
    out << "1\n" << m.ni + 1 << " " << m.nj + 1 << "\n" << std::setprecision(17);
    for (const auto& p : m.nodes) out << p.x << "\n";
    for (const auto& p : m.nodes) out << p.y << "\n";
}

int coarseningFactor(int n) { return (n % 2 == 0 && n >= 4) ? 2 : 1; }

StructuredMesh coarsen(const StructuredMesh& m, int fi, int fj) {
    if ((fi != 1 && fi != 2) || (fj != 1 && fj != 2) || m.ni % fi != 0 || m.nj % fj != 0)
        throw std::runtime_error("mesh: cannot coarsen (factors 1 or 2 dividing the cell counts)");
    const int ni = m.ni / fi, nj = m.nj / fj;
    std::vector<Vec2> nodes;
    nodes.reserve((ni + 1) * (nj + 1));
    for (int j = 0; j <= nj; ++j)
        for (int i = 0; i <= ni; ++i) nodes.push_back(m.node(fi * i, fj * j));
    return buildMesh(ni, nj, std::move(nodes), m.periodicI);
}

}  // namespace cfd2d::mesh

#include "io/output.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace cfd2d::io {

namespace {
std::ofstream openOut(const std::string& path) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("output: cannot write " + path);
    out << std::setprecision(10);
    return out;
}
}  // namespace

void writeVtk(const std::string& path, const solver::FlowSolver& s) {
    const auto& m = s.mesh();
    const auto& W = s.primitive();
    const Real g = s.gas().gamma;
    auto out = openOut(path);
    out << "# vtk DataFile Version 3.0\ncfd2d\nASCII\nDATASET STRUCTURED_GRID\n";
    out << "DIMENSIONS " << m.ni + 1 << " " << m.nj + 1 << " 1\nPOINTS " << m.nodes.size() << " double\n";
    for (const auto& p : m.nodes) out << p.x << " " << p.y << " 0\n";
    out << "CELL_DATA " << m.ni * m.nj << "\n";
    auto scalar = [&](const char* name, auto f) {
        out << "SCALARS " << name << " double 1\nLOOKUP_TABLE default\n";
        for (int j = 0; j < m.nj; ++j)
            for (int i = 0; i < m.ni; ++i) out << f(W[m.cell(i, j)]) << "\n";
    };
    scalar("rho", [](const Prim& w) { return w.rho; });
    scalar("p", [](const Prim& w) { return w.p; });
    scalar("Mach", [&](const Prim& w) { return std::sqrt((w.u * w.u + w.v * w.v) * w.rho / (g * w.p)); });
    scalar("T", [&](const Prim& w) { return g * w.p / w.rho; });
    out << "VECTORS velocity double\n";
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const Prim& w = W[m.cell(i, j)];
            out << w.u << " " << w.v << " 0\n";
        }
}

void writeSurface(const std::string& path, const solver::Loads& loads, Real pInf, Real q) {
    auto out = openOut(path);
    out << "x,y,nx,ny,Cp,Cf,segment\n";
    for (const auto& p : loads.surface)
        out << p.x.x << "," << p.x.y << "," << p.normal.x << "," << p.normal.y << "," << (p.p - pInf) / q << ","
            << p.tauWall / q << "," << p.segment << "\n";
}

void writeCells(const std::string& path, const solver::FlowSolver& s) {
    const auto& m = s.mesh();
    const auto& W = s.primitive();
    auto out = openOut(path);
    const bool turb = s.turbulent();
    out << "i,j,x,y,rho,u,v,p,res_rho" << (turb ? ",nut,mut,wall_distance" : "") << "\n";
    const auto& R = s.residual();
    for (int j = 0; j < m.nj; ++j)
        for (int i = 0; i < m.ni; ++i) {
            const int c = m.cell(i, j);
            const Prim& w = W[c];
            out << i << "," << j << "," << m.centroid[c].x << "," << m.centroid[c].y << "," << w.rho << "," << w.u << ","
                << w.v << "," << w.p << "," << R[c].rho / m.volume[c];
            if (turb) out << "," << s.nuTilde()[c] << "," << s.eddyViscosity()[c] << "," << s.wallDistance()[c];
            out << "\n";
        }
}

}  // namespace cfd2d::io

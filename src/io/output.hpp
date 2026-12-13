// Result files: VTK structured grid (ParaView), wall surface table, residual history.
#pragma once

#include "solver/flow_solver.hpp"

#include <string>

namespace cfd2d::io {

// Legacy ASCII VTK, cell data: rho, u, v, p, Mach, T (= gamma p / rho).
void writeVtk(const std::string& path, const solver::FlowSolver& s);

// CSV of every wall face: x, y, nx, ny, Cp, Cf, segment.
void writeSurface(const std::string& path, const solver::Loads& loads, Real pInf, Real dynamicPressure);

// CSV of interior cell centres and primitive variables: i, j, x, y, rho, u, v, p, R_rho / V.
void writeCells(const std::string& path, const solver::FlowSolver& s);

}  // namespace cfd2d::io

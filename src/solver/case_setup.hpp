// Build a FlowSolver from a case file (see cases/*/case.cfg and docs/case_file.md).
#pragma once

#include "io/config.hpp"
#include "solver/flow_solver.hpp"

#include <memory>
#include <string>

namespace cfd2d::solver {

struct CaseSetup {
    std::unique_ptr<FlowSolver> solver;
    Real mach = 0.0;            // free-stream Mach number (0 for a closed cavity)
    Real alphaDeg = 0.0;
    Real refVelocity = 1.0;     // velocity for Re, Cp, Cf (free-stream speed or lid speed)
    Real refLength = 1.0;
    Vec2 momentPoint{0.25, 0.0};
    long maxIter = 1000;
    Real tol = 1e-8;            // relative drop of the density residual
    Real absTol = 0.0;
    std::string output = "out";
    int monitorEvery = 50;
    int gridSequence = 0;       // number of coarser grids solved first (0 = off)
    Real gridSequenceTol = 1e-4;  // relative residual drop of the coarse solves
    long gridSequenceMaxIter = 500;

    Real dynamicPressure() const { return 0.5 * refVelocity * refVelocity; }  // rho_inf = 1
};

CaseSetup setupCase(const io::Config& cfg);

// Lift, drag, moment coefficients from loads (alpha rotates the wind axes).
struct Coefficients { Real cl, cd, cm; };
Coefficients coefficients(const Loads& loads, const CaseSetup& c);

}  // namespace cfd2d::solver

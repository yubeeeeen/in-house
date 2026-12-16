// cfd2d: steady Euler / laminar Navier-Stokes / RANS (SA) on a structured grid.
//
//   cfd2d CASE.cfg [key=value ...]
//
// Writes OUTPUT_history.csv, OUTPUT.vtk, OUTPUT_cells.csv, OUTPUT_surface.csv (if there are walls)
// and prints the final residual and force coefficients. OUTPUT is the case key `output`, relative
// to the case-file directory.
#include "io/config.hpp"
#include "io/output.hpp"
#include "solver/case_setup.hpp"

#include <chrono>
#include <cstdio>
#include <exception>
#include <fstream>
#include <string>

using namespace cfd2d;

namespace {
std::string fmtE(double v) {
    char b[32];
    std::snprintf(b, sizeof b, "%.4e", v);
    return b;
}
}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: %s CASE.cfg [key=value ...]\n", argv[0]);
        return 2;
    }
    try {
        io::Config cfg = io::Config::fromFile(argv[1]);
        for (int k = 2; k < argc; ++k) cfg.parseAssignment(argv[k]);
        solver::CaseSetup c = solver::setupCase(cfg);
        for (const auto& key : cfg.unusedKeys()) std::fprintf(stderr, "warning: unused key '%s'\n", key.c_str());

        auto& s = *c.solver;
        const std::string base = c.output.front() == '/' ? c.output : cfg.directory() + "/" + c.output;
        std::ofstream hist(base + "_history.csv");
        hist << "iter,residual,cl,cd,rejected,krylov,turb_residual\n";
        const bool hasWalls = !s.loads(c.momentPoint).surface.empty();
        std::printf("grid %d x %d cells, mach %.4g, alpha %.4g, %s\n", s.mesh().ni, s.mesh().nj, c.mach, c.alphaDeg,
                    s.turbulent() ? "RANS (Spalart-Allmaras)" : s.viscousModel().enabled() ? "laminar Navier-Stokes" : "Euler");
        if (s.multigridLevels() > 1) std::printf("multigrid: %d levels\n", s.multigridLevels());
        if (s.totalMassFixed()) std::printf("closed domain: total mass fixed at %.10g\n", s.totalMass());
        const auto t0 = std::chrono::steady_clock::now();
        long lastIter = 0;
        Real lastRes = 0.0;
        s.startFromCoarseGrids(c.gridSequence, c.gridSequenceTol, c.gridSequenceMaxIter, [&](const solver::FlowSolver& g, long its) {
            const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            const auto k = hasWalls ? solver::coefficients(g.loads(c.momentPoint), c) : solver::Coefficients{0, 0, 0};
            std::printf("grid sequence: %d x %d cells, %ld iterations, cl %.6f  cd %.6f, %.1f s\n", g.mesh().ni, g.mesh().nj, its,
                        k.cl, k.cd, t);
            std::fflush(stdout);
        });
        const long n = s.run(c.maxIter, c.tol, c.absTol, [&](const solver::Monitor& mon) {
            lastIter = mon.iteration;
            lastRes = mon.residual;
            if (mon.iteration % 10 == 0 || mon.iteration + 1 == c.maxIter || mon.krylov > 0) {
                solver::Coefficients k{0, 0, 0};
                if (hasWalls) k = solver::coefficients(s.loads(c.momentPoint), c);
                hist << mon.iteration << "," << mon.residual << "," << k.cl << "," << k.cd << "," << mon.rejected << ","
                     << mon.krylov << "," << mon.turbResidual << std::endl;  // flushed: progress of long runs is visible
                if (mon.iteration % c.monitorEvery == 0)
                    std::printf("iter %6ld  res %.4e%s  cl %.6f  cd %.6f%s%s%s\n", mon.iteration, mon.residual,
                                s.turbulent() ? ("  nut " + fmtE(mon.turbResidual)).c_str() : "", k.cl, k.cd,
                                mon.krylov > 0 ? ("  krylov " + std::to_string(mon.krylov)).c_str() : "",
                                mon.rejected ? "  (positivity limited)" : "", mon.frozen ? "  [limiter frozen]" : "");
                if (mon.iteration % c.monitorEvery == 0) std::fflush(stdout);
            }
            return true;
        });
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        const Real finalRes = s.computeResidual();
        const solver::Loads loads = s.loads(c.momentPoint);
        const auto k = solver::coefficients(loads, c);
        io::writeVtk(base + ".vtk", s);
        io::writeCells(base + "_cells.csv", s);
        if (hasWalls) io::writeSurface(base + "_surface.csv", loads, s.conditions().freeStream.p, c.dynamicPressure());
        std::printf("done: %ld iterations (last %ld), residual %.4e -> %.4e, %.1f s\n", n, lastIter, lastRes, finalRes, sec);
        std::printf("CL %.6f  CD %.6f  CM %.6f\n", k.cl, k.cd, k.cm);
        std::FILE* f = std::fopen((base + "_summary.txt").c_str(), "w");
        if (f) {
            std::fprintf(f, "iterations %ld\nresidual %.15e\ncl %.15e\ncd %.15e\ncm %.15e\nseconds %.2f\n", n, finalRes, k.cl,
                         k.cd, k.cm, sec);
            std::fclose(f);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
    return 0;
}

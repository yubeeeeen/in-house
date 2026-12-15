// Boundary conditions by ghost cells (design doc §1 `bc`).
//
// Every boundary is a list of segments on the four block sides. A segment fills the two ghost-cell
// layers behind its faces with primitive states; the residual then treats boundary faces like
// interior faces (same Roe flux, same viscous flux). Ghost states are chosen so that the face
// average reproduces the boundary value (e.g. the wall velocity for a no-slip wall).
#pragma once

#include "gas/ideal_gas.hpp"
#include "mesh/structured_mesh.hpp"

#include <functional>
#include <string>
#include <vector>

namespace cfd2d::bc {

enum class Side { IMin, IMax, JMin, JMax };

enum class Type {
    Farfield,          // characteristic (Riemann-invariant) far field, sub- and supersonic
    SupersonicInflow,  // all ghost states = free stream
    Extrapolation,     // zero gradient (supersonic outflow)
    PressureOutlet,    // subsonic outflow: face pressure = free stream (characteristic: outgoing invariant and entropy from inside)
    SlipWall,          // inviscid wall: normal velocity mirrored, pressure extrapolated (curved walls)
    Symmetry,          // symmetry plane: mirror image of the interior state
    NoSlipWall,        // viscous wall, optional wall velocity, adiabatic or isothermal
    Periodic,          // i-direction only (O-grid or periodic channel); ghosts = cells on the other side
    Cut,               // C-grid wake cut on a j-side: face k matches face ni-1-k of the same side; ghosts = those cells
    Dirichlet,         // ghost state from a function of position (verification)
};

struct Segment {
    Side side = Side::JMin;
    int begin = 0;  // first face index along the side
    int end = -1;   // one past the last; -1 = to the end of the side
    Type type = Type::Farfield;
    Vec2 wallVelocity{};          // NoSlipWall: translation velocity ...
    Real wallTemperature = 0.0;   // NoSlipWall: T = a^2 = gamma p / rho; <= 0 means adiabatic
    Real wallOmega = 0.0;         // NoSlipWall: ... plus rigid rotation omega x (x - rotationCentre), ccw > 0
    Vec2 rotationCentre{};
};

// Point-vortex correction of the far-field state for lifting bodies (Thomas & Salas 1986):
// the free stream seen by the far-field boundary includes the compressible far field of a vortex
// with circulation Gamma = L / (rho_inf U_inf) at `centre`. This removes the O(1/R) dependence of
// the lift on the far-field distance R.
struct FarfieldVortex {
    bool enabled = false;
    Vec2 centre{0.25, 0.0};
    Real circulation = 0.0;  // positive for positive lift (clockwise flow around the body)
};

struct Conditions {
    std::vector<Segment> segments;
    Prim freeStream{};
    std::function<Prim(Vec2)> dirichlet;  // for Type::Dirichlet, evaluated at the ghost centroid
    FarfieldVortex vortex;
};

// Free-stream state at x including the far-field vortex (returns freeStream when disabled).
Prim farfieldReference(const Conditions& c, Vec2 x, const GasModel& gas);

bool isWall(Type t);
Type parseType(const std::string& name);
Side parseSide(const std::string& name);
const char* name(Type t);

// Closed domain: every segment is a wall, a symmetry plane or periodic (no mass crosses the boundary).
bool isClosed(const Conditions& c);

// Number of faces along a side.
int sideLength(const mesh::StructuredMesh& m, Side s);

// Unit normal and area vector of boundary face k on side s, pointing INTO the domain.
Vec2 inwardArea(const mesh::StructuredMesh& m, Side s, int k);

// Centre of boundary face k on side s.
Vec2 faceCentre(const mesh::StructuredMesh& m, Side s, int k);

// Velocity of a no-slip wall segment at x.
Vec2 wallVelocity(const Segment& seg, Vec2 x);

// Interior cell index next to boundary face k on side s, `layer` cells away (0 = adjacent),
// and the ghost cell `layer` cells outside (0 = first ghost layer).
int interiorCell(const mesh::StructuredMesh& m, Side s, int k, int layer);
int ghostCell(const mesh::StructuredMesh& m, Side s, int k, int layer);
// Interior cell that a cut ghost (face k, layer) stands for: cell (ni-1-k, layer) on the same j-side.
int cutPartner(const mesh::StructuredMesh& m, Side s, int k, int layer);

// Check that every boundary face is covered exactly once; throws std::runtime_error otherwise.
void validate(const mesh::StructuredMesh& m, const Conditions& c);

// Multigrid: the conditions of mesh::coarsen(m, fi, fj): face ranges on the i-sides divided by fj, on
// the j-sides by fi. canCoarsen: every segment boundary is divisible.
bool canCoarsen(const Conditions& c, int fi, int fj);
Conditions coarsen(const Conditions& c, int fi, int fj);

// Fill the ghost cells of W (primitive states, size m.cellCount()) from the interior cells.
void apply(const mesh::StructuredMesh& m, const Conditions& c, const GasModel& gas, std::vector<Prim>& W);

// Characteristic far-field state at a boundary face with interior state Wi, free stream Wf and
// unit normal n pointing out of the domain.
Prim farfieldState(const Prim& Wi, const Prim& Wf, Vec2 nOut, const GasModel& gas);

}  // namespace cfd2d::bc

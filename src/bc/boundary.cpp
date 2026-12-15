#include "bc/boundary.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace cfd2d::bc {

namespace {
constexpr Real kPi = 3.14159265358979323846;
}

using mesh::StructuredMesh;

bool isWall(Type t) { return t == Type::SlipWall || t == Type::NoSlipWall; }  // symmetry planes carry no load

Type parseType(const std::string& s) {
    if (s == "farfield") return Type::Farfield;
    if (s == "supersonic_inflow" || s == "inflow") return Type::SupersonicInflow;
    if (s == "extrapolation" || s == "outflow") return Type::Extrapolation;
    if (s == "pressure_outlet" || s == "outlet") return Type::PressureOutlet;
    if (s == "slip_wall" || s == "euler_wall") return Type::SlipWall;
    if (s == "symmetry") return Type::Symmetry;
    if (s == "noslip_wall" || s == "wall") return Type::NoSlipWall;
    if (s == "periodic") return Type::Periodic;
    if (s == "cut" || s == "wake_cut") return Type::Cut;
    if (s == "dirichlet") return Type::Dirichlet;
    throw std::runtime_error("bc: unknown boundary type '" + s + "'");
}

Side parseSide(const std::string& s) {
    if (s == "imin") return Side::IMin;
    if (s == "imax") return Side::IMax;
    if (s == "jmin") return Side::JMin;
    if (s == "jmax") return Side::JMax;
    throw std::runtime_error("bc: unknown side '" + s + "' (imin, imax, jmin, jmax)");
}

const char* name(Type t) {
    switch (t) {
        case Type::Farfield: return "farfield";
        case Type::SupersonicInflow: return "supersonic_inflow";
        case Type::Extrapolation: return "extrapolation";
        case Type::PressureOutlet: return "pressure_outlet";
        case Type::SlipWall: return "slip_wall";
        case Type::Symmetry: return "symmetry";
        case Type::NoSlipWall: return "noslip_wall";
        case Type::Periodic: return "periodic";
        case Type::Cut: return "cut";
        case Type::Dirichlet: return "dirichlet";
    }
    return "?";
}

bool isClosed(const Conditions& c) {
    for (const auto& seg : c.segments)
        if (!isWall(seg.type) && seg.type != Type::Symmetry && seg.type != Type::Periodic && seg.type != Type::Cut)
            return false;
    return !c.segments.empty();
}

int sideLength(const StructuredMesh& m, Side s) { return (s == Side::IMin || s == Side::IMax) ? m.nj : m.ni; }

Vec2 inwardArea(const StructuredMesh& m, Side s, int k) {
    switch (s) {
        case Side::IMin: return m.Si[m.iface(0, k)];
        case Side::IMax: return -m.Si[m.iface(m.ni, k)];
        case Side::JMin: return m.Sj[m.jface(k, 0)];
        case Side::JMax: return -m.Sj[m.jface(k, m.nj)];
    }
    return {};
}

Vec2 faceCentre(const StructuredMesh& m, Side s, int k) {
    switch (s) {
        case Side::IMin: return 0.5 * (m.node(0, k) + m.node(0, k + 1));
        case Side::IMax: return 0.5 * (m.node(m.ni, k) + m.node(m.ni, k + 1));
        case Side::JMin: return 0.5 * (m.node(k, 0) + m.node(k + 1, 0));
        case Side::JMax: return 0.5 * (m.node(k, m.nj) + m.node(k + 1, m.nj));
    }
    return {};
}

Vec2 wallVelocity(const Segment& seg, Vec2 x) {
    const Vec2 r = x - seg.rotationCentre;
    return {seg.wallVelocity.x - seg.wallOmega * r.y, seg.wallVelocity.y + seg.wallOmega * r.x};
}

int interiorCell(const StructuredMesh& m, Side s, int k, int layer) {
    switch (s) {
        case Side::IMin: return m.cell(layer, k);
        case Side::IMax: return m.cell(m.ni - 1 - layer, k);
        case Side::JMin: return m.cell(k, layer);
        case Side::JMax: return m.cell(k, m.nj - 1 - layer);
    }
    return -1;
}

int cutPartner(const StructuredMesh& m, Side s, int k, int layer) {
    return s == Side::JMin ? m.cell(m.ni - 1 - k, layer) : m.cell(m.ni - 1 - k, m.nj - 1 - layer);
}

int ghostCell(const StructuredMesh& m, Side s, int k, int layer) {
    switch (s) {
        case Side::IMin: return m.cell(-1 - layer, k);
        case Side::IMax: return m.cell(m.ni + layer, k);
        case Side::JMin: return m.cell(k, -1 - layer);
        case Side::JMax: return m.cell(k, m.nj + layer);
    }
    return -1;
}

namespace {
int sideFactor(Side s, int fi, int fj) { return (s == Side::IMin || s == Side::IMax) ? fj : fi; }
}  // namespace

bool canCoarsen(const Conditions& c, int fi, int fj) {
    for (const auto& seg : c.segments) {
        const int f = sideFactor(seg.side, fi, fj);
        if (seg.begin % f != 0 || (seg.end >= 0 && seg.end % f != 0)) return false;
    }
    return true;
}

Conditions coarsen(const Conditions& c, int fi, int fj) {
    if (!canCoarsen(c, fi, fj)) throw std::runtime_error("bc: cannot coarsen (segment boundaries not divisible)");
    Conditions out = c;
    for (auto& seg : out.segments) {
        const int f = sideFactor(seg.side, fi, fj);
        seg.begin /= f;
        if (seg.end >= 0) seg.end /= f;
    }
    return out;
}

void validate(const StructuredMesh& m, const Conditions& c) {
    for (Side s : {Side::IMin, Side::IMax, Side::JMin, Side::JMax}) {
        std::vector<int> count(sideLength(m, s), 0);
        for (const auto& seg : c.segments) {
            if (seg.side != s) continue;
            const int end = seg.end < 0 ? sideLength(m, s) : seg.end;
            if (seg.begin < 0 || end > sideLength(m, s) || seg.begin >= end)
                throw std::runtime_error("bc: segment range out of bounds");
            if (seg.type == Type::Periodic && (s == Side::JMin || s == Side::JMax))
                throw std::runtime_error("bc: periodic is supported in i only");
            if (seg.type == Type::Periodic && !m.periodicI)
                throw std::runtime_error("bc: periodic boundary on a grid whose first and last i-lines differ");
            if (seg.type == Type::Cut) {
                if (s != Side::JMin && s != Side::JMax) throw std::runtime_error("bc: cut is supported on j-sides only");
                // the mirrored range [ni - end, ni - begin) must be a cut of the same side, and the nodes must match
                bool paired = false;
                for (const auto& o : c.segments)
                    if (o.side == s && o.type == Type::Cut && o.begin == m.ni - end &&
                        (o.end < 0 ? m.ni : o.end) == m.ni - seg.begin)
                        paired = true;
                if (!paired) throw std::runtime_error("bc: cut segment without its mirrored partner range");
                const int jn = s == Side::JMin ? 0 : m.nj;
                Real scale = 0.0;
                for (int k = seg.begin; k < end; ++k) scale = std::fmax(scale, norm(m.node(k + 1, jn) - m.node(k, jn)));
                for (int k = seg.begin; k <= end; ++k)
                    if (norm(m.node(k, jn) - m.node(m.ni - k, jn)) > 1e-8 * scale)
                        throw std::runtime_error("bc: cut nodes do not coincide with their partners (node i, ni - i)");
            }
            for (int k = seg.begin; k < end; ++k) ++count[k];
        }
        for (int k = 0; k < static_cast<int>(count.size()); ++k)
            if (count[k] != 1) {
                std::ostringstream msg;
                msg << "bc: face " << k << " on side " << static_cast<int>(s) << " is covered " << count[k]
                    << " times (must be exactly once)";
                throw std::runtime_error(msg.str());
            }
    }
}

Prim farfieldState(const Prim& Wi, const Prim& Wf, Vec2 n, const GasModel& gas) {
    const Real g = gas.gamma;
    const Real ai = gas.soundSpeed(Wi), af = gas.soundSpeed(Wf);
    const Real qi = Wi.u * n.x + Wi.v * n.y, qf = Wf.u * n.x + Wf.v * n.y;
    if (qi <= -ai) return Wf;  // supersonic inflow (interior normal velocity, as for Roe-type BCs)
    if (qi >= ai) return Wi;   // supersonic outflow
    const Real Rp = qi + 2.0 * ai / (g - 1.0);  // outgoing invariant, from inside
    const Real Rm = qf - 2.0 * af / (g - 1.0);  // incoming invariant, from free stream
    const Real qb = 0.5 * (Rp + Rm);
    const Real ab = 0.25 * (g - 1.0) * (Rp - Rm);
    const Prim& ref = qb > 0.0 ? Wi : Wf;  // entropy and tangential velocity are convected
    const Real qref = ref.u * n.x + ref.v * n.y;
    const Real s = ref.p / std::pow(ref.rho, g);
    Prim b;
    b.rho = std::pow(ab * ab / (g * s), 1.0 / (g - 1.0));
    b.p = b.rho * ab * ab / g;
    b.u = ref.u + (qb - qref) * n.x;
    b.v = ref.v + (qb - qref) * n.y;
    return b;
}

Prim farfieldReference(const Conditions& c, Vec2 x, const GasModel& gas) {
    const Prim& f = c.freeStream;
    if (!c.vortex.enabled || c.vortex.circulation == 0.0) return f;
    const Real g = gas.gamma;
    const Real U = std::sqrt(f.u * f.u + f.v * f.v);
    const Real M = U / gas.soundSpeed(f);
    const Real alpha = std::atan2(f.v, f.u);
    const Vec2 d = x - c.vortex.centre;
    const Real r = norm(d), theta = std::atan2(d.y, d.x);
    const Real beta = std::sqrt(std::fmax(1.0 - M * M, 1e-6));
    const Real s = std::sin(theta - alpha);
    const Real k = c.vortex.circulation * beta / (2.0 * kPi * r * (1.0 - M * M * s * s));
    Prim b;
    b.u = f.u + k * std::sin(theta);
    b.v = f.v - k * std::cos(theta);
    // same total enthalpy and entropy as the free stream
    const Real H = gas.totalEnthalpy(f);
    const Real a2 = (g - 1.0) * (H - 0.5 * (b.u * b.u + b.v * b.v));
    const Real ent = f.p / std::pow(f.rho, g);
    b.rho = std::pow(a2 / (g * ent), 1.0 / (g - 1.0));
    b.p = b.rho * a2 / g;
    return b;
}

void apply(const StructuredMesh& m, const Conditions& c, const GasModel& gas, std::vector<Prim>& W) {
    for (const auto& seg : c.segments) {
        const int end = seg.end < 0 ? sideLength(m, seg.side) : seg.end;
        for (int k = seg.begin; k < end; ++k) {
            const Vec2 Sin = inwardArea(m, seg.side, k);
            const Vec2 n = (1.0 / norm(Sin)) * Sin;  // inward unit normal
            for (int layer = 0; layer < mesh::kGhost; ++layer) {
                const int gcell = ghostCell(m, seg.side, k, layer);
                const Prim& Wi = W[interiorCell(m, seg.side, k, layer)];
                Prim Wg;
                switch (seg.type) {
                    case Type::Farfield:
                        Wg = farfieldState(W[interiorCell(m, seg.side, k, 0)],
                                           farfieldReference(c, m.centroid[ghostCell(m, seg.side, k, 0)], gas), -n, gas);
                        break;
                    case Type::SupersonicInflow: Wg = c.freeStream; break;
                    case Type::Extrapolation: Wg = W[interiorCell(m, seg.side, k, 0)]; break;
                    case Type::PressureOutlet: {
                        // Characteristic subsonic outflow (Blazek, Computational Fluid Dynamics, Sec. 8.4):
                        // p_b = p_inf; the outgoing acoustic invariant p + rho a u_n and the entropy are
                        // carried from the interior, the tangential velocity is extrapolated:
                        //   u_n,b = u_n,i + (p_i - p_b) / (rho_i a_i),   rho_b = rho_i + (p_b - p_i) / a_i^2.
                        // The face Riemann problem then returns p_b. Setting only p in the ghost (velocity
                        // extrapolated) left the face pressure at (p_i + p_inf) / 2 and a spurious acoustic
                        // mass flux ~ (p_i - p_inf) / 2a through the outlet.
                        const Prim& W0 = W[interiorCell(m, seg.side, k, 0)];
                        const Vec2 nOut = -n;
                        const Real a = gas.soundSpeed(W0);
                        if (W0.u * nOut.x + W0.v * nOut.y >= a) {  // supersonic: extrapolate all
                            Wg = W0;
                            break;
                        }
                        const Real pb = c.freeStream.p;
                        const Real dun = (W0.p - pb) / (W0.rho * a);
                        Wg = {W0.rho + (pb - W0.p) / (a * a), W0.u + dun * nOut.x, W0.v + dun * nOut.y, pb};
                        break;
                    }
                    case Type::Symmetry: {
                        const Real qn = Wi.u * n.x + Wi.v * n.y;
                        Wg = {Wi.rho, Wi.u - 2.0 * qn * n.x, Wi.v - 2.0 * qn * n.y, Wi.p};
                        break;
                    }
                    case Type::SlipWall: {
                        // Mirrored velocity, but pressure extrapolated linearly from the first two cells:
                        // on a curved wall dp/dn = rho V^2 / R != 0, and a mirrored pressure (dp/dn = 0)
                        // makes the wall pressure, and the spurious drag, only first-order accurate.
                        // Density follows isentropically from the mirrored cell.
                        const Real qn = Wi.u * n.x + Wi.v * n.y;
                        const Real p0 = W[interiorCell(m, seg.side, k, 0)].p, p1 = W[interiorCell(m, seg.side, k, 1)].p;
                        Real pg = p0 + (layer + 1) * (p0 - p1);
                        pg = std::clamp(pg, 0.5 * Wi.p, 2.0 * Wi.p);  // keep strong expansions positive
                        Wg = {Wi.rho * std::pow(pg / Wi.p, 1.0 / gas.gamma), Wi.u - 2.0 * qn * n.x, Wi.v - 2.0 * qn * n.y, pg};
                        break;
                    }
                    case Type::NoSlipWall: {
                        // Pressure extrapolated linearly as for the slip wall: dp/dn != 0 at a wall
                        // with curvature and tangential velocity (rho u_w^2 / R on a rotating
                        // cylinder); a mirrored pressure gives an O(h) face pressure jump, which the
                        // Roe dissipation turns into a spurious mass flux through the wall cells.
                        const Vec2 uw = wallVelocity(seg, faceCentre(m, seg.side, k));
                        const Real p0 = W[interiorCell(m, seg.side, k, 0)].p, p1 = W[interiorCell(m, seg.side, k, 1)].p;
                        const Real pg = std::clamp(p0 + (layer + 1) * (p0 - p1), 0.5 * Wi.p, 2.0 * Wi.p);
                        const Real Ti = gas.gamma * Wi.p / Wi.rho;
                        // adiabatic: T_ghost = T_i; isothermal: T_ghost = 2 Tw - Ti (kept positive)
                        const Real Tg = seg.wallTemperature > 0.0
                                            ? std::fmax(2.0 * seg.wallTemperature - Ti, 0.5 * seg.wallTemperature)
                                            : Ti;
                        Wg = {gas.gamma * pg / Tg, 2.0 * uw.x - Wi.u, 2.0 * uw.y - Wi.v, pg};
                        break;
                    }
                    case Type::Periodic: {
                        // only IMin/IMax: ghost (-1-layer) <- (ni-1-layer), ghost (ni+layer) <- (layer)
                        const int src = seg.side == Side::IMin ? m.cell(m.ni - 1 - layer, k) : m.cell(layer, k);
                        Wg = W[src];
                        break;
                    }
                    case Type::Cut: Wg = W[cutPartner(m, seg.side, k, layer)]; break;
                    case Type::Dirichlet: Wg = c.dirichlet(m.centroid[gcell]); break;
                }
                W[gcell] = Wg;
            }
        }
    }
}

}  // namespace cfd2d::bc

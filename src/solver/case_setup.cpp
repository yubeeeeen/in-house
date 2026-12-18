#include "solver/case_setup.hpp"

#include <cmath>
#include <stdexcept>

namespace cfd2d::solver {

namespace {

constexpr Real kPi = 3.14159265358979323846;

reconstruction::Limiter parseLimiter(const std::string& s) {
    if (s == "none") return reconstruction::Limiter::None;
    if (s == "minmod") return reconstruction::Limiter::Minmod;
    if (s == "vanalbada") return reconstruction::Limiter::VanAlbada;
    if (s == "venkat" || s == "venkatakrishnan") return reconstruction::Limiter::Venkatakrishnan;
    throw std::runtime_error("config: unknown limiter '" + s + "'");
}

mesh::StructuredMesh buildGrid(const io::Config& cfg) {
    const auto w = io::splitWords(cfg.require("grid"));
    if (w.empty()) throw std::runtime_error("config: empty 'grid'");
    if (w[0] == "plot3d") {
        if (w.size() != 2) throw std::runtime_error("config: grid = plot3d FILE");
        const std::string path = w[1].front() == '/' ? w[1] : cfg.directory() + "/" + w[1];
        auto m = mesh::readPlot3d(path);
        if (cfg.getBool("periodic_i", false) && !m.periodicI) return mesh::buildMesh(m.ni, m.nj, m.nodes, true);
        return m;
    }
    if (w[0] == "cartesian") {
        if (w.size() != 7 && w.size() != 9)
            throw std::runtime_error("config: grid = cartesian NI NJ X0 X1 Y0 Y1 [RATIO_X RATIO_Y]");
        const int ni = std::stoi(w[1]), nj = std::stoi(w[2]);
        const Real rx = w.size() == 9 ? std::stod(w[7]) : 1.0, ry = w.size() == 9 ? std::stod(w[8]) : 1.0;
        return mesh::cartesianMesh(ni, nj, std::stod(w[3]), std::stod(w[4]), std::stod(w[5]), std::stod(w[6]), rx, ry,
                                   cfg.getBool("periodic_i", false));
    }
    throw std::runtime_error("config: unknown grid kind '" + w[0] + "'");
}

// bc = SIDE TYPE [BEGIN END] [u=.. v=.. T=..]
bc::Segment parseSegment(const std::string& line) {
    const auto w = io::splitWords(line);
    if (w.size() < 2) throw std::runtime_error("config: bc = SIDE TYPE [BEGIN END] [u=U v=V T=TW omega=W cx=X cy=Y]");
    bc::Segment s;
    s.side = bc::parseSide(w[0]);
    s.type = bc::parseType(w[1]);
    size_t k = 2;
    if (w.size() >= 4 && w[2].find('=') == std::string::npos) {
        s.begin = std::stoi(w[2]);
        s.end = std::stoi(w[3]);
        k = 4;
    }
    for (; k < w.size(); ++k) {
        const auto eq = w[k].find('=');
        if (eq == std::string::npos) throw std::runtime_error("config: bad bc parameter '" + w[k] + "'");
        const std::string key = w[k].substr(0, eq);
        const Real val = std::stod(w[k].substr(eq + 1));
        if (key == "u") s.wallVelocity.x = val;
        else if (key == "v") s.wallVelocity.y = val;
        else if (key == "T") s.wallTemperature = val;
        else if (key == "omega") s.wallOmega = val;
        else if (key == "cx") s.rotationCentre.x = val;
        else if (key == "cy") s.rotationCentre.y = val;
        else throw std::runtime_error("config: unknown bc parameter '" + key + "'");
    }
    return s;
}

}  // namespace

CaseSetup setupCase(const io::Config& cfg) {
    CaseSetup c;
    GasModel gas{cfg.getReal("gamma", 1.4)};
    c.mach = cfg.getReal("mach", 0.0);
    c.alphaDeg = cfg.getReal("alpha", 0.0);
    const Real a = c.alphaDeg * kPi / 180.0;
    c.refVelocity = cfg.getReal("ref_velocity", c.mach);
    if (!(c.refVelocity > 0.0)) throw std::runtime_error("config: set mach > 0 or ref_velocity > 0");
    c.momentPoint = {cfg.getReal("moment_x", 0.25), cfg.getReal("moment_y", 0.0)};

    bc::Conditions bcs;
    bcs.freeStream = {1.0, c.mach * std::cos(a), c.mach * std::sin(a), 1.0 / gas.gamma};
    for (const auto& line : cfg.all("bc")) bcs.segments.push_back(parseSegment(line));
    bcs.vortex.enabled = cfg.getBool("farfield_vortex", false);
    bcs.vortex.centre = c.momentPoint;

    viscous::Model visc;
    const Real re = cfg.getReal("reynolds", 0.0);
    visc.muRef = re > 0.0 ? c.refVelocity * c.refLength / re : 0.0;
    visc.prandtl = cfg.getReal("prandtl", 0.72);
    visc.sutherland = cfg.getBool("sutherland", false);
    visc.prandtlTurb = cfg.getReal("prandtl_turb", visc.prandtlTurb);
    if (cfg.has("sutherland_s")) visc.sutherlandS = cfg.getReal("sutherland_s", visc.sutherlandS);

    Options o;
    const std::string scheme = cfg.get("scheme", "muscl");
    if (scheme != "muscl" && scheme != "first") throw std::runtime_error("config: scheme = muscl | first");
    o.muscl = scheme == "muscl";
    o.recon.limiter = parseLimiter(cfg.get("limiter", "vanalbada"));
    const std::string vars = cfg.get("variables", "primitive");
    if (vars != "primitive" && vars != "characteristic") throw std::runtime_error("config: variables = primitive | characteristic");
    o.recon.variables = vars == "primitive" ? reconstruction::Variables::Primitive : reconstruction::Variables::Characteristic;
    o.recon.venkatK = cfg.getReal("venkat_k", o.recon.venkatK);
    o.roe.entropyFixFactor = cfg.getReal("entropy_fix", o.roe.entropyFixFactor);
    o.roe.lowMachFix = cfg.getBool("low_mach_fix", false);
    const std::string fl = cfg.get("flux", "roe");
    if (fl == "roe") o.flux = FluxScheme::Roe;
    else if (fl == "hllc") o.flux = FluxScheme::HLLC;
    else if (fl == "ausm+up" || fl == "ausmup") o.flux = FluxScheme::AusmUp;
    else throw std::runtime_error("config: flux = roe | hllc | ausm+up");
    // AUSM+-up low-Mach scaling: cut-off at the free-stream (or reference) Mach number
    o.ausm.machInf = cfg.getReal("ausm_mach_cutoff", c.refVelocity);
    const std::string integ = cfg.get("integrator", "lusgs");
    if (integ != "lusgs" && integ != "rk4" && integ != "line" && integ != "newton")
        throw std::runtime_error("config: integrator = lusgs | line | newton | rk4");
    o.integrator = integ == "lusgs"   ? Integrator::LUSGS
                   : integ == "line"  ? Integrator::LineImplicit
                   : integ == "newton" ? Integrator::Newton
                                       : Integrator::RK4;
    const std::string pc = cfg.get("newton_pc", "block");
    if (pc != "lusgs" && pc != "line" && pc != "block" && pc != "block-line")
        throw std::runtime_error("config: newton_pc = lusgs | line | block | block-line");
    o.newtonLinePreconditioner = pc == "line";
    o.newtonBlockPreconditioner = pc == "block" || pc == "block-line";
    o.newtonBlockLines = pc == "block-line";
    o.newtonLinearFail = cfg.getReal("newton_lin_fail", o.newtonLinearFail);
    o.newtonKrylov = static_cast<int>(cfg.getInt("newton_krylov", o.newtonKrylov));
    o.newtonPreconditionerSweeps = static_cast<int>(cfg.getInt("newton_pc_sweeps", o.newtonPreconditionerSweeps));
    o.newtonTolerance = cfg.getReal("newton_tol", o.newtonTolerance);

    o.newtonMaxChange = cfg.getReal("newton_max_change", o.newtonMaxChange);
    o.freezeLimiter = cfg.getReal("freeze_limiter", o.freezeLimiter);
    o.freezeStall = static_cast<int>(cfg.getInt("freeze_stall", o.freezeStall));
    const std::string turb = cfg.get("turbulence", "none");
    if (turb != "none" && turb != "sa" && turb != "sa-noft2") throw std::runtime_error("config: turbulence = none | sa | sa-noft2");
    o.turbulence = turb != "none";
    o.saFt2 = turb == "sa";
    o.nuTildeFarfield = cfg.getReal("nutilde_farfield", o.nuTildeFarfield);
    o.saSweeps = static_cast<int>(cfg.getInt("sa_sweeps", o.saSweeps));
    o.saCflMax = cfg.getReal("sa_cfl_max", o.saCflMax);
    o.newtonMaxChangeTurb = cfg.getReal("newton_max_change_turb", o.newtonMaxChangeTurb);
    // strongly coupled SA: the block-diagonal preconditioner (mean flow | nu~) loses the coupling, and
    // GMRES stalls above CFL ~1e5 (verification/VALIDATION.md section 15)
    o.newtonCflMax = cfg.getReal("newton_cfl_max", o.turbulence ? 1e4 : o.newtonCflMax);
    o.cfl = cfg.getReal("cfl", o.integrator == Integrator::RK4 ? 1.0 : 50.0);
    o.cflStart = cfg.getReal("cfl_start", std::min(o.cfl, 1.0));
    o.cflRampIterations = static_cast<int>(cfg.getInt("cfl_ramp", 100));
    o.lusgsOmega = cfg.getReal("omega", 1.0);
    o.firstOrderIterations = cfg.getInt("first_order_iter", 0);
    o.fixTotalMass = cfg.getBool("fix_total_mass", true);
    o.multigridLevels = static_cast<int>(cfg.getInt("multigrid", 1));
    if (o.multigridLevels < 1) throw std::runtime_error("config: multigrid = number of levels >= 1");
    if (o.multigridLevels > 1 && o.integrator == Integrator::Newton)
        throw std::runtime_error("config: integrator = newton does not combine with multigrid");
    const std::string cyc = cfg.get("mg_cycle", "w");
    if (cyc != "v" && cyc != "w") throw std::runtime_error("config: mg_cycle = v | w");
    o.multigridCycle = cyc == "v" ? 1 : 2;
    o.multigridPostSmooth = static_cast<int>(cfg.getInt("mg_post_smooth", 0));
    o.multigridDamping = cfg.getReal("mg_damping", 0.7);
    if (cfg.has("body_force")) {
        const auto f = io::splitWords(cfg.get("body_force", ""));
        if (f.size() != 2) throw std::runtime_error("config: body_force = FX FY");
        o.bodyForce = {std::stod(f[0]), std::stod(f[1])};
    }

    c.maxIter = cfg.getInt("max_iter", 1000);
    c.tol = cfg.getReal("tol", 1e-8);
    c.absTol = cfg.getReal("abs_tol", 0.0);
    c.output = cfg.get("output", "out");
    c.monitorEvery = static_cast<int>(cfg.getInt("monitor_every", 50));
    c.gridSequence = static_cast<int>(cfg.getInt("grid_sequence", c.gridSequence));
    c.gridSequenceTol = cfg.getReal("grid_sequence_tol", c.gridSequenceTol);
    c.gridSequenceMaxIter = cfg.getInt("grid_sequence_max_iter", c.gridSequenceMaxIter);

    // time-accurate: time_step in seconds (with ref_length_m, temperature_k) or in units of L / a_inf
    c.refLengthM = cfg.getReal("ref_length_m", c.refLengthM);
    c.temperatureK = cfg.getReal("temperature_k", c.temperatureK);
    if (cfg.has("time_step_s") && cfg.has("time_step")) throw std::runtime_error("config: give time_step or time_step_s, not both");
    if (cfg.has("time_step_s")) o.physicalDt = cfg.getReal("time_step_s", 0.0) / c.secondsPerUnit(gas.gamma);
    else o.physicalDt = cfg.getReal("time_step", 0.0);
    o.bdfOrder = static_cast<int>(cfg.getInt("time_order", 2));
    if (o.bdfOrder != 1 && o.bdfOrder != 2) throw std::runtime_error("config: time_order = 1 | 2");
    c.timeSteps = cfg.getInt("time_steps", 0);
    if ((o.physicalDt > 0.0) != (c.timeSteps > 0)) throw std::runtime_error("config: a time-accurate run needs time_step (or time_step_s) and time_steps");
    c.innerIter = cfg.getInt("inner_iter", c.innerIter);
    c.innerTol = cfg.getReal("inner_tol", c.innerTol);
    c.innerAbsTol = cfg.getReal("inner_abs_tol", c.innerAbsTol);
    c.snapshotEvery = static_cast<int>(cfg.getInt("snapshot_every", 0));

    c.solver = std::make_unique<FlowSolver>(buildGrid(cfg), bcs, gas, visc, o);
    const std::string init = cfg.get("initial", "freestream");
    if (init == "freestream") c.solver->initialize(bcs.freeStream);
    else if (init == "rest") c.solver->initialize(Prim{1.0, 0.0, 0.0, 1.0 / gas.gamma});
    else throw std::runtime_error("config: initial = freestream | rest");
    return c;
}

Coefficients coefficients(const Loads& loads, const CaseSetup& c) {
    const Real a = c.alphaDeg * kPi / 180.0;
    const Real q = c.dynamicPressure() * c.refLength;
    const Vec2 F = loads.force;
    return {(-F.x * std::sin(a) + F.y * std::cos(a)) / q, (F.x * std::cos(a) + F.y * std::sin(a)) / q,
            -loads.moment / (q * c.refLength)};
}

}  // namespace cfd2d::solver

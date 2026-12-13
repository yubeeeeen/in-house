// Command-line options shared by the verification harnesses (mms_euler, sod1d):
//   --scheme first|muscl  --limiter none|minmod|vanalbada|venkat
//   --vars primitive|characteristic  --venkat-k K
#pragma once

#include "reconstruction/muscl.hpp"

#include <cstdlib>
#include <string>

namespace cfd2d::verification {

struct SchemeOptions {
    bool muscl = false;
    reconstruction::MusclOptions recon;
};

// If argv[a] is one of the scheme options, consume it (and its value) and return true.
// Sets `bad` when the option is known but its value is not.
inline bool parseSchemeOption(int argc, char** argv, int& a, SchemeOptions& o, bool& bad) {
    namespace rc = reconstruction;
    const std::string s = argv[a];
    if (a + 1 >= argc) return false;
    const std::string v = argv[a + 1];
    if (s == "--scheme") {
        if (v == "first") o.muscl = false;
        else if (v == "muscl") o.muscl = true;
        else bad = true;
    } else if (s == "--limiter") {
        if (v == "none") o.recon.limiter = rc::Limiter::None;
        else if (v == "minmod") o.recon.limiter = rc::Limiter::Minmod;
        else if (v == "vanalbada") o.recon.limiter = rc::Limiter::VanAlbada;
        else if (v == "venkat") o.recon.limiter = rc::Limiter::Venkatakrishnan;
        else bad = true;
    } else if (s == "--vars") {
        if (v == "primitive") o.recon.variables = rc::Variables::Primitive;
        else if (v == "characteristic") o.recon.variables = rc::Variables::Characteristic;
        else bad = true;
    } else if (s == "--venkat-k") {
        o.recon.venkatK = std::atof(v.c_str());
    } else {
        return false;
    }
    ++a;  // consumed the value
    return true;
}

} // namespace cfd2d::verification

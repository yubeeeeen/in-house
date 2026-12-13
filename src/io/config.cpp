#include "io/config.hpp"

#include <fstream>
#include <sstream>
#include <stdexcept>

namespace cfd2d::io {

namespace {
std::string trim(const std::string& s) {
    const auto b = s.find_first_not_of(" \t\r");
    if (b == std::string::npos) return "";
    const auto e = s.find_last_not_of(" \t\r");
    return s.substr(b, e - b + 1);
}
}  // namespace

std::vector<std::string> splitWords(const std::string& s) {
    std::istringstream in(s);
    std::vector<std::string> w;
    std::string t;
    while (in >> t) w.push_back(t);
    return w;
}

Config Config::fromFile(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("config: cannot open " + path);
    Config c;
    const auto slash = path.find_last_of('/');
    c.dir_ = slash == std::string::npos ? "." : path.substr(0, slash);
    std::string line;
    int lineNo = 0;
    while (std::getline(in, line)) {
        ++lineNo;
        const auto hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);
        if (trim(line).empty()) continue;
        if (line.find('=') == std::string::npos)
            throw std::runtime_error("config: line " + std::to_string(lineNo) + " of " + path + " has no '='");
        c.parseAssignment(line);
    }
    return c;
}

void Config::set(const std::string& key, const std::string& value) {
    entries_.emplace_back(key, value);
    used_.emplace(key, false);
}

void Config::parseAssignment(const std::string& kv) {
    const auto eq = kv.find('=');
    if (eq == std::string::npos) throw std::runtime_error("config: expected key=value, got '" + kv + "'");
    set(trim(kv.substr(0, eq)), trim(kv.substr(eq + 1)));
}

bool Config::has(const std::string& key) const {
    for (const auto& e : entries_)
        if (e.first == key) return true;
    return false;
}

std::string Config::get(const std::string& key, const std::string& fallback) const {
    used_[key] = true;
    std::string v = fallback;
    for (const auto& e : entries_)
        if (e.first == key) v = e.second;
    return v;
}

std::string Config::require(const std::string& key) const {
    if (!has(key)) throw std::runtime_error("config: missing required key '" + key + "'");
    return get(key, "");
}

double Config::getReal(const std::string& key, double fallback) const {
    const std::string v = get(key, "");
    if (v.empty()) return fallback;
    try {
        size_t pos = 0;
        const double d = std::stod(v, &pos);
        if (pos != v.size()) throw std::invalid_argument(v);
        return d;
    } catch (const std::exception&) {
        throw std::runtime_error("config: '" + key + "' must be a number, got '" + v + "'");
    }
}

long Config::getInt(const std::string& key, long fallback) const {
    const double d = getReal(key, static_cast<double>(fallback));
    return static_cast<long>(d);
}

bool Config::getBool(const std::string& key, bool fallback) const {
    const std::string v = get(key, "");
    if (v.empty()) return fallback;
    if (v == "1" || v == "true" || v == "on" || v == "yes") return true;
    if (v == "0" || v == "false" || v == "off" || v == "no") return false;
    throw std::runtime_error("config: '" + key + "' must be on/off, got '" + v + "'");
}

std::vector<std::string> Config::all(const std::string& key) const {
    used_[key] = true;
    std::vector<std::string> out;
    for (const auto& e : entries_)
        if (e.first == key) out.push_back(e.second);
    return out;
}

std::vector<std::string> Config::unusedKeys() const {
    std::vector<std::string> out;
    for (const auto& [k, used] : used_)
        if (!used) out.push_back(k);
    return out;
}

}  // namespace cfd2d::io

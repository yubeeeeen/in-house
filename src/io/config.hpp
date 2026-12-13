// Case file: "key = value" lines, '#' starts a comment. Keys may repeat (e.g. `bc`); a later
// value of a single-valued key overrides an earlier one, which lets the command line override the
// file (`cfd2d case.cfg mach=0.5 max_iter=100`).
#pragma once

#include <map>
#include <string>
#include <vector>

namespace cfd2d::io {

class Config {
public:
    static Config fromFile(const std::string& path);
    void set(const std::string& key, const std::string& value);  // appends
    void parseAssignment(const std::string& keyEqualsValue);

    bool has(const std::string& key) const;
    std::string get(const std::string& key, const std::string& fallback) const;
    std::string require(const std::string& key) const;
    double getReal(const std::string& key, double fallback) const;
    long getInt(const std::string& key, long fallback) const;
    bool getBool(const std::string& key, bool fallback) const;
    std::vector<std::string> all(const std::string& key) const;  // every value of a repeated key

    // keys never read by the program (typos)
    std::vector<std::string> unusedKeys() const;
    const std::string& directory() const { return dir_; }

private:
    std::vector<std::pair<std::string, std::string>> entries_;
    mutable std::map<std::string, bool> used_;
    std::string dir_ = ".";
};

std::vector<std::string> splitWords(const std::string& s);

}  // namespace cfd2d::io

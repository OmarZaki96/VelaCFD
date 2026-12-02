// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Helpers shared by the case I/O tests.

#include <atomic>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <string>

#include "test_util.hpp"
#include "vela/io/lexer.hpp"

namespace vela::test {

// Temporary directory removed on destruction.
class TempDir {
public:
    explicit TempDir(const std::string& tag) {
        static std::atomic<int> counter{0};
        const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
        path_ = std::filesystem::temp_directory_path() /
                ("vela_" + tag + "_" + std::to_string(stamp) + "_" + std::to_string(counter++));
        std::filesystem::create_directories(path_);
    }
    ~TempDir() {
        std::error_code ec;
        std::filesystem::remove_all(path_, ec);
    }
    TempDir(const TempDir&) = delete;
    TempDir& operator=(const TempDir&) = delete;

    std::string str() const { return path_.string(); }
    std::string operator/(const std::string& rel) const { return (path_ / rel).string(); }

private:
    std::filesystem::path path_;
};

inline void writeText(const std::string& path, const std::string& text) {
    std::filesystem::create_directories(std::filesystem::path(path).parent_path());
    std::ofstream(path, std::ios::binary) << text;
}

// Runs f and reports whether it threw vela::io::ParseError whose message
// contains `needle`.
template <class F>
bool throwsParseError(F&& f, const std::string& needle = "") {
    try {
        f();
    } catch (const vela::io::ParseError& e) {
        if (needle.empty() || std::string(e.what()).find(needle) != std::string::npos) return true;
        std::fprintf(stderr, "ParseError without '%s': %s\n", needle.c_str(), e.what());
        return false;
    }
    return false;
}

inline const char* kHeader(const char* cls, const char* object) {
    static thread_local std::string s;
    s = std::string("FoamFile\n{\n    version 2.0;\n    format ascii;\n    class ") + cls + ";\n    object " + object +
        ";\n}\n";
    return s.c_str();
}

}  // namespace vela::test

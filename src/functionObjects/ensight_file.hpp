// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// EnSight Gold file output shared by ensightWrite and areaWrite.
#pragma once

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::functionObjects {

// One EnSight file: strings, integers and floats in ascii or C binary.
class EnsightFile {
public:
    EnsightFile(const std::filesystem::path& path, bool binary) : os_(path, std::ios::binary), binary_(binary) {
        if (!os_) throw std::runtime_error("cannot write " + path.string());
    }
    void str(const std::string& s) {
        if (binary_) {
            char buf[80] = {};
            std::memcpy(buf, s.data(), std::min<std::size_t>(s.size(), 79));
            os_.write(buf, 80);
        } else {
            os_ << s << "\n";
        }
    }
    void integer(long long n) {
        if (binary_) {
            const std::int32_t v = static_cast<std::int32_t>(n);
            os_.write(reinterpret_cast<const char*>(&v), 4);
        } else {
            char buf[32];
            std::snprintf(buf, sizeof(buf), "%10lld\n", n);
            os_ << buf;
        }
    }
    // One element's (or face's) point numbers on a line.
    void line(const std::vector<label>& v) {
        if (binary_) {
            for (label x : v) {
                const std::int32_t i = static_cast<std::int32_t>(x);
                os_.write(reinterpret_cast<const char*>(&i), 4);
            }
            return;
        }
        char buf[32];
        for (label x : v) {
            std::snprintf(buf, sizeof(buf), "%10lld", static_cast<long long>(x));
            os_ << buf;
        }
        os_ << "\n";
    }
    void value(double x) {
        if (binary_) {
            const float f = static_cast<float>(x);
            os_.write(reinterpret_cast<const char*>(&f), 4);
        } else {
            char buf[32];
            std::snprintf(buf, sizeof(buf), "%12.5e\n", static_cast<double>(static_cast<float>(x)));
            os_ << buf;
        }
    }

private:
    std::ofstream os_;
    bool binary_;
};

}  // namespace vela::functionObjects

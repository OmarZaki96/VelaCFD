// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Data arrays of VTK XML files as OpenFOAM v1912 writes them: six numbers to
// a line in ascii (floats with the given precision), one base64 block (8-byte
// size, then the data) in binary.
#pragma once

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <ostream>
#include <string>
#include <type_traits>
#include <vector>

namespace vela::functionObjects::vtkxml {

inline std::string base64(const std::vector<unsigned char>& in) {
    static const char* abc = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::string out;
    out.reserve((in.size() + 2) / 3 * 4);
    for (std::size_t i = 0; i < in.size(); i += 3) {
        const unsigned v = (unsigned(in[i]) << 16) | (i + 1 < in.size() ? unsigned(in[i + 1]) << 8 : 0u) |
                           (i + 2 < in.size() ? unsigned(in[i + 2]) : 0u);
        out += abc[(v >> 18) & 63];
        out += abc[(v >> 12) & 63];
        out += i + 1 < in.size() ? abc[(v >> 6) & 63] : '=';
        out += i + 2 < in.size() ? abc[v & 63] : '=';
    }
    return out;
}

template <class T>
void writeData(std::ostream& os, const std::vector<T>& v, bool ascii, int precision) {
    if (ascii) {
        char buf[64];
        for (std::size_t i = 0; i < v.size(); ++i) {
            if constexpr (std::is_floating_point_v<T>) {
                std::snprintf(buf, sizeof(buf), "%.*g", precision, static_cast<double>(v[i]));
                os << buf;
            } else if constexpr (sizeof(T) == 1) {
                os << static_cast<int>(v[i]);
            } else {
                os << v[i];
            }
            os << ((i + 1) % 6 == 0 || i + 1 == v.size() ? "\n" : " ");
        }
        return;
    }
    const std::uint64_t n = v.size() * sizeof(T);
    std::vector<unsigned char> bytes(sizeof(n) + n);
    std::memcpy(bytes.data(), &n, sizeof(n));  // little-endian hosts
    if (n > 0) std::memcpy(bytes.data() + sizeof(n), v.data(), n);
    os << base64(bytes) << "\n";
}

}  // namespace vela::functionObjects::vtkxml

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
#include <filesystem>
#include <fstream>
#include <ostream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "vela/core/vector.hpp"
#include "vela/io/case.hpp"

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

// Items per ascii line when the caller gives none: 6 (v1912's
// vtk::asciiFormatter); v2412's has 9.
inline int& asciiItemsPerLine() {
    static int n = 6;
    return n;
}

// sizeFactor scales the binary block's size header (v1912's surface
// writer reports the polygon connectivity's size times sizeof(label)).
// itemsPerLine: ascii numbers to a line (v1912 6, v2412 9; 0: asciiItemsPerLine()).
template <class T>
void writeData(std::ostream& os, const std::vector<T>& v, bool ascii, int precision, std::uint64_t sizeFactor,
               std::size_t itemsPerLine = 0) {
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
            os << ((i + 1) % (itemsPerLine ? itemsPerLine : static_cast<std::size_t>(asciiItemsPerLine())) == 0 || i + 1 == v.size() ? "\n" : " ");
        }
        return;
    }
    const std::uint64_t n = v.size() * sizeof(T);
    const std::uint64_t head = n * sizeFactor;
    std::vector<unsigned char> bytes(sizeof(n) + n);
    std::memcpy(bytes.data(), &head, sizeof(head));  // little-endian hosts
    if (n > 0) std::memcpy(bytes.data() + sizeof(n), v.data(), n);
    os << base64(bytes);
    // v2606's base64Layer::close reports only a padded last group, and its
    // formatter breaks the line only then (v1912, v2412: always).
    if (bytes.size() % 3 != 0 || io::esiVersion() < 2606 || io::foundationDialect()) os << "\n";
}

template <class T>
void writeData(std::ostream& os, const std::vector<T>& v, bool ascii, int precision) {
    writeData(os, v, ascii, precision, 1);
}

// Shared by vtkWrite and `vela foamToVTK`.

struct Array {
    std::string name;
    int nc = 1;
    std::vector<float> values;
};

inline void openArray(std::ostream& os, const char* type, const std::string& name, int nc, bool ascii) {
    os << "        <DataArray type='" << type << "' Name='" << name << "'";
    if (nc > 1) os << " NumberOfComponents='" << nc << "'";
    os << " format='" << (ascii ? "ascii" : "binary") << "'>\n";
}

inline void writeArrays(std::ostream& os, const char* tag, const std::vector<Array>& arrays, const char* idName,
                 const std::vector<std::int32_t>* ids, bool ascii, int P) {
    if (arrays.empty() && !ids) return;
    os << "      <" << tag << ">\n";
    if (ids) {
        openArray(os, "Int32", idName, 1, ascii);
        vtkxml::writeData(os, *ids, ascii, P);
        os << "        </DataArray>\n";
    }
    for (const Array& a : arrays) {
        openArray(os, "Float32", a.name, a.nc, ascii);
        vtkxml::writeData(os, a.values, ascii, P);
        os << "        </DataArray>\n";
    }
    os << "      </" << tag << ">\n";
}

inline void writeTimeValue(std::ostream& os, const char* indent, double t, bool ascii, int P) {
    os << indent << "<FieldData>\n"
       << indent << "  <DataArray type='Float32' Name='TimeValue' NumberOfTuples='1' format='"
       << (ascii ? "ascii" : "binary") << "'>\n";
    vtkxml::writeData(os, std::vector<float>{static_cast<float>(t)}, ascii, P);
    os << indent << "  </DataArray>\n" << indent << "</FieldData>\n";
}

inline void writePoints(std::ostream& os, const std::vector<Vec3>& pts, bool ascii, int P) {
    os << "      <Points>\n";
    openArray(os, "Float32", "Points", 3, ascii);
    std::vector<float> xyz;
    xyz.reserve(3 * pts.size());
    for (const Vec3& x : pts) {
        xyz.push_back(static_cast<float>(x.x));
        xyz.push_back(static_cast<float>(x.y));
        xyz.push_back(static_cast<float>(x.z));
    }
    vtkxml::writeData(os, xyz, ascii, P);
    os << "        </DataArray>\n      </Points>\n";
}

inline void writeVtm(const std::filesystem::path& path, const std::string& timeName, double t, const std::string& internal,
              const std::vector<std::pair<std::string, std::string>>& patches, int P) {
    std::ofstream os(path);
    os << "<?xml version='1.0'?>\n<!-- time='" << timeName
       << "' -->\n<VTKFile type='vtkMultiBlockDataSet' version='1.0' byte_order='LittleEndian' "
          "header_type='UInt64'>\n  <vtkMultiBlockDataSet>\n";
    if (!internal.empty()) os << "    <DataSet name='internal' file='" << internal << "' />\n";
    if (!patches.empty()) {
        os << "    <Block name='boundary'>\n";
        for (const auto& [n, f] : patches) os << "      <DataSet name='" << n << "' file='" << f << "' />\n";
        os << "    </Block>\n";
    }
    os << "  </vtkMultiBlockDataSet>\n";
    writeTimeValue(os, "  ", t, true, P);
    os << "</VTKFile>\n";
}

}  // namespace vela::functionObjects::vtkxml

// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Surface output as OpenFOAM v1912's vtk surface writer (shared by the
// surfaces and areaWrite function objects).
#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/core/vector.hpp"

namespace vela::functionObjects {

// XML PolyData (.vtp) as OpenFOAM v1912's vtk surface writer: Float32
// points and values, Int32 polygons, six numbers to a line in ascii, one
// base64 block (8-byte size, then the data) in binary. connSizeFactor
// scales the connectivity block's size header (OpenFOAM v2412's
// vtk::surfaceWriter reports it times sizeof(label)). v2412: true for
// its ascii layout (nine numbers to a line) and its narrowing of values
// to Float32 (clamped to the largest float, never infinite).
struct VtpArray {
    std::string name;
    std::size_t nc;
    std::vector<double> values;
};

void writeVtp(const std::filesystem::path& path, const std::string& timeName, double time, int P, bool ascii,
              const std::vector<Vec3>& points, const std::vector<label>& conn, const std::vector<label>& offsets,
              bool pointData, const std::vector<VtpArray>& arrays, std::uint64_t connSizeFactor = 1,
              bool v2412 = false);

}  // namespace vela::functionObjects

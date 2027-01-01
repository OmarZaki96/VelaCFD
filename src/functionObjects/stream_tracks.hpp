// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Shared by streamLine and wallBoundedStreamLine: the fields sampled along
// tracks and the writer of postProcessing/sets/<name>/<time>/track0_*.
#pragma once

#include <filesystem>
#include <string>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/core/vector.hpp"

namespace vela::functionObjects {

// A sampled field: cell and point values (scalar or vector).
struct TrackField {
    std::string name;
    std::vector<scalar> sc, sp;
    std::vector<Vec3> vc, vp;
    bool vector = false;
};

// A finished track: seed id and samples (x, y, z, then the components of
// each sampled field, per sample).
struct Track {
    label id = 0;
    std::vector<double> samples;
};

// OpenFOAM v2412's vtk track output: one XML PolyData file track0.vtp.
void writeTracksVtp(const std::filesystem::path& dir, int precision, const std::vector<TrackField>& sampled,
                    std::size_t width, const std::vector<std::size_t>& column, const std::vector<Track>& tracks);

// ESI's raw coordSetWriter (from v2206): <field>_track0.raw per field.
void writeTracksRaw(const std::filesystem::path& dir, const std::string& axis, int precision,
                    const std::vector<TrackField>& sampled, std::size_t width, const std::vector<std::size_t>& column,
                    const std::vector<Track>& tracks);

// Writes track0_<scalar fields> and track0_<vector fields> in raw (.xy) or
// legacy vtk format; returns the files written.
std::vector<std::string> writeTracks(const std::filesystem::path& dir, const std::string& format,
                                     const std::string& axis, int precision, const std::vector<TrackField>& sampled,
                                     std::size_t width, const std::vector<std::size_t>& column,
                                     const std::vector<Track>& tracks);

}  // namespace vela::functionObjects

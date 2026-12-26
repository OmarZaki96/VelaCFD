// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Reading and writing the ASCII files of a host-side OpenFOAM cloud
// (<time>/lagrangian/<cloud>/<field> lists and the uniform cloudProperties),
// and locating a new particle from a cell centre, shared by the DSMC and
// molecular dynamics clouds.

#include <ostream>
#include <string>
#include <vector>

#include "vela/io/dictionary.hpp"
#include "vela/lagrangian/track_mesh.hpp"

namespace vela::lagrangian {

// A number as OpenFOAM writes it at `prec` significant digits.
std::string cloudNumber(double x, int prec);
// The FoamFile header (with the VelaCFD banner).
void writeFoamHeader(std::ostream& os, const std::string& cls, const std::string& loc, const std::string& obj);
// A list file of preformatted items (N{item} when all items are equal).
// allowUniform: all-equal items as "N{item}" (OpenFOAM's form for lists of
// contiguous types; lists of lists are always written in full).
void writeCloudList(const std::string& path, const std::string& cls, const std::string& loc, const std::string& obj,
                    const std::vector<std::string>& items, bool allowUniform = true);
// The tokens of a list file after its header: numbers and parentheses.
// The text of a cloud list file: as it is, or (format binary) the same list
// written as text with every digit.
std::string cloudFileText(const std::string& path);
// Rewrites every parcel file of a cloud directory in binary (OpenFOAM's
// writeFormat binary; compact fields as offsets and values).
void binaryCloudFiles(const std::string& dir, const std::string& location);
std::vector<std::string> cloudListTokens(const std::string& path);
// OpenFOAM reads ASCII numbers as long double and rounds them to double
// (see io/lexer.cpp): matched so that a read cloud is bit-identical.
double readOfScalar(const std::string& token);
// n items of `width` numbers each; "N{item}" is expanded. A missing file is
// an empty list when n is 0.
// True when a positions file holds barycentric coordinates (OpenFOAM 13:
// class IOPosition), false for the pre-v1706 Cartesian form.
bool positionsAreBarycentric(const std::string& path);

std::vector<double> readCloudNumbers(const std::string& path, std::size_t n, int width);
// particle(mesh, position, celli): tracks from the centre of `cell` to the
// position (v1912 particle::locate, including the boundary-face fallback
// that tracks the tangential part first). Throws std::runtime_error when
// the tracking fails.
TrackState locateFromCellCentre(const TrackMesh& mesh, const TrackMeshView& view, const Vec3& position, label cell);
// OpenFOAM 13 tracking::locate: from the centre of `cell` ((1 0 0 0)),
// the displacement to the position is tracked into each tet of the cell in
// turn (the cell's faces in order, their triangles 1..n-2) until one holds
// it; otherwise from the tet that got furthest on through the mesh.
// `onBoundary` is set when that ends on a boundary face (OpenFOAM's failed
// locate). `inCell` (optional) tells whether a tet of `cell` itself held
// it. On a moving mesh, in its current geometry.
TrackState locate13(const TrackMesh& mesh, const TrackMeshView& view, const Vec3& position, label cell,
                    bool& onBoundary, bool* inCell = nullptr);
// Marks a dictionary entry and everything in it as read (settings that
// OpenFOAM does not read in this run, so not errors under -strict).
void markEntryTreeUsed(const io::Entry& e);
// particleCount of <timeDir>/uniform/lagrangian/<cloud>/cloudProperties (0
// when absent), and writing that file.
label readParticleCount(const std::string& caseDir, const std::string& timeDir, const std::string& cloud);
void writeCloudProperties(const std::string& timeDir, const std::string& cloud, label particleCount);
// Decomposed runs: the particleCount of every processor, processor0 first.
void writeCloudProperties(const std::string& timeDir, const std::string& cloud, const std::vector<label>& counts);

}  // namespace vela::lagrangian

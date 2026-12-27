// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela decomposePar` and `vela reconstructPar`: OpenFOAM's utilities that
// split a case into processor directories and join them back.
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

// Arguments after the utility name. Return the process exit code.
int runDecomposePar(const std::vector<std::string>& args);
int runReconstructPar(const std::vector<std::string>& args);

// OpenFOAM v2412 -allRegions: the regions of constant/regionProperties
// (region types in sorted order, each type's regions as listed); `tool`
// names the utility in a refusal.
std::vector<std::string> regionPropertiesNames(const std::string& caseDir, const std::string& tool);

// makeFaMesh -parallel (v2412+): decompose the case's serial area mesh and
// the area fields of `timeName` over the existing processor meshes
// (collated or not). Returns OpenFOAM's printMeshChecks counts (sums over
// the processors) and the decomposed fields by type.
struct AreaMeshParallelStats {
    label nFaces = 0, nPoints = 0, nEdges = 0, nInternalEdges = 0, nBoundaryEdges = 0, nProcessorEdges = 0;
    label nFields = 0;
    std::vector<std::pair<std::string, std::vector<std::string>>> fields;  // (type, names)
};
// redistributePar to another processor count (the volume mesh already
// redistributed to processor0..nProcs-1 of caseDir, the undecomposed area
// mesh in caseDir/constant/finite-area and its fields in caseDir/<time>): the
// area mesh and fields decomposed onto the new processors as decomposePar
// does, quietly.
void redistributeAreaMesh2412(const std::string& caseDir, int nProcs, const std::string& timeName,
                              const io::WriteOptions& opts, int precision, const char* tool);
// reconstructPar of area fields: map area faces through the volume mesh's
// faceProcAddressing where the area faceProcAddressing is v2606
// makeFaMesh -parallel's edge list (otherwise refused, as OpenFOAM fails).
void setAreaFaceAddressingFromVolume(bool on);

AreaMeshParallelStats decomposeAreaMeshParallel2412(const std::string& caseDir, const std::string& timeName,
                                                    const io::WriteOptions& opts);

}  // namespace vela::utilities

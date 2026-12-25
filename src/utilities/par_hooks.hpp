// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Hooks into decomposePar/reconstructPar for `vela redistributePar`, whose
// -decompose and -reconstruct modes split and join a case the same way
// but read and write the fields as real patch field classes.
#pragma once

#include <functional>
#include <string>
#include <vector>

#include "decomposition.hpp"
#include "field_files.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::utilities {

struct ParHooks {
    const char* tool = "redistributePar";
    // A field of the undecomposed case: after reading it (decompose) or
    // before writing it (reconstruct).
    std::function<void(io::FieldData& f, FieldKind kind, const std::string& path, const PolyMesh& mesh,
                       const io::MeshExtras& extras)>
        field;
    // Least write precision of the decomposed files (redistributePar: 10).
    int minPrecision = 0;
    // Point fields are neither decomposed nor reconstructed.
    bool skipPointFields = true;
    // Clouds without particles on any processor are not written
    // (v2412 redistributePar -reconstruct).
    bool skipEmptyClouds = false;
    // Header class of the written coordinates/positions (empty: as read;
    // v2412 redistributePar: Cloud<passivePositionParticle>).
    std::string cloudPositionClass;
    // Particles located again in the whole mesh from their positions on
    // the processor meshes (v2412 redistributePar).
    bool relocateClouds = false;
    // processorCyclic patches of volume fields hold the cell across the
    // cyclic (decomposePar: this side's own cell).
    bool procCyclicNeighbour = true;
    // Decompose: a processor's patch field (proc, its face count) made
    // from the undecomposed one, before it is written.
    std::function<void(io::PatchFieldData& pd, const io::PatchFieldData& src, int proc, label size,
                       const io::WriteOptions& wo)>
        procPatch;
    // Decompose: called once the processor meshes are written.
    using MeshesWritten = std::function<void(const PolyMesh& mesh, const io::MeshExtras& extras,
                                             const std::vector<label>& cellProc, const std::vector<ProcMesh>& procs)>;
    MeshesWritten meshesWritten;
};

// A plain decomposePar (no hooks) calls this once the processor meshes are
// written (v2412 redistributePar -decompose: decomposePar's files, then its
// procAddressing and zone files).
void setPlainDecomposeMeshesWritten(ParHooks::MeshesWritten f);

// decomposePar: volume patch field types a controlDict library defines,
// in their written form (refused where it is not decoded).
void decomposeLibraryForms(io::FieldData& f, const std::string& path, const PolyMesh& mesh, const io::WriteOptions& wo,
                           const std::vector<std::string>& libs, const char* tool);

int runDecomposeParWith(const std::vector<std::string>& args, const ParHooks* hooks);
int runReconstructParWith(const std::vector<std::string>& args, const ParHooks* hooks);

}  // namespace vela::utilities

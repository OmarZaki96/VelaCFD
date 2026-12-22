// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The OpenFOAM 13 stitch of a PolyMesh's nonConformalCyclic couples
// (stitcher.hpp) applied to its geometry.

#include <memory>
#include <stdexcept>

#include "stitcher.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela {

ncc::NccTransform nonConformalTransform(const Patch& p) {
    auto d3 = [](const Vec3& v) { return ncc::D3{double(v.x), double(v.y), double(v.z)}; };
    if (p.coupling.transform == "rotational") {
        if (!p.coupling.hasRotationAngle)
            throw std::runtime_error("nonConformalCyclic patch " + p.name + ": rotational without rotationAngle");
        return ncc::NccTransform::rotational(d3(p.coupling.rotationAxis), d3(p.coupling.rotationCentre),
                                             double(p.coupling.rotationAngle));
    }
    if (p.coupling.transform == "translational") return ncc::NccTransform::translational(d3(p.coupling.separation));
    return {};
}

void stitchNonConformalCouples(const PolyMesh& mesh, MeshGeometry& g) {
    g.stitch.reset();
    const label np = static_cast<label>(mesh.patches.size());
    auto findPatch = [&](const std::string& name) {
        for (label i = 0; i < np; ++i)
            if (mesh.patches[static_cast<std::size_t>(i)].name == name) return static_cast<int>(i);
        return -1;
    };
    std::vector<ncc::NccCoupleSpec> specs;
    for (label i = 0; i < np; ++i) {
        const Patch& p = mesh.patches[static_cast<std::size_t>(i)];
        if (p.type != "nonConformalCyclic") continue;
        ncc::NccCoupleSpec s;
        s.patch = static_cast<int>(i);
        s.origPatch = findPatch(p.coupling.originalPatch);
        s.nbrPatch = findPatch(p.coupling.neighbourPatch);
        if (s.origPatch < 0 || s.nbrPatch < 0 || mesh.patches[static_cast<std::size_t>(s.nbrPatch)].type != p.type)
            throw std::runtime_error("nonConformalCyclic patch " + p.name + ": original patch '" +
                                     p.coupling.originalPatch + "' or neighbour patch '" + p.coupling.neighbourPatch +
                                     "' not found");
        s.transform = nonConformalTransform(p);
        if (p.size != 0)
            throw std::runtime_error("nonConformalCyclic patch " + p.name +
                                     " has faces: only meshes as createNonConformalCouples writes them (before "
                                     "stitching) are supported");
        specs.push_back(s);
    }
    if (specs.empty()) return;

    ncc::StitchMesh sm;
    sm.points.reserve(mesh.points.size());
    for (const Vec3& p : mesh.points) sm.points.push_back({double(p.x), double(p.y), double(p.z)});
    sm.faceOffsets.assign(mesh.faceOffsets.begin(), mesh.faceOffsets.end());
    sm.faceVertices.assign(mesh.faceVertices.begin(), mesh.faceVertices.end());
    sm.owner.assign(mesh.owner.begin(), mesh.owner.end());
    sm.nInternalFaces = static_cast<int>(mesh.nInternalFaces());
    for (const Patch& p : mesh.patches) sm.patches.push_back({static_cast<int>(p.start), static_cast<int>(p.size)});
    for (label i = 0; i < np; ++i) {
        const Patch& p = mesh.patches[static_cast<std::size_t>(i)];
        if (p.type != "cyclic") continue;
        const int ni = findPatch(p.coupling.neighbourPatch);
        if (ni <= i) continue;
        ncc::StitchMesh::Cyclic cy;
        cy.patch = static_cast<int>(i);
        cy.nbrPatch = ni;
        if (p.coupling.transform == "rotational" && !p.coupling.hasRotationAngle)
            cy.valid = false;
        else
            cy.transform = nonConformalTransform(p);
        sm.cyclics.push_back(cy);
    }

    auto res = std::make_shared<ncc::StitchResult>(ncc::stitch(sm, specs));
    res->changedPolyMagArea.resize(res->changedFaces.size());
    res->changedPolySf.resize(res->changedFaces.size());
    res->changedPolyCf.resize(res->changedFaces.size());
    for (std::size_t i = 0; i < res->changedFaces.size(); ++i) {
        const label f = res->changedFaces[i];
        res->changedPolyMagArea[i] = double(mag(g.faceAreas[static_cast<std::size_t>(f)]));
        const Vec3 pa = g.faceAreas[static_cast<std::size_t>(f)], pc = g.faceCentres[static_cast<std::size_t>(f)];
        res->changedPolySf[i] = {double(pa.x), double(pa.y), double(pa.z)};
        res->changedPolyCf[i] = {double(pc.x), double(pc.y), double(pc.z)};
        const ncc::D3& a = res->changedSf[i];
        const ncc::D3& c = res->changedCf[i];
        g.faceAreas[static_cast<std::size_t>(f)] = Vec3(scalar(a.x), scalar(a.y), scalar(a.z));
        g.faceCentres[static_cast<std::size_t>(f)] = Vec3(scalar(c.x), scalar(c.y), scalar(c.z));
    }
    g.stitch = std::move(res);
}

}  // namespace vela

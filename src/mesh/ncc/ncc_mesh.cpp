// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The OpenFOAM 13 stitch of a PolyMesh's nonConformalCyclic couples
// (stitcher.hpp) applied to its geometry.

#include <algorithm>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "stitcher.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/split_ncc.hpp"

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

namespace {

RegionMeshReader& regionMeshReader() {
    static RegionMeshReader reader;
    return reader;
}

int findPatchIn(const PolyMesh& mesh, const std::string& name) {
    for (std::size_t i = 0; i < mesh.patches.size(); ++i)
        if (mesh.patches[i].name == name) return static_cast<int>(i);
    return -1;
}

}  // namespace

void setNonConformalRegionMeshReader(RegionMeshReader reader) { regionMeshReader() = std::move(reader); }

void stitchNonConformalCouples(const PolyMesh& mesh, MeshGeometry& g) {
    g.stitch.reset();
    // A processor mesh of a decomposed run: its part of the whole mesh's
    // stitch (a whole mesh, such as the refiner's, is stitched here).
    const auto isProcessorMesh = [&] {
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic" || p.type == "nonConformalProcessorCyclic")
                return true;
        return false;
    };
    // isProcessorMesh is the same on every processor, so the collective
    // isDecomposedNccGlobal is called on all of them or none.
    if (parallel::hasNonConformalCouples(mesh) && isProcessorMesh() && !parallel::isDecomposedNccGlobal(mesh))
        if (const auto ctx = parallel::decomposedNccFor(mesh)) {
            parallel::stitchDecomposed(*ctx, mesh, g);
            return;
        }
    bool any = false, mapped = false;
    for (const Patch& p : mesh.patches) {
        if (p.type == "nonConformalCyclic") any = true;
        if (p.type == "nonConformalMappedWall") any = mapped = true;
    }
    if (!any) return;

    // The meshes stitched together: this one, then (couples between
    // regions) every region the couples reach, in the order they are met.
    std::vector<const PolyMesh*> meshes{&mesh};
    std::vector<std::string> names{""};
    std::vector<std::shared_ptr<const PolyMesh>> held;
    if (mapped) {
        if (!regionMeshReader())
            throw std::runtime_error(
                "nonConformalMappedWall patches: couples between regions are stitched by the "
                "multi-region solvers only");
        // This mesh's region: the neighbour region of its neighbour patch.
        for (const Patch& p : mesh.patches)
            if (p.type == "nonConformalMappedWall") {
                const auto nbr = regionMeshReader()(p.coupling.neighbourRegion);
                const int np = findPatchIn(*nbr, p.coupling.neighbourPatch);
                if (np < 0)
                    throw std::runtime_error("nonConformalMappedWall patch " + p.name + ": no patch " +
                                             p.coupling.neighbourPatch + " in region " + p.coupling.neighbourRegion);
                names[0] = nbr->patches[static_cast<std::size_t>(np)].coupling.neighbourRegion;
                break;
            }
        for (std::size_t k = 0; k < meshes.size(); ++k)
            for (const Patch& p : meshes[k]->patches) {
                if (p.type != "nonConformalMappedWall") continue;
                const std::string& r = p.coupling.neighbourRegion;
                if (std::find(names.begin(), names.end(), r) != names.end()) continue;
                held.push_back(regionMeshReader()(r));
                meshes.push_back(held.back().get());
                names.push_back(r);
            }
    }

    ncc::StitchMesh sm;
    std::vector<int> pointStart, faceStart, patchStart;
    for (const PolyMesh* m : meshes) {
        const int p0 = static_cast<int>(sm.points.size()), f0 = static_cast<int>(sm.owner.size());
        const int c0 = sm.owner.empty() ? 0 : 1 + *std::max_element(sm.owner.begin(), sm.owner.end());
        pointStart.push_back(p0);
        faceStart.push_back(f0);
        patchStart.push_back(static_cast<int>(sm.patches.size()));
        for (const Vec3& p : m->points) sm.points.push_back({double(p.x), double(p.y), double(p.z)});
        const int v0 = static_cast<int>(sm.faceVertices.size());
        if (sm.faceOffsets.empty()) sm.faceOffsets.push_back(0);
        for (label f = 0; f < m->nFaces(); ++f) sm.faceOffsets.push_back(v0 + static_cast<int>(m->faceOffsets[f + 1]));
        for (label v : m->faceVertices) sm.faceVertices.push_back(p0 + static_cast<int>(v));
        for (label o : m->owner) sm.owner.push_back(c0 + static_cast<int>(o));
        for (const Patch& p : m->patches)
            sm.patches.push_back({f0 + static_cast<int>(p.start), static_cast<int>(p.size)});
    }
    sm.nInternalFaces = static_cast<int>(mesh.nInternalFaces());

    std::vector<ncc::NccCoupleSpec> specs;
    std::map<int, int> pairOrigSize;               // mapped patch (combined numbering) -> orig faces of both sides
    std::map<int, std::pair<int, int>> mappedNbr;  // own mapped patch -> (combined nbr patch, nbr face start)
    for (std::size_t k = 0; k < meshes.size(); ++k) {
        const PolyMesh& m = *meshes[k];
        const int pk = patchStart[k];
        const label np = static_cast<label>(m.patches.size());
        for (label i = 0; i < np; ++i) {
            const Patch& p = m.patches[static_cast<std::size_t>(i)];
            if (p.type == "nonConformalCyclic") {
                ncc::NccCoupleSpec s;
                s.patch = pk + static_cast<int>(i);
                const int oi = findPatchIn(m, p.coupling.originalPatch), ni = findPatchIn(m, p.coupling.neighbourPatch);
                if (oi < 0 || ni < 0 || m.patches[static_cast<std::size_t>(ni)].type != p.type)
                    throw std::runtime_error("nonConformalCyclic patch " + p.name + ": original patch '" +
                                             p.coupling.originalPatch + "' or neighbour patch '" +
                                             p.coupling.neighbourPatch + "' not found");
                s.origPatch = pk + oi;
                s.nbrPatch = pk + ni;
                s.transform = nonConformalTransform(p);
                if (p.size != 0)
                    throw std::runtime_error("nonConformalCyclic patch " + p.name +
                                             " has faces: only meshes as createNonConformalCouples writes them (before "
                                             "stitching) are supported");
                specs.push_back(s);
            } else if (p.type == "nonConformalMappedWall") {
                ncc::NccCoupleSpec s;
                s.patch = pk + static_cast<int>(i);
                const int oi = findPatchIn(m, p.coupling.originalPatch);
                const auto r = std::find(names.begin(), names.end(), p.coupling.neighbourRegion);
                const std::size_t nk = static_cast<std::size_t>(r - names.begin());
                const int ni = r == names.end() ? -1 : findPatchIn(*meshes[nk], p.coupling.neighbourPatch);
                if (oi < 0 || ni < 0 || meshes[nk]->patches[static_cast<std::size_t>(ni)].type != p.type)
                    throw std::runtime_error("nonConformalMappedWall patch " + p.name + ": original patch '" +
                                             p.coupling.originalPatch + "' or neighbour patch '" +
                                             p.coupling.neighbourPatch + "' of region " + p.coupling.neighbourRegion +
                                             " not found");
                s.origPatch = pk + oi;
                s.nbrPatch = patchStart[nk] + ni;
                s.owner = p.coupling.nonConformalOwner ? 1 : 0;
                specs.push_back(s);
                if (k == 0) mappedNbr[s.patch] = {s.nbrPatch, faceStart[nk]};
                pairOrigSize[s.patch] =
                    static_cast<int>(m.patches[static_cast<std::size_t>(oi)].size) +
                    static_cast<int>(
                        meshes[nk]
                            ->patches[static_cast<std::size_t>(findPatchIn(
                                *meshes[nk], meshes[nk]->patches[static_cast<std::size_t>(ni)].coupling.originalPatch))]
                            .size);
            }
        }
        for (label i = 0; i < np; ++i) {
            const Patch& p = m.patches[static_cast<std::size_t>(i)];
            if (p.type != "cyclic") continue;
            const int ni = findPatchIn(m, p.coupling.neighbourPatch);
            if (ni <= i) continue;
            ncc::StitchMesh::Cyclic cy;
            cy.patch = pk + static_cast<int>(i);
            cy.nbrPatch = pk + ni;
            if (p.coupling.transform == "rotational" && !p.coupling.hasRotationAngle)
                cy.valid = false;
            else
                cy.transform = nonConformalTransform(p);
            sm.cyclics.push_back(cy);
        }
    }

    auto res = std::make_shared<ncc::StitchResult>(ncc::stitch(sm, specs));
    res->pairOrigSize.assign(mesh.patches.size(), -1);
    res->nbrPolyFaces.assign(mesh.patches.size(), {});
    for (const auto& [pi, nb] : mappedNbr) {
        std::vector<int> f = res->polyFaces[static_cast<std::size_t>(nb.first)];
        for (int& x : f) x -= nb.second;
        res->nbrPolyFaces[static_cast<std::size_t>(pi)] = std::move(f);
    }
    for (const auto& [pi, n] : pairOrigSize)
        if (pi < static_cast<int>(mesh.patches.size())) res->pairOrigSize[static_cast<std::size_t>(pi)] = n;
    if (meshes.size() > 1) {
        // This mesh's part: its patches and its faces.
        const std::size_t npOwn = mesh.patches.size();
        res->polyFaces.resize(npOwn);
        res->Sf.resize(npOwn);
        res->Cf.resize(npOwn);
        const int nfOwn = static_cast<int>(mesh.nFaces());
        std::size_t n = 0;
        for (std::size_t i = 0; i < res->changedFaces.size(); ++i)
            if (res->changedFaces[i] < nfOwn) {
                res->changedFaces[n] = res->changedFaces[i];
                res->changedSf[n] = res->changedSf[i];
                res->changedCf[n] = res->changedCf[i];
                ++n;
            }
        res->changedFaces.resize(n);
        res->changedSf.resize(n);
        res->changedCf.resize(n);
    }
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

void nonConformalRayFaces(const PolyMesh& mesh, std::vector<label>& offsets, std::vector<label>& faces) {
    offsets.clear();
    faces.clear();
    ncc::StitchMesh sm;
    std::vector<ncc::NccCoupleSpec> specs;
    const label np = static_cast<label>(mesh.patches.size());
    for (label i = 0; i < np; ++i) {
        const Patch& p = mesh.patches[static_cast<std::size_t>(i)];
        if (p.type == "nonConformalMappedWall")
            throw std::runtime_error(
                "particle tracking across non-conformal couples between regions is not supported yet");
        if (p.type != "nonConformalCyclic") continue;
        ncc::NccCoupleSpec s;
        s.patch = static_cast<int>(i);
        s.origPatch = findPatchIn(mesh, p.coupling.originalPatch);
        s.nbrPatch = findPatchIn(mesh, p.coupling.neighbourPatch);
        if (s.origPatch < 0 || s.nbrPatch < 0)
            throw std::runtime_error("nonConformalCyclic patch " + p.name + ": original or neighbour patch not found");
        s.transform = nonConformalTransform(p);
        specs.push_back(s);
    }
    if (specs.empty()) return;
    for (const Vec3& p : mesh.points) sm.points.push_back({double(p.x), double(p.y), double(p.z)});
    sm.faceOffsets.assign(mesh.faceOffsets.begin(), mesh.faceOffsets.end());
    sm.faceVertices.assign(mesh.faceVertices.begin(), mesh.faceVertices.end());
    sm.owner.assign(mesh.owner.begin(), mesh.owner.end());
    sm.nInternalFaces = static_cast<int>(mesh.nInternalFaces());
    for (const Patch& p : mesh.patches) sm.patches.push_back({static_cast<int>(p.start), static_cast<int>(p.size)});
    for (label i = 0; i < np; ++i) {
        const Patch& p = mesh.patches[static_cast<std::size_t>(i)];
        if (p.type != "cyclic") continue;
        const int ni = findPatchIn(mesh, p.coupling.neighbourPatch);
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
    const auto cand = ncc::rayCandidates(sm, specs);
    const label nIn = mesh.nInternalFaces(), nb = mesh.nFaces() - nIn;
    // particle::hitFace tries the couples of the face's patch in patch order.
    std::vector<std::vector<label>> perFace(static_cast<std::size_t>(nb));
    for (const auto& s : specs) {
        const Patch& orig = mesh.patches[static_cast<std::size_t>(s.origPatch)];
        const Patch& nbrOrig = mesh.patches[static_cast<std::size_t>(
            findPatchIn(mesh, mesh.patches[static_cast<std::size_t>(s.nbrPatch)].coupling.originalPatch))];
        const auto& c = cand[static_cast<std::size_t>(s.patch)];
        for (std::size_t f = 0; f < c.size(); ++f)
            for (int t : c[f]) perFace[static_cast<std::size_t>(orig.start - nIn) + f].push_back(nbrOrig.start + t);
    }
    offsets.assign(static_cast<std::size_t>(nb) + 1, 0);
    for (label b = 0; b < nb; ++b) {
        offsets[static_cast<std::size_t>(b) + 1] =
            offsets[static_cast<std::size_t>(b)] + static_cast<label>(perFace[static_cast<std::size_t>(b)].size());
        faces.insert(faces.end(), perFace[static_cast<std::size_t>(b)].begin(),
                     perFace[static_cast<std::size_t>(b)].end());
    }
}

}  // namespace vela

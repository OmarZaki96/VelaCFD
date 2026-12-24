// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "zone_sub_mesh.hpp"

#include <regex>
#include <stdexcept>

#include "../utilities/mesh_subset.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::functionObjects {

namespace {

bool isPattern(const std::string& s) { return s.find_first_of(".*+?|()[]{}^$\\") != std::string::npos; }

}  // namespace

ZoneSubMesh::ZoneSubMesh(const PolyMesh& mesh, const io::MeshExtras& extras, const std::vector<std::string>& zones,
                         label nLayers, const std::string& where) {
    if (parallel::active()) io::refuse("cellZones", where + ": cellZones sub-meshes in decomposed runs");
    const label nCells = mesh.nCells;
    std::vector<char> keep(static_cast<std::size_t>(nCells), 0);
    label nZones = 0;
    for (const io::Zone& z : extras.cellZones) {
        bool match = false;
        for (const std::string& s : zones)
            match = match || z.name == s || (isPattern(s) && std::regex_match(z.name, std::regex(s)));
        if (!match) continue;
        ++nZones;
        for (const label c : z.labels) {
            if (c < 0 || c >= nCells) throw std::runtime_error(where + ": cell zone " + z.name + " cell out of range");
            keep[static_cast<std::size_t>(c)] = 1;
        }
    }
    if (nZones == 0) throw std::runtime_error(where + ": no cellZone matches the cellZones entry");
    // nLayers of face neighbours (haloToCell): the cells beside the faces
    // that have one side in the set.
    const std::vector<char> zoneCells = keep;
    const label nIn = mesh.nInternalFaces();
    for (label layer = 0; layer < nLayers; ++layer) {
        std::vector<char> add(static_cast<std::size_t>(nCells), 0);
        for (label f = 0; f < nIn; ++f) {
            const auto o = static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)]);
            const auto n = static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)]);
            if (keep[o] != keep[n]) add[keep[o] ? n : o] = 1;
        }
        for (std::size_t c = 0; c < add.size(); ++c) keep[c] = keep[c] || add[c];
    }
    utilities::MeshSubset sub;
    utilities::subsetCells(mesh, keep, sub);
    // Original patches with their kept faces; coupled patches must keep
    // both sides or none.
    for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
        const Patch& pp = mesh.patches[q];
        utilities::SubsetPatch sp;
        sp.patch = pp;
        sp.info = extras.patches[q];
        sp.orig = static_cast<int>(q);
        sp.patch.start = static_cast<label>(sub.faces.size());
        for (label i = 0; i < pp.size; ++i) {
            const label f = pp.start + i;
            if (keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])])
                sub.faces.push_back({f, false});
        }
        sp.patch.size = static_cast<label>(sub.faces.size()) - sp.patch.start;
        const bool coupled = pp.type == "cyclic" || pp.type == "cyclicAMI" || pp.type == "processor" ||
                             pp.type == "cyclicSlip" || pp.type == "nonuniformTransformCyclic";
        if (coupled && sp.patch.size != 0 && sp.patch.size != pp.size)
            io::refuse("cellZones", where + ": the sub-mesh cuts the coupled patch " + pp.name);
        sub.patches.push_back(sp);
    }
    // The exposed faces: the empty patch oldInternalFaces.
    utilities::SubsetPatch ex;
    ex.patch.name = "oldInternalFaces";
    ex.patch.type = "empty";
    ex.patch.start = static_cast<label>(sub.faces.size());
    for (label f = 0; f < nIn; ++f) {
        const bool o = keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
        const bool n = keep[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
        if (o != n) sub.faces.push_back({f, n});
    }
    ex.patch.size = static_cast<label>(sub.faces.size()) - ex.patch.start;
    ex.info.name = ex.patch.name;
    ex.info.type = ex.patch.type;
    ex.info.groups = {"empty"};
    sub.patches.push_back(ex);
    utilities::finishSubset(mesh, extras, sub);

    cellMap_ = sub.cellMap;
    halo_.resize(cellMap_.size());
    for (std::size_t c = 0; c < cellMap_.size(); ++c)
        halo_[c] = zoneCells[static_cast<std::size_t>(cellMap_[c])] ? 0 : 1;
    faceMap_.resize(sub.faces.size());
    for (std::size_t f = 0; f < sub.faces.size(); ++f)
        faceMap_[f] = sub.faces[f].flip ? -1 : sub.faces[f].orig;  // exposed faces: none
    for (std::size_t f = static_cast<std::size_t>(ex.patch.start); f < sub.faces.size(); ++f) faceMap_[f] = -1;
    poly_ = std::make_unique<PolyMesh>(std::move(sub.mesh));
    fvMesh_ = std::make_unique<FvMesh>(*poly_);
    ctx_ = std::make_unique<fv::FvContext>(*fvMesh_);
}

ZoneSubMesh::~ZoneSubMesh() = default;

template <class T>
fv::VolField<T> ZoneSubMesh::interpolate(const fv::VolField<T>& f, const std::string& name) const {
    const fv::FvContext& base = f.context();
    const std::vector<T> ci = f.internal().toHost();
    const std::vector<T> cb = f.boundary().toHost();
    fv::VolField<T> out(*ctx_, name, FieldTraits<T>::uniform(0), "calculated");
    std::vector<T> in(cellMap_.size());
    for (std::size_t c = 0; c < cellMap_.size(); ++c) in[c] = ci[static_cast<std::size_t>(cellMap_[c])];
    out.setInternal(in);
    const label nIn = ctx_->nInternalFaces(), nb = ctx_->nBoundaryFaces(), bIn = base.nInternalFaces();
    std::vector<T> b(static_cast<std::size_t>(nb), FieldTraits<T>::uniform(0));
    for (label k = 0; k < nb; ++k) {
        const label o = faceMap_[static_cast<std::size_t>(nIn + k)];
        if (o >= bIn) b[static_cast<std::size_t>(k)] = cb[static_cast<std::size_t>(o - bIn)];
    }
    out.boundary().assign(b);
    return out;
}

fv::surfaceScalarField ZoneSubMesh::interpolate(const fv::surfaceScalarField& f) const {
    const std::vector<scalar> v = f.toHost();
    fv::surfaceScalarField out(*ctx_, f.name(), scalar(0));
    std::vector<scalar> o(faceMap_.size(), scalar(0));
    for (std::size_t k = 0; k < faceMap_.size(); ++k)
        if (faceMap_[k] >= 0) o[k] = v[static_cast<std::size_t>(faceMap_[k])];
    out.values().assign(o);
    return out;
}

template <class T>
std::vector<T> ZoneSubMesh::mapToZone(const fv::VolField<T>& sub, label nBaseCells) const {
    std::vector<T> out(static_cast<std::size_t>(nBaseCells), FieldTraits<T>::uniform(0));
    const std::vector<T> s = sub.internal().toHost();
    for (std::size_t c = 0; c < cellMap_.size(); ++c)
        if (!halo_[c]) out[static_cast<std::size_t>(cellMap_[c])] = s[c];
    return out;
}

template fv::VolField<scalar> ZoneSubMesh::interpolate(const fv::VolField<scalar>&, const std::string&) const;
template fv::VolField<Vec3> ZoneSubMesh::interpolate(const fv::VolField<Vec3>&, const std::string&) const;
template std::vector<scalar> ZoneSubMesh::mapToZone(const fv::VolField<scalar>&, label) const;
template std::vector<Vec3> ZoneSubMesh::mapToZone(const fv::VolField<Vec3>&, label) const;

}  // namespace vela::functionObjects

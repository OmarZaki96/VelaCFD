// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "mesh_subset.hpp"

#include <iostream>
#include <map>
#include <stdexcept>

#include "field_files.hpp"
#include "par_hooks.hpp"
#include "vela/io/notices.hpp"

namespace vela::utilities {

namespace {

// Per-face entries of a patch: "uniform X" or "nonuniform List<T> ...",
// value included.
struct FaceEntry {
    std::string key;
    int nc;
    const char* type;
};

std::vector<FaceEntry> faceEntries(const io::Dictionary& d, int fieldNc, const char* tool) {
    std::vector<FaceEntry> out;
    for (const io::Entry* e : d.entries()) {
        if (e->isDict()) continue;
        const io::TokenList& t = e->stream();
        if (t.size() < 2) continue;
        if (t[0].isWord("nonuniform")) {
            // An empty list is written "nonuniform 0()": no type.
            if (t[1].isNumber() && t[1].number() == 0 && (t.size() == 2 || (t.size() == 4 && t[2].isPunct('(')))) {
                out.push_back({e->keyword(), fieldNc,
                               fieldNc == 1   ? "scalar"
                               : fieldNc == 3 ? "vector"
                               : fieldNc == 6 ? "symmTensor"
                                              : "tensor"});
                continue;
            }
            const int nc = listComponents(t[1]);
            if (nc == 0)
                io::refuse(tool,
                           d.path() + "/" + e->keyword() + ": list entries other than scalar/vector/tensor lists");
            out.push_back({e->keyword(), nc, listType(nc, t[1])});
        } else if (t[0].isWord("uniform")) {
            int nc = 1;
            if (t[1].isPunct('(')) {
                nc = 0;
                for (std::size_t i = 2; i < t.size() && !t[i].isPunct(')'); ++i) ++nc;
            }
            const char* type = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
            (void)fieldNc;
            out.push_back({e->keyword(), nc, type});
        }
    }
    return out;
}

// The warning of OpenFOAM's basic conditions whose mapping constructor
// gets faces it cannot map (exposed faces added to the patch). `real`:
// the type is a real class (else a generic patch field, which is silent).
void warnUnmapped(const std::string& type, bool real, const std::string& cls0, const std::string& field,
                  const std::string& patch, const std::string& path, const char* tool) {
    if (!real) return;
    static const std::map<std::string, std::string> bases = {
#include "patch_mapper_bases.inc"
    };
    const auto it = bases.find(type);
    if (it == bases.end())
        io::refuse(tool, path + ": patch " + patch + ": " + type +
                             " gaining exposed faces (whether OpenFOAM warns is not decoded)");
    const std::string& b = it->second;
    if (b.empty()) return;
    // (v2412: its own line numbers and "From <function>".)
    const bool esi2412 = !io::foundationDialect() && io::esiVersion() >= 2412;
    const int line = b == "fixedValue"      ? (esi2412 ? 82 : 81)
                     : b == "fixedGradient" ? (esi2412 ? 119 : 74)
                     : b == "mixed"         ? (esi2412 ? 157 : 80)
                                            : 63;
    const char* t = cls0.find("SphericalTensor") != std::string::npos ? "Foam::SphericalTensor<double>"
                    : cls0.find("SymmTensor") != std::string::npos    ? "Foam::SymmTensor<double>"
                    : cls0.find("Tensor") != std::string::npos        ? "Foam::Tensor<double>"
                    : cls0.find("Vector") != std::string::npos        ? "Foam::Vector<double>"
                                                                      : "double";
    const std::string cls = b + "FvPatchField";
    // v2412: a type of another library runs its own instance of the base
    // constructor, compiled with another file path (fvMotionSolvers': the
    // lnInclude one); others are not decoded.
    std::string file = "fields/fvPatchFields/basic/" + b + "/" + cls + ".C";
    if (esi2412 && !finiteVolumeTypes().count(type)) {
        if (type != "cellMotion")
            io::refuse(tool, path + ": patch " + patch + ": " + type +
                                 " gaining exposed faces (its library's OpenFOAM v2412 warning is not decoded)");
        file = "./src/finiteVolume/lnInclude/" + cls + ".C";
    }
    std::cout << "--> FOAM Warning : \n    From " << (esi2412 ? "" : "function ") << "Foam::" << cls
              << "<Type>::" << cls << "(const Foam::" << cls
              << "<Type>&, const Foam::fvPatch&, const Foam::DimensionedField<Type, Foam::volMesh>&, const "
                 "Foam::fvPatchFieldMapper&) [with Type = "
              << t << "]\n    in file " << file << " at line " << line << "\n    On field subset" << field << " patch "
              << patch << " patchField " << b
              << " : mapper does not map all values.\n    To avoid this warning fully specify the mapping in derived "
                 "patch fields.\n";
}

}  // namespace

void subsetCells(const PolyMesh& mesh, const std::vector<char>& keep, MeshSubset& sub) {
    const label nCells = mesh.nCells;
    sub.cellMap.clear();
    sub.newCell.assign(static_cast<std::size_t>(nCells), -1);
    for (label c = 0; c < nCells; ++c)
        if (keep[static_cast<std::size_t>(c)]) {
            sub.newCell[static_cast<std::size_t>(c)] = static_cast<label>(sub.cellMap.size());
            sub.cellMap.push_back(c);
        }
    sub.faces.clear();
    for (label f = 0; f < mesh.nInternalFaces(); ++f)
        if (keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])] &&
            keep[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])])
            sub.faces.push_back({f, false});
    sub.nInternal = static_cast<label>(sub.faces.size());
}

void finishSubset(const PolyMesh& mesh, const io::MeshExtras& extras, MeshSubset& sub) {
    // Points: the used ones, in original order.
    sub.newPoint.assign(static_cast<std::size_t>(mesh.nPoints()), -1);
    sub.pointMap.clear();
    for (const SubsetFace& nf : sub.faces) {
        const label* v = mesh.face(nf.orig);
        for (label k = 0; k < mesh.faceSize(nf.orig); ++k) sub.newPoint[static_cast<std::size_t>(v[k])] = 0;
    }
    for (label p = 0; p < mesh.nPoints(); ++p)
        if (sub.newPoint[static_cast<std::size_t>(p)] == 0) {
            sub.newPoint[static_cast<std::size_t>(p)] = static_cast<label>(sub.pointMap.size());
            sub.pointMap.push_back(p);
        }

    PolyMesh& out = sub.mesh;
    out = PolyMesh();
    out.nCells = static_cast<label>(sub.cellMap.size());
    for (label p : sub.pointMap) out.points.push_back(mesh.points[static_cast<std::size_t>(p)]);
    out.faceOffsets.push_back(0);
    for (std::size_t i = 0; i < sub.faces.size(); ++i) {
        const SubsetFace& nf = sub.faces[i];
        const label* v = mesh.face(nf.orig);
        const label n = mesh.faceSize(nf.orig);
        out.faceVertices.push_back(sub.newPoint[static_cast<std::size_t>(v[0])]);
        for (label k = 1; k < n; ++k)
            out.faceVertices.push_back(sub.newPoint[static_cast<std::size_t>(v[nf.flip ? n - k : k])]);
        out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
        const label o = mesh.owner[static_cast<std::size_t>(nf.orig)];
        if (static_cast<label>(i) < sub.nInternal) {
            out.owner.push_back(sub.newCell[static_cast<std::size_t>(o)]);
            out.neighbour.push_back(
                sub.newCell[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(nf.orig)])]);
        } else {
            const label c = nf.flip ? mesh.neighbour[static_cast<std::size_t>(nf.orig)] : o;
            out.owner.push_back(sub.newCell[static_cast<std::size_t>(c)]);
        }
    }
    io::MeshExtras& ox = sub.extras;
    ox = io::MeshExtras();
    for (const SubsetPatch& sp : sub.patches) {
        out.patches.push_back(sp.patch);
        ox.patches.push_back(sp.info);
    }
    ox.binary = extras.binary;

    // Zones keep their kept members.
    sub.faceBack.clear();
    for (std::size_t i = 0; i < sub.faces.size(); ++i)
        sub.faceBack[sub.faces[i].orig] = {static_cast<label>(i), sub.faces[i].flip};
    for (const io::Zone& z : extras.cellZones) {
        io::Zone nz{z.name, z.type, {}, {}};
        for (label c : z.labels)
            if (sub.newCell[static_cast<std::size_t>(c)] >= 0)
                nz.labels.push_back(sub.newCell[static_cast<std::size_t>(c)]);
        ox.cellZones.push_back(nz);
    }
    for (const io::Zone& z : extras.faceZones) {
        io::Zone nz{z.name, z.type, {}, {}};
        for (std::size_t i = 0; i < z.labels.size(); ++i) {
            auto it = sub.faceBack.find(z.labels[i]);
            if (it == sub.faceBack.end()) continue;
            nz.labels.push_back(it->second.first);
            const bool fl = i < z.flipMap.size() && z.flipMap[i];
            nz.flipMap.push_back(it->second.second ? !fl : fl);
        }
        ox.faceZones.push_back(nz);
    }
    for (const io::Zone& z : extras.pointZones) {
        io::Zone nz{z.name, z.type, {}, {}};
        for (label p : z.labels)
            if (sub.newPoint[static_cast<std::size_t>(p)] >= 0)
                nz.labels.push_back(sub.newPoint[static_cast<std::size_t>(p)]);
        ox.pointZones.push_back(nz);
    }
}

io::FieldData subsetField(const io::FieldData& read, const PolyMesh& mesh, const MeshSubset& sub,
                          const std::string& path, const io::WriteOptions& wo, const char* tool,
                          bool newPatchesCalculated, const std::vector<std::string>& libNames, bool mapperWarnings) {
    const int nc = read.nComponents;
    const auto internal = read.internalValues(static_cast<std::size_t>(mesh.nCells));
    const auto& faces = sub.faces;
    // The field as OpenFOAM holds it once read: constructor-time values,
    // then every patch in the form its condition writes; the mapping below
    // carries its per-face entries over. A new field: other top-level
    // entries are not written.
    io::FieldData f = read;
    f.extra = io::Dictionary{};
    evaluateUnsetPatchValues(f, internal, nc, mesh, wo, path, tool);
    // With controlDict libs, their patch types are real classes, written
    // in their own form.
    std::vector<char> libForm(f.patches.size(), 0);
    // (ESI constructs more types itself, and a generic type writes its
    // entries token-spaced: always, as in v1912.)
    if (!libNames.empty() || !io::foundationDialect()) {
        for (std::size_t p = 0; p < f.patches.size(); ++p) {
            const LibraryPatchType how = libraryPatchType(f.className, f.patches[p].type, libNames);
            if (how == LibraryPatchType::unknown)
                io::refuse(tool, path + ": patch " + mesh.patches[p].name + ": " + f.patches[p].type +
                                     " with controlDict libs whose patch field types are not known");
            libForm[p] = how == LibraryPatchType::library;
        }
        decomposeLibraryForms(f, path, mesh, wo, libNames, tool);
        // genericPatchField (v1912 and ESI) writes its other entries with
        // every token separated by a space.
        if (!io::foundationDialect())
            for (io::PatchFieldData& pd : f.patches)
                if (libraryPatchType(f.className, pd.type, libNames) == LibraryPatchType::generic)
                    spaceGenericEntries(pd, wo);
        // A value the library form writes last is held outside the
        // dictionary: put it there for the mapping.
        const char* ltype = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
        for (std::size_t p = 0; p < f.patches.size(); ++p) {
            io::PatchFieldData& pd = f.patches[p];
            if (!libForm[p] || !pd.hasValue || pd.dict.findEntry("value", false, false)) continue;
            pd.dict.setText("value", dictFieldText(f.patchValues(p, static_cast<std::size_t>(mesh.patches[p].size)), nc,
                                                   ltype, wo));
        }
    }
    for (std::size_t p = 0; p < f.patches.size(); ++p) {
        io::PatchFieldData& pd = f.patches[p];
        const Patch& mp = mesh.patches[p];
        if (pd.type == "empty" || libForm[p]) continue;
        std::vector<double> pi;
        for (label i = 0; i < mp.size; ++i) {
            const label c = mesh.owner[static_cast<std::size_t>(mp.start + i)];
            for (int k = 0; k < nc; ++k) pi.push_back(internal[static_cast<std::size_t>(c * nc + k)]);
        }
        bool owner = true;
        for (std::size_t q = 0; q < mesh.patches.size(); ++q)
            if (!mp.coupling.neighbourPatch.empty() && mesh.patches[q].name == mp.coupling.neighbourPatch)
                owner = p < q;
        try {
            writtenForm(pd, pi, nc, mp.size, owner, wo, path + ": patch " + mp.name, tool, f.name);
        } catch (const io::UnsupportedError&) {
            throw;
        } catch (const std::exception& e) {
            io::refuse(tool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
        }
        if (pd.type != "cyclicAMI" && noValuePatchTypes().count(pd.type)) pd.hasValue = false;
    }
    io::FieldData o = f;
    o.internalUniform = false;
    o.internal.clear();
    for (label c : sub.cellMap)
        for (int k = 0; k < nc; ++k) o.internal.push_back(internal[static_cast<std::size_t>(c * nc + k)]);
    if (!o.internal.empty() && allSame(o.internal, nc)) {
        o.internalUniform = true;
        o.internal.resize(static_cast<std::size_t>(nc));
    }
    o.patches.clear();
    for (const SubsetPatch& sp : sub.patches) {
        const Patch& pp = sp.patch;
        io::PatchFieldData pd;
        pd.name = pp.name;
        if (sp.orig < 0) {
            if (newPatchesCalculated) {
                // (OpenFOAM 14's splitMeshRegions adds the interface patches
                // as extrapolatedCalculated and sets them to the cell values.)
                const bool of14 = io::foundationVersion() >= 14;
                const char* newType = of14 ? "extrapolatedCalculated" : "calculated";
                pd.type = newType;
                pd.dict.setText("type", newType);
                pd.hasValue = true;
                pd.valueUniform = false;
                pd.value.assign(static_cast<std::size_t>(pp.size * nc), 0.0);
                for (label i = 0; i < pp.size && of14; ++i) {
                    const SubsetFace& sf = sub.faces[static_cast<std::size_t>(pp.start + i)];
                    const label c = sf.flip ? mesh.neighbour[static_cast<std::size_t>(sf.orig)]
                                            : mesh.owner[static_cast<std::size_t>(sf.orig)];
                    for (int k = 0; k < nc; ++k)
                        pd.value[static_cast<std::size_t>(i * nc + k)] = internal[static_cast<std::size_t>(c * nc + k)];
                }
                const char* type = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
                pd.dict.setText("value", dictFieldText(pd.value, nc, type, wo));
            } else {
                pd.type = "empty";
                pd.dict.setText("type", "empty");
            }
            o.patches.push_back(std::move(pd));
            continue;
        }
        const std::size_t q = static_cast<std::size_t>(sp.orig);
        const io::PatchFieldData& src = f.patches[q];
        pd.type = src.type;
        pd.dict = src.dict;
        pd.typeInPlace = src.typeInPlace;
        pd.valueInPlace = src.valueInPlace;
        if (src.type == "empty") {
            pd.hasValue = src.hasValue;
            o.patches.push_back(std::move(pd));
            continue;
        }
        const label o0 = mesh.patches[q].start;
        const label nOrig = mesh.patches[q].size;
        const label firstExposed = sp.firstExposed;
        const bool gotExposed = firstExposed >= 0;
        if (mapperWarnings && gotExposed && pp.start + pp.size > firstExposed)
            warnUnmapped(src.type, libForm[q] || finiteVolumeTypes().count(src.type), read.className, read.name,
                         pp.name, path, tool);
        const bool real = libForm[q] || finiteVolumeTypes().count(src.type);
        const bool ffp = src.type == "fixedFluxPressure" && !libForm[q];
        std::map<std::string, std::vector<double>> mapped;
        for (const FaceEntry& e : faceEntries(src.dict, nc, tool)) {
            const std::vector<double> full = io::readPatchEntry(src.dict, e.key, e.nc, static_cast<std::size_t>(nOrig));
            const bool exposedHere = gotExposed && pp.start + pp.size > firstExposed;
            if (exposedHere && e.nc != nc)
                io::refuse(tool,
                           path + ": patch " + pp.name + " entry " + e.key + " has a different type than the field");
            // A generic patch field maps its other entries into fresh,
            // uninitialised lists: no defined values on the new faces.
            if (exposedHere && !real && e.key != "value")
                io::refuse(tool, path + ": patch " + pp.name + ": generic " + src.type + " entry " + e.key +
                                     " on exposed faces (OpenFOAM leaves it uninitialised)");
            // fixedFluxPressure zeroes the gradient of unmapped faces.
            const bool zeroExposed = ffp && e.key == "gradient";
            // v2412 maps a real type's other entries into uninitialised
            // lists too (only the value takes the cells' values).
            if (exposedHere && e.key != "value" && !zeroExposed && !io::foundationDialect() && io::esiVersion() >= 2412)
                io::refuse(tool, path + ": patch " + pp.name + ": " + src.type + " entry " + e.key +
                                     " on exposed faces (OpenFOAM v2412 leaves it uninitialised)");
            std::vector<double> v;
            for (label i = 0; i < pp.size; ++i) {
                const SubsetFace& nf = faces[static_cast<std::size_t>(pp.start + i)];
                if (gotExposed && pp.start + i >= firstExposed && zeroExposed) {
                    for (int k = 0; k < nc; ++k) v.push_back(0.0);
                } else if (gotExposed && pp.start + i >= firstExposed) {
                    const label c = nf.flip ? mesh.neighbour[static_cast<std::size_t>(nf.orig)]
                                            : mesh.owner[static_cast<std::size_t>(nf.orig)];
                    for (int k = 0; k < nc; ++k) v.push_back(internal[static_cast<std::size_t>(c * nc + k)]);
                } else {
                    const label li = nf.orig - o0;
                    for (int k = 0; k < e.nc; ++k) v.push_back(full[static_cast<std::size_t>(li * e.nc + k)]);
                }
            }
            mapped[e.key] = v;
            if (e.key == "value") {
                pd.hasValue = true;
                pd.valueUniform = false;
                pd.value = v;
                pd.dict.setText("value", dictFieldText(v, e.nc, e.type, wo));
            } else {
                pd.dict.setText(e.key, dictFieldText(v, e.nc, e.type, wo));
            }
        }
        // fixedFluxPressure's mapping constructor re-evaluates the value:
        // patch internal + gradient/deltaCoeffs (the gradient all zero here).
        if (ffp && pd.hasValue) {
            for (double g : mapped["gradient"])
                if (g != 0)
                    io::refuse(tool, path + ": patch " + pp.name + ": fixedFluxPressure with a nonzero gradient");
            pd.value.clear();
            for (label i = 0; i < pp.size; ++i) {
                const SubsetFace& nf = faces[static_cast<std::size_t>(pp.start + i)];
                const bool exp = gotExposed && pp.start + i >= firstExposed;
                const label c = exp && nf.flip ? mesh.neighbour[static_cast<std::size_t>(nf.orig)]
                                               : mesh.owner[static_cast<std::size_t>(nf.orig)];
                pd.value.push_back(internal[static_cast<std::size_t>(c)]);
            }
            pd.valueUniform = false;
            pd.dict.setText("value", dictFieldText(pd.value, 1, "scalar", wo));
        }
        // uniformFixedValue re-evaluates its Function1 (a constant here)
        // on every face after mapping, exposed faces included.
        if (!libForm[q] && pd.type == "uniformFixedValue" && pd.hasValue && src.value.size() >= std::size_t(nc)) {
            pd.value.clear();
            for (label i = 0; i < pp.size; ++i)
                pd.value.insert(pd.value.end(), src.value.begin(), src.value.begin() + nc);
            pd.valueUniform = false;
            pd.dict.setText("value", dictFieldText(pd.value, nc,
                                                   nc == 1   ? "scalar"
                                                   : nc == 3 ? "vector"
                                                   : nc == 6 ? "symmTensor"
                                                             : "tensor",
                                                   wo));
        }
        // The value entry OpenFOAM writes for the type (library forms
        // keep theirs).
        if (!libForm[q] && noValuePatchTypes().count(pd.type)) {
            pd.hasValue = false;
            pd.value.clear();
        }
        o.patches.push_back(std::move(pd));
    }
    return o;
}

}  // namespace vela::utilities

// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "mesh_subset.hpp"

#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/notices.hpp"

namespace vela::utilities {

namespace {

bool allSame(const std::vector<double>& v, int nc) {
    for (std::size_t i = static_cast<std::size_t>(nc); i < v.size(); ++i)
        if (v[i] != v[i % static_cast<std::size_t>(nc)]) return false;
    return true;
}

std::string entryText(const std::vector<double>& v, int nc, const char* type, const io::WriteOptions& opts) {
    if (!v.empty() && allSame(v, nc)) {
        std::string s = "uniform ";
        if (nc == 1) {
            io::appendScalar(s, v[0], opts.precision);
        } else {
            s += "(";
            for (int k = 0; k < nc; ++k) {
                if (k) s += " ";
                io::appendScalar(s, v[static_cast<std::size_t>(k)], opts.precision);
            }
            s += ")";
        }
        return s;
    }
    return listText(v, nc, type, opts);
}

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

// Patch dictionaries as OpenFOAM writes them back: totalPressure lists
// U and phi when not the defaults, then rho, psi and gamma; fixedMean's
// meanValue is a Function1 ("constant X").
void writtenForm(io::PatchFieldData& pd, const std::string& path, const char* tool) {
    io::Dictionary& d = pd.dict;
    if (pd.type == "totalPressure") {
        io::Dictionary out;
        auto word = [&](const char* key, const char* def) {
            const io::Entry* e = d.findEntry(key, false, false);
            if (e && e->isStream()) return e->stream();
            return io::TokenList{def[0] >= '0' && def[0] <= '9' ? io::Token::makeLabel(def[0] - '0')
                                                                : io::Token::makeWord(def)};
        };
        out.set("type", d.lookupStream("type"));
        for (const char* k : {"U", "phi"}) {
            const io::Entry* e = d.findEntry(k, false, false);
            if (e && e->isStream() && !(e->stream().size() == 1 && e->stream()[0].isWord(k))) out.set(k, e->stream());
        }
        out.set("rho", word("rho", "rho"));
        out.set("psi", word("psi", "none"));
        out.set("gamma", word("gamma", "1"));
        for (const io::Entry* e : d.entries()) {
            const std::string& k = e->keyword();
            if (k == "type" || k == "U" || k == "phi" || k == "rho" || k == "psi" || k == "gamma" || k == "value")
                continue;
            if (e->isDict())
                out.set(k, e->dict());
            else
                out.set(k, e->stream());
        }
        if (const io::Entry* e = d.findEntry("value", false, false)) out.set("value", e->stream());
        d = std::move(out);
    } else if (pd.type == "fixedMean") {
        const io::Entry* e = d.findEntry("meanValue", false, false);
        if (e && e->isStream() && e->stream().size() == 1 && e->stream()[0].isNumber()) {
            io::TokenList t{io::Token::makeWord("constant"), e->stream()[0]};
            d.set("meanValue", t);
        } else if (!(e && e->isStream() && e->stream().size() == 2 && e->stream()[0].isWord("constant"))) {
            io::refuse(tool, path + ": patch " + pd.name + ": fixedMean meanValue other than a constant");
        }
    }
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

io::FieldData subsetField(const io::FieldData& f, const PolyMesh& mesh, const MeshSubset& sub, const std::string& path,
                          const io::WriteOptions& wo, const char* tool, bool newPatchesCalculated) {
    const int nc = f.nComponents;
    const auto internal = f.internalValues(static_cast<std::size_t>(mesh.nCells));
    const auto& faces = sub.faces;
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
                pd.type = "calculated";
                pd.dict.setText("type", "calculated");
                pd.hasValue = true;
                pd.valueUniform = false;
                pd.value.assign(static_cast<std::size_t>(pp.size * nc), 0.0);
                const char* type = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
                pd.dict.setText(
                    "value", pd.value.empty() ? listText(pd.value, nc, type, wo) : entryText(pd.value, nc, type, wo));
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
        if (src.type == "empty") {
            pd.hasValue = src.hasValue;
            o.patches.push_back(std::move(pd));
            continue;
        }
        const label o0 = mesh.patches[q].start;
        const label nOrig = mesh.patches[q].size;
        const label firstExposed = sp.firstExposed;
        const bool gotExposed = firstExposed >= 0;
        std::map<std::string, std::vector<double>> mapped;
        for (const FaceEntry& e : faceEntries(src.dict, nc, tool)) {
            const std::vector<double> full = io::readPatchEntry(src.dict, e.key, e.nc, static_cast<std::size_t>(nOrig));
            if (gotExposed && e.nc != nc)
                io::refuse(tool,
                           path + ": patch " + pp.name + " entry " + e.key + " has a different type than the field");
            std::vector<double> v;
            for (label i = 0; i < pp.size; ++i) {
                const SubsetFace& nf = faces[static_cast<std::size_t>(pp.start + i)];
                if (gotExposed && pp.start + i >= firstExposed) {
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
                pd.dict.setText("value", v.empty() ? listText(v, e.nc, e.type, wo) : entryText(v, e.nc, e.type, wo));
            } else {
                pd.dict.setText(e.key, v.empty() ? listText(v, e.nc, e.type, wo) : entryText(v, e.nc, e.type, wo));
            }
        }
        // The value entry OpenFOAM writes for the type.
        if (noValuePatchTypes().count(pd.type)) {
            pd.hasValue = false;
            pd.value.clear();
        } else if (pd.type == "uniformFixedValue") {
            // Re-evaluated from uniformValue (a constant).
            const io::TokenList& t = src.dict.lookupStream("uniformValue");
            std::size_t i = t.size() > 0 && t[0].isWord("constant") ? 1 : 0;
            std::vector<double> c;
            if (i < t.size() && t[i].isPunct('(')) {
                for (++i; i < t.size() && !t[i].isPunct(')'); ++i) c.push_back(t[i].number());
            } else if (i < t.size()) {
                c.push_back(t[i].number());
            }
            if (static_cast<int>(c.size()) != nc)
                io::refuse(tool, path + ": patch " + pp.name + ": uniformValue other than a constant");
            pd.hasValue = true;
            pd.valueUniform = false;
            pd.value.clear();
            for (label i2 = 0; i2 < pp.size; ++i2) pd.value.insert(pd.value.end(), c.begin(), c.end());
        } else if (!pd.hasValue) {
            const char* key = pd.type == "totalPressure" ? "p0"
                              : pd.type == "inletOutlet" ? "inletValue"
                              : pd.type == "outletInlet" ? "outletValue"
                                                         : nullptr;
            if (key && mapped.count(key)) {
                pd.hasValue = true;
                pd.valueUniform = false;
                pd.value = mapped[key];
            } else if (pd.type == "fixedFluxPressure") {
                io::refuse(tool, path + ": patch " + pp.name + ": fixedFluxPressure without a value");
            }
        }
        writtenForm(pd, path, tool);
        o.patches.push_back(std::move(pd));
    }
    return o;
}

}  // namespace vela::utilities

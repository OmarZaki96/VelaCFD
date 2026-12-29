// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's fvMesh/polyFaces, as its surfaceLabelField writes it:
// "polyFaces" for conformal patches (constraint label types carry their
// patchType), "nonConformalPolyFaces" with the patch type, size and the
// poly faces for non-conformal ones (nonConformalMappedPolyFaces for mapped
// walls). Binary label lists are 32 bit; an empty one has no parentheses.
#include "poly_faces.hpp"

#include <cstdint>
#include <stdexcept>

#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "../mesh/ncc/stitcher.hpp"

namespace vela::utilities {

std::string polyFacesText(const std::vector<PolyFacesPatch>& patches, const std::string& location,
                          const io::WriteOptions& opts) {
    std::string text = io::fileHeader("surfaceLabelField", location, "polyFaces", opts);
    text += "dimensions      [];\n\ninternalField   uniform -1;\n\nboundaryField\n{\n";
    auto labels = [&](const std::vector<label>& v) {
        // (Field::writeEntry: a non-empty field of one value is uniform.)
        bool uniform = !v.empty();
        for (label x : v) uniform = uniform && x == v[0];
        if (uniform) return "uniform " + std::to_string(v[0]) + ";";
        std::string out = "nonuniform List<label> ";
        if (opts.binary) {
            out += "\n" + std::to_string(v.size()) + "\n";
            if (!v.empty()) {
                out += "(";
                for (label x : v) {
                    const std::int32_t y = static_cast<std::int32_t>(x);
                    out.append(reinterpret_cast<const char*>(&y), sizeof y);
                }
                out += ")";
            }
            return out + ";";
        }
        if (v.size() <= 10) {
            out += std::to_string(v.size()) + "(";
            for (std::size_t i = 0; i < v.size(); ++i) out += (i ? " " : "") + std::to_string(v[i]);
            return out + ");";
        }
        out += "\n" + std::to_string(v.size()) + "\n(\n";
        for (label x : v) out += std::to_string(x) + "\n";
        return out + ")\n;";
    };
    // A List<label> entry (List::writeEntry): N{v} when every value is the
    // same, else N(...), the values in a column past ten.
    auto list = [&](const std::vector<label>& v) {
        auto raw = [](label x) {
            const std::int32_t y = static_cast<std::int32_t>(x);
            return std::string(reinterpret_cast<const char*>(&y), sizeof y);
        };
        bool uniform = v.size() > 1;
        for (label x : v) uniform = uniform && x == v[0];
        std::string out = "List<label> ";
        if (uniform)
            return out + std::to_string(v.size()) + "{" + (opts.binary ? raw(v[0]) : std::to_string(v[0])) + "}";
        if (opts.binary) {
            out += std::to_string(v.size()) + "(";
            for (label x : v) out += raw(x);
            return out + ")";
        }
        if (v.size() <= 10) {
            out += std::to_string(v.size()) + "(";
            for (std::size_t i = 0; i < v.size(); ++i) out += (i ? " " : "") + std::to_string(v[i]);
            return out + ")";
        }
        out += "\n" + std::to_string(v.size()) + "\n(\n";
        for (label x : v) out += std::to_string(x) + "\n";
        return out + ")\n";
    };
    const std::vector<label> none;
    for (const PolyFacesPatch& p : patches) {
        text += "    " + p.name + "\n    {\n";
        if (p.type.rfind("nonConformal", 0) != 0) {
            text += "        type            polyFaces;\n";
            if (p.type == "cyclic" || p.type == "processor" || p.type == "processorCyclic")
                text += "        patchType       " + p.type + ";\n";
            text += "    }\n";
            continue;
        }
        const std::vector<label>& v = p.faces ? *p.faces : none;
        text += p.type == "nonConformalMappedWall"
                    ? std::string("        type            nonConformalMappedPolyFaces;\n")
                    : "        type            nonConformalPolyFaces;\n        patchType       " + p.type + ";\n";
        text += "        size            " + std::to_string(v.size()) + ";\n";
        if (p.procOffsets && !p.procOffsets->empty()) text += "        procOffsets     " + list(*p.procOffsets) + ";\n";
        text += "        value           " + labels(v) + "\n    }\n";
    }
    return text + "}\n" + io::fileFooter();
}

std::string stitchedPolyFacesText(const FvMesh& mesh, const std::string& location, const io::WriteOptions& opts) {
    const std::vector<Patch>& patches = mesh.patches();
    bool moving = false;
    for (const Patch& p : patches) moving = moving || (p.type.rfind("nonConformal", 0) == 0 && p.coupling.stitchMoving);
    if (!moving) return {};
    const Couplings& cp = mesh.couplings();
    const std::vector<label>& polyFace = mesh.polyFaces();
    std::vector<std::vector<label>> faces(patches.size());
    std::vector<std::vector<label>> offsets(patches.size());
    const ncc::StitchResult* st = mesh.stitchResult();
    std::vector<PolyFacesPatch> out;
    for (std::size_t pi = 0; pi < patches.size(); ++pi) {
        const Patch& p = patches[pi];
        PolyFacesPatch e{p.name, p.type, nullptr};
        if (p.type.rfind("nonConformal", 0) == 0) {
            const label i = static_cast<label>(pi);
            const label n = mesh.writtenPatchSize(i);
            std::vector<label>& v = faces[pi];
            v.reserve(static_cast<std::size_t>(n));
            const bool ghosts = cp.patchGhostStart.size() > pi && cp.patchGhostStart[pi] >= 0;
            for (label k = 0; k < n; ++k)
                v.push_back(ghosts ? cp.ghostFace[static_cast<std::size_t>(cp.patchGhostStart[pi] + k)]
                                   : polyFace[static_cast<std::size_t>(p.start + k)]);
            e.faces = &v;
            if (st && st->procOffsets.size() > pi && !st->procOffsets[pi].empty()) {
                offsets[pi].assign(st->procOffsets[pi].begin(), st->procOffsets[pi].end());
                e.procOffsets = &offsets[pi];
            }
        }
        out.push_back(e);
    }
    return polyFacesText(out, location, opts);
}

void writeStitchedPolyFaces(const FvMesh& mesh, const std::string& dataDir, const std::string& rel,
                            const io::WriteOptions& opts) {
    const std::string text = stitchedPolyFacesText(mesh, rel + "/fvMesh", opts);
    if (text.empty()) return;
    io::writeFileContents(dataDir + "/" + rel + "/fvMesh/polyFaces", text, opts.compress);
}

std::map<std::string, std::vector<label>> readNonConformalPolyFaces(const std::string& path) {
    const io::Dictionary d = io::readDictionary(path);
    std::map<std::string, std::vector<label>> out;
    const io::Dictionary* bf = d.findDict("boundaryField");
    if (!bf) throw std::runtime_error(path + ": no boundaryField");
    for (const io::Entry* e : bf->entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& p = e->dict();
        const std::string type = p.get<std::string>("type");
        if (type != "nonConformalPolyFaces" && type != "nonConformalMappedPolyFaces") continue;
        const label size = p.get<label>("size");
        const io::Entry* ve = p.findEntry("value", false, false);
        if (!ve || !ve->isStream()) throw std::runtime_error(path + ": patch " + e->keyword() + ": no value");
        io::TokenStream ts(ve->stream(), path + ": patch " + e->keyword() + " value");
        bool uniform = false;
        std::vector<double> raw;
        io::readFieldValue(ts, 1, uniform, raw);
        std::vector<label> v;
        if (uniform && size > 0) raw.assign(static_cast<std::size_t>(size), raw.empty() ? 0.0 : raw[0]);
        if (uniform && size == 0) raw.clear();
        for (double x : raw) v.push_back(static_cast<label>(x));
        if (static_cast<label>(v.size()) != size)
            throw std::runtime_error(path + ": patch " + e->keyword() + ": " + std::to_string(v.size()) +
                                     " poly faces for size " + std::to_string(size));
        out[e->keyword()] = std::move(v);
    }
    return out;
}

std::map<std::string, std::vector<label>> readMappedProcOffsets(const std::string& path) {
    const io::Dictionary d = io::readDictionary(path);
    std::map<std::string, std::vector<label>> out;
    const io::Dictionary* bf = d.findDict("boundaryField");
    if (!bf) throw std::runtime_error(path + ": no boundaryField");
    for (const io::Entry* e : bf->entries()) {
        if (!e->isDict() || e->dict().getOrDefault<std::string>("type", "") != "nonConformalMappedPolyFaces") continue;
        const io::Entry* oe = e->dict().findEntry("procOffsets", false, false);
        if (!oe || !oe->isStream()) continue;
        const io::TokenList& t = oe->stream();
        const std::string where = path + ": patch " + e->keyword() + " procOffsets";
        std::size_t i = 0;
        // (The parser reads List<label> N(...) / N{v} as one compound token.)
        if (t.size() == 1 && t[0].type == io::Token::Type::Compound && t[0].compound) {
            const io::CompoundList& c = *t[0].compound;
            std::vector<label> v;
            if (c.isLabel)
                for (const auto x : c.labels) v.push_back(static_cast<label>(x));
            else
                for (const double x : c.data) v.push_back(static_cast<label>(x));
            out[e->keyword()] = std::move(v);
            continue;
        }
        while (i < t.size() && !t[i].isLabel() && !t[i].isPunct('(') && !t[i].isPunct('{')) ++i;  // List<label>
        if (i >= t.size() || !t[i].isLabel()) throw std::runtime_error(where + ": no size");
        const label n = t[i++].labelValue;
        std::vector<label> v;
        if (i < t.size() && t[i].isPunct('{')) {
            if (i + 2 >= t.size() || !t[i + 1].isLabel() || !t[i + 2].isPunct('}'))
                throw std::runtime_error(where + ": bad uniform list");
            v.assign(static_cast<std::size_t>(n), t[i + 1].labelValue);
        } else if (i < t.size() && t[i].isPunct('(')) {
            for (++i; i < t.size() && t[i].isLabel(); ++i) v.push_back(t[i].labelValue);
            if (i >= t.size() || !t[i].isPunct(')')) throw std::runtime_error(where + ": bad list");
        } else {
            throw std::runtime_error(where + ": bad list");
        }
        if (static_cast<label>(v.size()) != n) throw std::runtime_error(where + ": wrong size");
        out[e->keyword()] = std::move(v);
    }
    return out;
}

}  // namespace vela::utilities

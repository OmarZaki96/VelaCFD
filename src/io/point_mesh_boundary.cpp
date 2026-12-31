// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// constant/polyMesh/pointMesh/boundary (OpenFOAM v2412 pointBoundaryMesh).

#include <stdexcept>
#include <string>

#include "vela/io/mesh_io.hpp"

namespace vela::io {

std::vector<label> parseLabelList(const TokenList& t, const std::string& where) {
    std::vector<label> out;
    std::size_t i = 0;
    if (i < t.size() && t[i].isWord() && t[i].text.rfind("List<", 0) == 0) ++i;
    if (i < t.size() && t[i].isCompound()) {
        const CompoundList& c = *t[i].compound;
        for (auto v : c.labels) out.push_back(static_cast<label>(v));
        return out;
    }
    long long n = -1;
    if (i < t.size() && t[i].isLabel()) n = t[i++].labelValue;
    if (i < t.size() && t[i].isPunct('{')) {
        ++i;
        if (i >= t.size() || !t[i].isLabel()) throw std::runtime_error(where + ": expected a label");
        out.assign(static_cast<std::size_t>(n), static_cast<label>(t[i].labelValue));
        return out;
    }
    if (i >= t.size() || !t[i].isPunct('(')) throw std::runtime_error(where + ": expected a list of labels");
    for (++i; i < t.size() && !t[i].isPunct(')'); ++i) {
        if (!t[i].isLabel()) throw std::runtime_error(where + ": expected a label");
        out.push_back(static_cast<label>(t[i].labelValue));
    }
    return out;
}

std::vector<std::pair<label, Vec3>> parsePointConstraints(const TokenList& t, const std::string& where) {
    std::vector<std::pair<label, Vec3>> out;
    std::size_t i = 0;
    // (a binary list reads as a 4-component compound: count, x, y, z)
    if (!t.empty() && t[0].isCompound() && t[0].compound->elementType == "pointConstraint") {
        const std::vector<double>& d = t[0].compound->data;
        for (std::size_t k = 0; k + 3 < d.size(); k += 4)
            out.push_back({static_cast<label>(d[k]), Vec3{static_cast<scalar>(d[k + 1]), static_cast<scalar>(d[k + 2]),
                                                          static_cast<scalar>(d[k + 3])}});
        return out;
    }
    if (i < t.size() && t[i].isWord() && t[i].text.rfind("List<", 0) == 0) ++i;
    long long n = -1;
    if (i < t.size() && t[i].isLabel()) n = t[i++].labelValue;
    auto one = [&](std::size_t& k) {
        auto expect = [&](char c) {
            if (k >= t.size() || !t[k].isPunct(c))
                throw std::runtime_error(where + ": expected '" + std::string(1, c) + "' in a pointConstraint");
            ++k;
        };
        expect('(');
        if (k >= t.size() || !t[k].isLabel()) throw std::runtime_error(where + ": expected a label");
        const label m = static_cast<label>(t[k++].labelValue);
        expect('(');
        double v[3];
        for (double& x : v) {
            if (k >= t.size() || !t[k].isNumber()) throw std::runtime_error(where + ": expected a number");
            x = t[k++].number();
        }
        expect(')');
        expect(')');
        return std::make_pair(m, Vec3{static_cast<scalar>(v[0]), static_cast<scalar>(v[1]), static_cast<scalar>(v[2])});
    };
    if (i < t.size() && t[i].isPunct('{')) {
        ++i;
        const auto c = one(i);
        out.assign(static_cast<std::size_t>(n), c);
        return out;
    }
    if (i >= t.size() || !t[i].isPunct('(')) throw std::runtime_error(where + ": expected a list of pointConstraints");
    ++i;
    while (i < t.size() && !t[i].isPunct(')')) out.push_back(one(i));
    return out;
}

std::vector<PointBoundaryPatch> readPointMeshBoundary(const std::string& path) {
    std::vector<PointBoundaryPatch> out;
    for (auto& [name, d] : readNamedDictListFile(path)) {
        PointBoundaryPatch p;
        p.name = name;
        p.meshPoint = d.getOrDefault<std::string>("type", "") == "meshPoint";
        if (p.meshPoint) {
            p.meshPoints = parseLabelList(d.lookupStream("meshPoints"), path + "/" + name + "/meshPoints");
            p.constraints = parsePointConstraints(d.lookupStream("constraints"), path + "/" + name + "/constraints");
            if (p.constraints.size() != p.meshPoints.size())
                throw std::runtime_error(path + ": patch " + name + ": sizes of meshPoints and constraints differ");
        }
        p.dict = std::move(d);
        out.push_back(std::move(p));
    }
    return out;
}

namespace {

void appendConstraint(std::string& s, const std::pair<label, Vec3>& c, int precision) {
    s += '(' + std::to_string(c.first) + " (";
    appendScalar(s, c.second.x, precision);
    s += ' ';
    appendScalar(s, c.second.y, precision);
    s += ' ';
    appendScalar(s, c.second.z, precision);
    s += "))";
}

}  // namespace

void writePointMeshBoundary(const std::string& path, const std::vector<PointBoundaryPatch>& patches,
                            const WriteOptions& opts) {
    WriteOptions ascii = opts;
    ascii.binary = false;
    std::string s = fileHeader("pointBoundaryMesh", "constant/polyMesh/pointMesh", "boundary", ascii);
    s += std::to_string(patches.size()) + "\n(\n";
    for (const PointBoundaryPatch& p : patches) {
        s += "    " + p.name + "\n    {\n";
        if (!p.meshPoint) {
            writeDictionary(s, p.dict, 8, ascii);
        } else {
            s += "        type            meshPoint;\n        meshPoints      List<label> ";
            const std::size_t n = p.meshPoints.size();
            if (n > 10) s += '\n';  // a long list starts on its own line
            appendLabelList(s, p.meshPoints.data(), n, ascii);
            if (n <= 10) s.pop_back();  // N(...) stays on the line
            s += ";\n        constraints     List<pointConstraint> ";
            bool uniform = n > 1;
            for (std::size_t k = 1; k < n && uniform; ++k)
                uniform = p.constraints[k].first == p.constraints[0].first &&
                          p.constraints[k].second.x == p.constraints[0].second.x &&
                          p.constraints[k].second.y == p.constraints[0].second.y &&
                          p.constraints[k].second.z == p.constraints[0].second.z;
            if (!uniform && n > 10) s += '\n';
            s += std::to_string(n);
            if (uniform) {
                s += '{';
                appendConstraint(s, p.constraints[0], ascii.precision);
                s += "};\n";
            } else if (n <= 10) {
                s += '(';
                for (std::size_t k = 0; k < n; ++k) {
                    if (k) s += ' ';
                    appendConstraint(s, p.constraints[k], ascii.precision);
                }
                s += ");\n";
            } else {
                s += "\n(\n";
                for (const auto& c : p.constraints) {
                    appendConstraint(s, c, ascii.precision);
                    s += '\n';
                }
                s += ")\n;\n";
            }
        }
        s += "    }\n";
    }
    s += ")" + fileFooter();
    writeFileContents(path, s, false);
}

}  // namespace vela::io

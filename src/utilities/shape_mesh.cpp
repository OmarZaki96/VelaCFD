// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/utilities/shape_mesh.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <stdexcept>
#include <string>

#include "vela/io/case.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace {

using Face = std::vector<label>;

const std::vector<Face>& modelFaces(CellModel m) {
    // etc/cellModels of OpenFOAM v1912.
    static const std::vector<Face> hex = {{0, 4, 7, 3}, {1, 2, 6, 5}, {0, 1, 5, 4},
                                          {3, 7, 6, 2}, {0, 3, 2, 1}, {4, 5, 6, 7}};
    static const std::vector<Face> prism = {{0, 2, 1}, {3, 4, 5}, {0, 3, 5, 2}, {1, 2, 5, 4}, {0, 1, 4, 3}};
    static const std::vector<Face> pyr = {{0, 3, 2, 1}, {0, 4, 3}, {3, 4, 2}, {1, 2, 4}, {0, 1, 4}};
    static const std::vector<Face> tet = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};
    switch (m) {
        case CellModel::hex:
            return hex;
        case CellModel::prism:
            return prism;
        case CellModel::pyr:
            return pyr;
        default:
            return tet;
    }
}

}  // namespace

// face::compare != 0: the same cyclic sequence, in either direction.
bool sameFace(const Face& a, const Face& b) {
    const std::size_t n = a.size();
    if (n != b.size() || n == 0) return false;
    std::size_t s = 0;
    while (s < n && b[s] != a[0]) ++s;
    if (s == n) return false;
    bool fwd = true, bwd = true;
    for (std::size_t i = 1; i < n && (fwd || bwd); ++i) {
        if (b[(s + i) % n] != a[i]) fwd = false;
        if (b[(s + n - i) % n] != a[i]) bwd = false;
    }
    return fwd || bwd;
}

namespace {

// face::sameVertices: the same vertices (with multiplicity), any order.
bool sameVertices(const Face& a, const Face& b) {
    if (a.size() != b.size()) return false;
    Face x = a, y = b;
    std::sort(x.begin(), x.end());
    std::sort(y.begin(), y.end());
    return x == y;
}

}  // namespace

std::vector<std::vector<label>> shapeFaces(const CellShape& c) {
    const std::vector<Face>& mf = modelFaces(c.model);
    std::vector<Face> out(mf.size());
    for (std::size_t i = 0; i < mf.size(); ++i) {
        out[i].reserve(mf[i].size());
        for (label k : mf[i]) out[i].push_back(c.v[static_cast<std::size_t>(k)]);
    }
    return out;
}

Vec3 faceAreaNormal(const Face& f, const std::vector<Vec3>& p) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const Vec3& { return p[static_cast<std::size_t>(f[i])]; };
    if (n == 3) {
        const Vec3 r = cross(P(1) - P(0), P(2) - P(0));
        return scalar(0.5) * r;
    }
    Vec3 c{};
    for (std::size_t i = 0; i < n; ++i) c = c + P(i);
    c = c / static_cast<scalar>(n);
    Vec3 nrm{};
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3& a = P(i);
        const Vec3& b = i < n - 1 ? P(i + 1) : P(0);
        const Vec3 r = cross(b - a, c - a);
        nrm = nrm + scalar(0.5) * r;
    }
    return nrm;
}

Vec3 faceCentre(const Face& f, const std::vector<Vec3>& p) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const Vec3& { return p[static_cast<std::size_t>(f[i])]; };
    if (n == 3) return (scalar(1.0) / scalar(3.0)) * (P(0) + P(1) + P(2));
    Vec3 c{};
    for (std::size_t i = 0; i < n; ++i) c = c + P(i);
    c = c / static_cast<scalar>(n);
    scalar sumA = 0;
    Vec3 sumAc{};
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3& a = P(i);
        const Vec3& b = P((i + 1) % n);
        const Vec3 ttc = a + b + c;
        const Vec3 r = cross(a - c, b - c);
        const scalar ta = std::sqrt(dot(r, r));
        sumA += ta;
        sumAc = sumAc + ta * ttc;
    }
    constexpr scalar vSmall = sizeof(scalar) == 4 ? scalar(1e-37) : scalar(1e-300);
    if (sumA > vSmall) return sumAc / (scalar(3.0) * sumA);
    return c;
}

Vec3 shapeCentre(const CellShape& c, const std::vector<Vec3>& points) {
    Vec3 est{};
    for (label v : c.v) est = est + points[static_cast<std::size_t>(v)];
    est = est / static_cast<scalar>(c.v.size());
    scalar sumV = 0;
    Vec3 sumVc{};
    for (const Face& f : shapeFaces(c)) {
        const Vec3 fc = faceCentre(f, points);
        const scalar pyrVol = dot(faceAreaNormal(f, points), fc - est) / scalar(3.0);
        const Vec3 pc = scalar(3.0 / 4.0) * fc + scalar(1.0 / 4.0) * est;
        sumVc = sumVc - pyrVol * pc;
        sumV -= pyrVol;
    }
    constexpr scalar vSmall = sizeof(scalar) == 4 ? scalar(1e-37) : scalar(1e-300);
    return sumVc / (sumV + vSmall);
}

PolyMesh shapeMesh(const std::vector<Vec3>& points, const std::vector<CellShape>& cells,
                   const std::vector<ShapePatch>& patches, const std::string& defaultName,
                   const std::string& defaultType, io::MeshExtras* extras) {
    const std::size_t nCells = cells.size();
    std::vector<std::vector<Face>> cellFaces(nCells);
    std::vector<std::vector<label>> cellFaceLabel(nCells);
    for (std::size_t c = 0; c < nCells; ++c) {
        cellFaces[c] = shapeFaces(cells[c]);
        cellFaceLabel[c].assign(cellFaces[c].size(), -1);
    }
    std::vector<std::vector<label>> pointCells(points.size());
    for (std::size_t c = 0; c < nCells; ++c)
        for (label v : cells[c].v) {
            if (v < 0 || static_cast<std::size_t>(v) >= points.size())
                throw std::runtime_error("cell " + std::to_string(c) + " uses point " + std::to_string(v) +
                                         " out of range");
            pointCells[static_cast<std::size_t>(v)].push_back(static_cast<label>(c));
        }

    std::vector<Face> faces;
    std::vector<label> owner, neighbour;
    // Internal faces.
    for (std::size_t c = 0; c < nCells; ++c) {
        const std::vector<Face>& cur = cellFaces[c];
        std::vector<label> neiCells(cur.size(), -1), faceOfNei(cur.size(), -1);
        label nNei = 0;
        for (std::size_t fi = 0; fi < cur.size(); ++fi) {
            if (cellFaceLabel[c][fi] >= 0) continue;
            bool found = false;
            for (label p : cur[fi]) {
                for (label nc : pointCells[static_cast<std::size_t>(p)]) {
                    if (nc <= static_cast<label>(c)) continue;
                    const std::vector<Face>& sf = cellFaces[static_cast<std::size_t>(nc)];
                    for (std::size_t nf = 0; nf < sf.size(); ++nf) {
                        if (sameFace(sf[nf], cur[fi])) {
                            found = true;
                            neiCells[fi] = nc;
                            faceOfNei[fi] = static_cast<label>(nf);
                            ++nNei;
                            break;
                        }
                    }
                    if (found) break;
                }
                if (found) break;
            }
        }
        for (label k = 0; k < nNei; ++k) {
            label next = -1, minNei = static_cast<label>(nCells);
            for (std::size_t i = 0; i < neiCells.size(); ++i)
                if (neiCells[i] > -1 && neiCells[i] < minNei) {
                    next = static_cast<label>(i);
                    minNei = neiCells[i];
                }
            if (next < 0) throw std::runtime_error("error in internal face insertion");
            const label fl = static_cast<label>(faces.size());
            faces.push_back(cur[static_cast<std::size_t>(next)]);
            owner.push_back(static_cast<label>(c));
            neighbour.push_back(neiCells[static_cast<std::size_t>(next)]);
            cellFaceLabel[c][static_cast<std::size_t>(next)] = fl;
            cellFaceLabel[static_cast<std::size_t>(neiCells[static_cast<std::size_t>(next)])]
                         [static_cast<std::size_t>(faceOfNei[static_cast<std::size_t>(next)])] = fl;
            neiCells[static_cast<std::size_t>(next)] = -1;
        }
    }
    // OpenFOAM's owner is the lowest cell using a face and the internal
    // faces are already in that cell's order; a face found from a higher
    // cell (c < its owner's label cannot happen) keeps that order.

    PolyMesh m;
    m.points = points;
    m.nCells = static_cast<label>(nCells);
    std::vector<io::PatchInfo> infos;
    // Boundary patches.
    for (std::size_t pi = 0; pi < patches.size(); ++pi) {
        const ShapePatch& sp = patches[pi];
        const label start = static_cast<label>(faces.size());
        for (std::size_t k = 0; k < sp.faces.size(); ++k) {
            const Face& bf = sp.faces[k];
            label cellInside = -1;
            for (label p : bf) {
                for (label nc : pointCells[static_cast<std::size_t>(p)]) {
                    for (const Face& cf : cellFaces[static_cast<std::size_t>(nc)])
                        if (sameVertices(cf, bf)) {
                            cellInside = nc;
                            break;
                        }
                    if (cellInside >= 0) break;
                }
                if (cellInside >= 0) break;
            }
            if (cellInside < 0)
                throw std::runtime_error("face " + std::to_string(k) + " in patch " + std::to_string(pi) +
                                         " does not have neighbour cell");
            const std::vector<Face>& cf = cellFaces[static_cast<std::size_t>(cellInside)];
            bool found = false;
            for (std::size_t j = 0; j < cf.size(); ++j) {
                if (!sameVertices(cf[j], bf)) continue;
                if (cellFaceLabel[static_cast<std::size_t>(cellInside)][j] >= 0)
                    throw std::runtime_error("boundary face " + std::to_string(k) + " of patch " + sp.name +
                                             " is an internal face or already in another patch");
                cellFaceLabel[static_cast<std::size_t>(cellInside)][j] = static_cast<label>(faces.size());
                faces.push_back(cf[j]);
                owner.push_back(cellInside);
                found = true;
                break;
            }
            if (!found)
                throw std::runtime_error("face " + std::to_string(k) + " of patch " + std::to_string(pi) +
                                         " does not belong to its cell");
        }
        Patch p;
        p.name = sp.name;
        p.type = sp.type;
        p.start = start;
        p.size = static_cast<label>(faces.size()) - start;
        m.patches.push_back(p);
        io::PatchInfo info;
        info.name = sp.name;
        info.type = sp.type;
        info.dict.setText("type", sp.type);
        if (!sp.physicalType.empty()) info.dict.setText("physicalType", sp.physicalType);
        // polyPatch::New puts wall and constraint patches in their type's group.
        if (sp.type == "wall" || io::isConstraintPatchType(sp.type))
            info.dict.setText("inGroups",
                              std::string(io::foundationDialect() ? "List<word> " : "") + "1(" + sp.type + ")");
        infos.push_back(std::move(info));
    }
    // Unmatched faces.
    const label defStart = static_cast<label>(faces.size());
    for (std::size_t c = 0; c < nCells; ++c)
        for (std::size_t j = 0; j < cellFaces[c].size(); ++j)
            if (cellFaceLabel[c][j] == -1) {
                cellFaceLabel[c][j] = static_cast<label>(faces.size());
                faces.push_back(cellFaces[c][j]);
                owner.push_back(static_cast<label>(c));
            }
    if (static_cast<label>(faces.size()) > defStart) {
        Patch p;
        p.name = defaultName;
        p.type = defaultType;
        p.start = defStart;
        p.size = static_cast<label>(faces.size()) - defStart;
        m.patches.push_back(p);
        io::PatchInfo info;
        info.name = defaultName;
        info.type = defaultType;
        info.dict.setText("type", defaultType);
        if (defaultType == "wall" || io::isConstraintPatchType(defaultType))
            info.dict.setText("inGroups",
                              std::string(io::foundationDialect() ? "List<word> " : "") + "1(" + defaultType + ")");
        infos.push_back(std::move(info));
    }
    m.faceOffsets.push_back(0);
    for (const Face& f : faces) {
        m.faceVertices.insert(m.faceVertices.end(), f.begin(), f.end());
        m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
    }
    m.owner = std::move(owner);
    m.neighbour = std::move(neighbour);
    if (extras) extras->patches = std::move(infos);
    return m;
}

PolyMesh repatchBoundary(const PolyMesh& mesh, const std::vector<label>& facePatch, const std::vector<Patch>& patches,
                         bool dropEmptyLast) {
    const label nFaces = mesh.nFaces(), nInt = mesh.nInternalFaces();
    if (facePatch.size() != static_cast<std::size_t>(nFaces - nInt))
        throw std::runtime_error("repatchBoundary: one patch per boundary face expected");
    PolyMesh out;
    out.nCells = mesh.nCells;
    std::vector<label> faceOrder;
    for (label f = 0; f < nInt; ++f) faceOrder.push_back(f);
    std::vector<label> starts, sizes;
    for (std::size_t p = 0; p < patches.size(); ++p) {
        starts.push_back(static_cast<label>(faceOrder.size()));
        for (label f = nInt; f < nFaces; ++f)
            if (facePatch[static_cast<std::size_t>(f - nInt)] == static_cast<label>(p)) faceOrder.push_back(f);
        sizes.push_back(static_cast<label>(faceOrder.size()) - starts.back());
    }
    if (faceOrder.size() != static_cast<std::size_t>(nFaces))
        throw std::runtime_error("repatchBoundary: a boundary face has no new patch");
    std::vector<label> pointMap(mesh.points.size(), -1);
    for (label f : faceOrder)
        for (label k = 0; k < mesh.faceSize(f); ++k) pointMap[static_cast<std::size_t>(mesh.face(f)[k])] = 0;
    for (std::size_t i = 0; i < pointMap.size(); ++i)
        if (pointMap[i] == 0) {
            pointMap[i] = static_cast<label>(out.points.size());
            out.points.push_back(mesh.points[i]);
        }
    out.faceOffsets.push_back(0);
    for (label f : faceOrder) {
        for (label k = 0; k < mesh.faceSize(f); ++k)
            out.faceVertices.push_back(pointMap[static_cast<std::size_t>(mesh.face(f)[k])]);
        out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
        out.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
    }
    out.neighbour = mesh.neighbour;
    for (std::size_t p = 0; p < patches.size(); ++p) {
        if (dropEmptyLast && p + 1 == patches.size() && sizes[p] == 0) break;
        Patch np = patches[p];
        np.start = starts[p];
        np.size = sizes[p];
        out.patches.push_back(np);
    }
    return out;
}

void removeMeshFiles(const std::string& polyMeshDir) {
    namespace fs = std::filesystem;
    std::error_code ec;
    for (const char* f : {"points", "faces", "owner", "neighbour", "cells", "boundary", "pointZones", "faceZones",
                          "cellZones", "meshModifiers", "parallelData"})
        for (const std::string& suffix : {std::string(), std::string(".gz")})
            fs::remove(fs::path(polyMeshDir) / (std::string(f) + suffix), ec);
    fs::remove_all(fs::path(polyMeshDir) / "sets", ec);
    fs::create_directories(polyMeshDir, ec);
}

void writeMeshSet(const std::string& setsDir, const char* cls, const std::string& name, std::vector<label> labels,
                  io::WriteOptions o, const std::string& location) {
    namespace fs = std::filesystem;
    o.binary = false;
    std::sort(labels.begin(), labels.end());
    labels.erase(std::unique(labels.begin(), labels.end()), labels.end());
    std::error_code ec;
    fs::create_directories(setsDir, ec);
    std::string s = io::fileHeader(cls, location + "/sets", name, o);
    io::appendLabelList(s, labels.data(), labels.size(), o);
    s += io::fileFooter();
    io::writeFileContents((fs::path(setsDir) / name).string(), s, false);
}

}  // namespace vela::utilities

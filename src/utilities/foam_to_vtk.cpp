// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamToVTK`: OpenFOAM v1912's foamToVTK (VTK XML output), matched
// black-box:
//  - every time directory (or the selected ones) goes to
//    VTK/<case>_<index>/internal.vtu, boundary/<patch>.vtp (empty and
//    processor patches left out), boundary.vtm, plus VTK/<case>_<index>.vtm
//    and VTK/<case>.vtm.series; <index> is the time index from
//    <time>/uniform/time, else the time's position in the case's times.
//  - the volume fields of the time (scalars, then vectors, then symmetric
//    tensors, then tensors; each sorted by name) as Float32 cell data and,
//    unless -no-point-data, as point data: inverse-distance averages of the
//    cells around each point (boundary values on patch points) for the
//    internal mesh, of the faces around each point on a patch.
//  - cells: hexahedra, prisms, pyramids and tetrahedra as VTK shapes (the
//    vtkWrite function object's vertex order); every other cell as a
//    VTK_POLYHEDRON: its points sorted, its faces owner faces first, then
//    neighbour faces reversed.
//  - binary (one base64 block per array) unless -ascii.
#include "vela/utilities/foam_to_vtk.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/utilities/per_processor.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <unordered_map>
#include <memory>
#include <cstring>
#include <cmath>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>

#include "../functionObjects/cell_shapes.hpp"
#include "../functionObjects/point_interpolation.hpp"
#include "../functionObjects/vtk_xml.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;
using namespace functionObjects::vtkxml;
using VArray = functionObjects::vtkxml::Array;

namespace {

constexpr std::uint8_t vtkTetra = 10, vtkHexahedron = 12, vtkWedge = 13, vtkPyramid = 14, vtkPolyhedron = 42;

std::string fileClass(const fs::path& path) {
    std::string text;
    try {
        text = io::readFileContents(path.string());
    } catch (const std::exception&) {
        return "";
    }
    static const std::regex re(R"(FoamFile\s*\{[^}]*\bclass\s+([A-Za-z0-9_:<>]+)\s*;)");
    std::smatch m;
    const std::string head = text.substr(0, std::min<std::size_t>(text.size(), 4096));
    return std::regex_search(head, m, re) ? m[1].str() : "";
}

// Matches OpenFOAM wordRes: plain names or quoted regular expressions.
bool matches(const std::vector<std::string>& sel, const std::string& name) {
    for (const std::string& s : sel) {
        if (s == name) return true;
        if (s.find_first_of(".*+?|()[]^$\\") != std::string::npos) {
            try {
                if (std::regex_match(name, std::regex(s))) return true;
            } catch (const std::regex_error&) {
            }
        }
    }
    return false;
}

// "(a b "c.*")" or a single word.
std::vector<std::string> wordList(const std::string& text) {
    std::vector<std::string> out;
    std::string cur;
    for (char c : text) {
        if (c == '(' || c == ')' || c == '"' || c == '\'' || std::isspace(static_cast<unsigned char>(c))) {
            if (!cur.empty()) out.push_back(cur);
            cur.clear();
        } else {
            cur += c;
        }
    }
    if (!cur.empty()) out.push_back(cur);
    return out;
}

struct Field {
    std::string name;
    int nc = 1;                    // 1, 3, 6 or 9
    std::vector<double> cells;     // nCells * nc, OpenFOAM component order
    std::vector<double> boundary;  // nBoundaryFaces * nc
};

// VTK component order: symmetric tensors as XX YY ZZ XY YZ XZ.
double component(const std::vector<double>& v, std::size_t i, int nc, int k) {
    static const int symm[6] = {0, 3, 5, 1, 4, 2};
    return v[i * nc + (nc == 6 ? symm[k] : k)];
}

void appendTuple(std::vector<float>& out, const std::vector<double>& v, std::size_t i, int nc) {
    for (int k = 0; k < nc; ++k) out.push_back(static_cast<float>(component(v, i, nc, k)));
}

template <class T>
void writeDataArray(std::ostream& os, const char* type, const std::string& name, int nc, const std::vector<T>& values,
                    bool ascii, int P) {
    openArray(os, type, name, nc, ascii);
    writeData(os, values, ascii, P);
    os << "        </DataArray>\n";
}

// R x for vectors, R x R^T for tensors (OpenFOAM component order).
std::array<double, 9> rotate(const Tensor& R, const std::array<double, 9>& x, int nc) {
    if (nc == 1) return x;
    std::array<double, 9> out{};
    if (nc == 3) {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) out[i] += R[3 * i + j] * x[j];
        return out;
    }
    double t[9];
    if (nc == 6) {
        const int full[9] = {0, 1, 2, 1, 3, 4, 2, 4, 5};
        for (int k = 0; k < 9; ++k) t[k] = x[full[k]];
    } else {
        for (int k = 0; k < 9; ++k) t[k] = x[k];
    }
    double r[9] = {};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k)
                for (int l = 0; l < 3; ++l) r[3 * i + j] += R[3 * i + k] * t[3 * k + l] * R[3 * j + l];
    if (nc == 6) {
        const int sym[6] = {0, 1, 2, 4, 5, 8};
        for (int k = 0; k < 6; ++k) out[k] = r[sym[k]];
    } else {
        for (int k = 0; k < 9; ++k) out[k] = r[k];
    }
    return out;
}

// Point values as volPointInterpolation (vela's CellPointInterpolation),
// with the points of cyclic patches joined to their images on the other
// side: a point's value adds the sources (cells, or boundary faces of
// non-coupled patches) of every image, rotated onto its side, normalised
// by the weights of all of them.
class CyclicPointValues {
public:
    CyclicPointValues(const PolyMesh& mesh, const MeshGeometry& geo, const Couplings& cpl) {
        const label nPoints = mesh.nPoints(), nInt = mesh.nInternalFaces(), nFaces = mesh.nFaces();
        auto sz = [](label i) { return static_cast<std::size_t>(i); };
        std::vector<char> patchPoint(sz(nPoints), 0), patchFace(sz(nFaces - nInt), 0);
        for (const Patch& p : mesh.patches) {
            if (p.type == "empty" || functionObjects::isCoupledPatchType(p.type)) continue;
            for (label f = p.start; f < p.start + p.size; ++f) {
                patchFace[sz(f - nInt)] = 1;
                for (label i = 0; i < mesh.faceSize(f); ++i) patchPoint[sz(mesh.face(f)[i])] = 1;
            }
        }
        // Images: point pairs of matched cyclic faces, with the rotation
        // taking the image's values onto the point's side.
        images_.assign(sz(nPoints), {});
        for (label g = 0; g < cpl.nGhosts; ++g) {
            const label f = cpl.ghostFace[sz(g)];
            if (mesh.patches[sz(mesh.whichPatch(f))].type != "cyclic") continue;
            const label fn = cpl.donorFaces[sz(cpl.donorOffsets[sz(g)])];
            const label tr = cpl.ghostTransform[sz(g)];
            const Tensor R = tr >= 0 ? cpl.transforms[sz(tr)] : Tensor(1, 0, 0, 0, 1, 0, 0, 0, 1);
            const Vec3 cf = geo.faceCentres[sz(f)], cn = geo.faceCentres[sz(fn)];
            for (label i = 0; i < mesh.faceSize(f); ++i) {
                const label a = mesh.face(f)[i];
                label best = -1;
                double bd = 1e300;
                for (label j = 0; j < mesh.faceSize(fn); ++j) {
                    const label b = mesh.face(fn)[j];
                    const Vec3 y = mesh.points[sz(b)] - cn;
                    const Vec3 ry{R.xx * y.x + R.xy * y.y + R.xz * y.z, R.yx * y.x + R.yy * y.y + R.yz * y.z,
                                  R.zx * y.x + R.zy * y.y + R.zz * y.z};
                    const double d = magSqr(ry + cf - mesh.points[sz(a)]);
                    if (d < bd) {
                        bd = d;
                        best = b;
                    }
                }
                auto& im = images_[sz(a)];
                if (std::none_of(im.begin(), im.end(), [&](const Image& e) { return e.point == best; }))
                    im.push_back({best, R});
            }
        }
        // Every point of a class (images of images: edges where cyclic
        // pairs meet), with the rotation composed along the way.
        std::vector<std::vector<Image>> direct = images_;
        for (label p = 0; p < nPoints; ++p) {
            if (direct[sz(p)].empty()) continue;
            std::vector<Image> found;
            std::vector<Image> queue{{p, Tensor(1, 0, 0, 0, 1, 0, 0, 0, 1)}};
            for (std::size_t h = 0; h < queue.size(); ++h) {
                for (const Image& e : direct[sz(queue[h].point)]) {
                    if (e.point == p) continue;
                    if (std::any_of(queue.begin(), queue.end(), [&](const Image& q) { return q.point == e.point; }))
                        continue;
                    Tensor R{};
                    const Tensor& A = queue[h].R;
                    for (int i = 0; i < 3; ++i)
                        for (int j = 0; j < 3; ++j)
                            for (int k = 0; k < 3; ++k) R[3 * i + j] += A[3 * i + k] * e.R[3 * k + j];
                    queue.push_back({e.point, R});
                    found.push_back({e.point, R});
                }
            }
            images_[sz(p)] = std::move(found);
        }
        // A point is a patch point if any image is.
        std::vector<char> pp = patchPoint;
        for (label p = 0; p < nPoints; ++p)
            for (const Image& e : images_[sz(p)])
                if (patchPoint[sz(e.point)]) pp[sz(p)] = 1;
        src_.assign(sz(nPoints), {});
        for (label f = 0; f < nFaces; ++f) {
            for (label i = 0; i < mesh.faceSize(f); ++i) {
                const label v = mesh.face(f)[i];
                auto& s = src_[sz(v)];
                if (pp[sz(v)]) {
                    if (f >= nInt && patchFace[sz(f - nInt)]) s.push_back(-(f - nInt) - 1);
                } else {
                    s.push_back(mesh.owner[sz(f)]);
                    if (f < nInt) s.push_back(mesh.neighbour[sz(f)]);
                }
            }
        }
        raw_.assign(sz(nPoints), {});
        sum_.assign(sz(nPoints), 0.0);
        for (label p = 0; p < nPoints; ++p) {
            auto& s = src_[sz(p)];
            std::sort(s.begin(), s.end());
            s.erase(std::unique(s.begin(), s.end()), s.end());
            const Vec3 x = mesh.points[sz(p)];
            for (label k : s) {
                const Vec3 c = k >= 0 ? geo.cellCentres[sz(k)] : geo.faceCentres[sz(nInt - k - 1)];
                raw_[sz(p)].push_back(1.0 / std::sqrt(static_cast<double>(magSqr(x - c))));
                sum_[sz(p)] += raw_[sz(p)].back();
            }
        }
    }

    // values: one nc-tuple per point.
    std::vector<double> values(const std::vector<double>& cells, const std::vector<double>& boundary, int nc) const {
        const std::size_t nPoints = src_.size();
        std::vector<double> out(nPoints * static_cast<std::size_t>(nc), 0.0);
        for (std::size_t p = 0; p < nPoints; ++p) {
            double total = sum_[p];
            for (const Image& e : images_[p]) total += sum_[static_cast<std::size_t>(e.point)];
            auto add = [&](std::size_t q, const Tensor* R) {
                std::array<double, 9> acc{};
                for (std::size_t i = 0; i < src_[q].size(); ++i) {
                    const label k = src_[q][i];
                    const double w = raw_[q][i] / total;
                    const double* v = k >= 0 ? &cells[static_cast<std::size_t>(k) * nc]
                                             : &boundary[static_cast<std::size_t>(-k - 1) * nc];
                    for (int c = 0; c < nc; ++c) acc[c] += w * v[c];
                }
                if (R) acc = rotate(*R, acc, nc);
                for (int c = 0; c < nc; ++c) out[p * nc + c] += acc[c];
            };
            add(p, nullptr);
            for (const Image& e : images_[p]) add(static_cast<std::size_t>(e.point), &e.R);
        }
        return out;
    }

private:
    struct Image {
        label point;
        Tensor R;
    };
    std::vector<std::vector<Image>> images_;
    std::vector<std::vector<label>> src_;
    std::vector<std::vector<double>> raw_;
    std::vector<double> sum_;
};

// A volume field and its patch face values as foamToVTK writes them: the
// stated value, zero for noSlip, the owner cell's value otherwise, and on
// cyclic faces the interpolate of the cells on both sides.
Field loadVolField(const fs::path& file, const std::string& name, int nc, const PolyMesh& mesh,
                   const io::MeshExtras& extras, const std::vector<label>& sizes, const Couplings& cyclics) {
    const label nCells = mesh.nCells, nInt = mesh.nInternalFaces();
    const io::FieldData fd =
        io::readField(file.string(), &extras.patches, &sizes, mesh.nCells);
    Field f{name, nc, fd.internalValues(static_cast<std::size_t>(nCells)), {}};
    f.boundary.assign(static_cast<std::size_t>(mesh.nBoundaryFaces()) * nc, 0.0);
    for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
        const Patch& p = mesh.patches[q];
        const io::PatchFieldData& pd = fd.patches[q];
        const auto n = static_cast<std::size_t>(p.size);
        std::vector<double> v;
        if (pd.hasValue && pd.type != "empty") v = fd.patchValues(q, n);
        const bool cyclic = p.type == "cyclic";
        for (label i = 0; i < p.size; ++i) {
            const label face = p.start + i;
            for (int k = 0; k < nc; ++k) {
                double x;
                if (!v.empty() && !cyclic)
                    x = v[i * nc + k];
                else if (pd.type == "noSlip")
                    x = 0;
                else
                    x = f.cells[static_cast<std::size_t>(mesh.owner[face]) * nc + k];
                f.boundary[static_cast<std::size_t>(face - nInt) * nc + k] = x;
            }
        }
    }
    // Cyclic faces: the interpolate of the cells on both sides
    // (neighbour values rotated onto this side).
    for (label g = 0; g < cyclics.nGhosts; ++g) {
        const label face = cyclics.ghostFace[static_cast<std::size_t>(g)];
        const label pi = mesh.whichPatch(face);
        if (mesh.patches[static_cast<std::size_t>(pi)].type != "cyclic") continue;
        const std::size_t d0 = static_cast<std::size_t>(cyclics.donorOffsets[g]);
        const label nbr = cyclics.donorCells[d0];
        const double w = cyclics.weight[static_cast<std::size_t>(g)];
        const label tr = cyclics.ghostTransform[static_cast<std::size_t>(g)];
        std::array<double, 9> a{}, b{};
        for (int k = 0; k < nc; ++k) {
            a[k] = f.cells[static_cast<std::size_t>(mesh.owner[face]) * nc + k];
            b[k] = f.cells[static_cast<std::size_t>(nbr) * nc + k];
        }
        if (tr >= 0) b = rotate(cyclics.transforms[static_cast<std::size_t>(tr)], b, nc);
        for (int k = 0; k < nc; ++k)
            f.boundary[static_cast<std::size_t>(face - nInt) * nc + k] = w * a[k] + (1 - w) * b[k];
    }
    return f;
}

struct Options {
    std::string caseDir = ".";
    bool ascii = false, internal = true, boundary = true, pointData = true, overwrite = false;
    bool latest = false, noZero = false, legacy = false;
    std::vector<std::string> fields, patches, excludePatches, times;
    std::string name = "VTK";
};

// vtk::vtuCells of the whole mesh (no decomposition): cell types,
// connectivity, offsets and, with polyhedra, their faces.
void buildVtuCells(const PolyMesh& mesh, std::vector<std::int32_t>& conn, std::vector<std::int32_t>& offsets,
                   std::vector<std::uint8_t>& types, std::vector<std::int32_t>& polyFaces,
                   std::vector<std::int32_t>& faceOffsets) {
    const label nCells = mesh.nCells, nInt = mesh.nInternalFaces();
    const std::vector<std::vector<label>> cellFaces = functionObjects::shapes::cellFaces(mesh);
    std::vector<std::vector<label>> ownFaces(static_cast<std::size_t>(nCells)),
        nbrFaces(static_cast<std::size_t>(nCells));
    for (label f = 0; f < mesh.nFaces(); ++f) {
        ownFaces[mesh.owner[f]].push_back(f);
        if (f < nInt) nbrFaces[mesh.neighbour[f]].push_back(f);
    }
    bool anyPoly = false;
    std::vector<label> pts;
    for (label c = 0; c < nCells; ++c) {
        const std::vector<label>& cf = cellFaces[static_cast<std::size_t>(c)];
        std::uint8_t type = vtkPolyhedron;
        switch (functionObjects::shapes::shape(mesh, c, cf, pts)) {
            case functionObjects::shapes::Kind::hex:
                type = vtkHexahedron;
                break;
            case functionObjects::shapes::Kind::prism:
                type = vtkWedge;
                break;
            case functionObjects::shapes::Kind::pyramid:
                type = vtkPyramid;
                break;
            case functionObjects::shapes::Kind::tet:
                type = vtkTetra;
                break;
            case functionObjects::shapes::Kind::poly:
                break;
        }
        if (type != vtkPolyhedron && std::find(pts.begin(), pts.end(), label(-1)) != pts.end()) type = vtkPolyhedron;
        if (type == vtkPolyhedron) {
            anyPoly = true;
            std::set<label> sorted;
            for (label f : cf)
                for (label k = 0; k < mesh.faceSize(f); ++k) sorted.insert(mesh.face(f)[k]);
            for (label p : sorted) conn.push_back(static_cast<std::int32_t>(p));
            const auto& own = ownFaces[static_cast<std::size_t>(c)];
            const auto& nbr = nbrFaces[static_cast<std::size_t>(c)];
            polyFaces.push_back(static_cast<std::int32_t>(own.size() + nbr.size()));
            for (label f : own) {
                polyFaces.push_back(static_cast<std::int32_t>(mesh.faceSize(f)));
                for (label k = 0; k < mesh.faceSize(f); ++k)
                    polyFaces.push_back(static_cast<std::int32_t>(mesh.face(f)[k]));
            }
            for (label f : nbr) {
                polyFaces.push_back(static_cast<std::int32_t>(mesh.faceSize(f)));
                for (label k = mesh.faceSize(f) - 1; k >= 0; --k)
                    polyFaces.push_back(static_cast<std::int32_t>(mesh.face(f)[k]));
            }
            faceOffsets.push_back(static_cast<std::int32_t>(polyFaces.size()));
        } else {
            for (label p : pts) conn.push_back(static_cast<std::int32_t>(p));
            faceOffsets.push_back(-1);
        }
        offsets.push_back(static_cast<std::int32_t>(conn.size()));
        types.push_back(type);
    }
    if (!anyPoly) faceOffsets.clear();
}

// ---------------------------------------------------------------------------
// OpenFOAM 13 foamToVTK: legacy VTK files (VTK/<case>_<index>.vtk, one file
// per patch and face zone), written in VelaCFD's own code to the layout
// OpenFOAM 13 writes.

// OpenFOAM 13 writes values as 4-byte words, big-endian in binary files. In
// ascii each value is followed by a space, or by a new line after values
// 10, 20, 30, ... (counted from 0), and the list ends with a new line.
class LegacyWriter {
public:
    // perLine 0: OpenFOAM 13's ascii layout; else v2412's (perLine values a
    // line, no trailing space).
    LegacyWriter(const fs::path& file, bool binary, int perLine = 0)
        : os_(file, std::ios::binary), binary_(binary), perLine_(perLine) {
        if (!os_) throw std::runtime_error("cannot write " + file.string());
    }
    std::ostream& os() { return os_; }
    void header(const std::string& title, const char* dataset) {
        os_ << "# vtk DataFile Version 2.0\n"
            << title << "\n"
            << (binary_ ? "BINARY" : "ASCII") << "\nDATASET " << dataset << "\n";
    }
    template <class T>
    void values(const std::vector<T>& v) {
        static_assert(sizeof(T) == 4, "4-byte words");
        if (binary_) {
            std::vector<char> bytes(v.size() * 4);
            for (std::size_t i = 0; i < v.size(); ++i) {
                unsigned char b[4];
                std::memcpy(b, &v[i], 4);
                for (int k = 0; k < 4; ++k) bytes[i * 4 + k] = static_cast<char>(b[3 - k]);
            }
            os_.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
        } else if (perLine_ > 0) {
            for (std::size_t i = 0; i < v.size(); ++i)
                os_ << v[i] << ((i + 1) % static_cast<std::size_t>(perLine_) == 0 || i + 1 == v.size() ? "\n" : " ");
            return;
        } else {
            for (std::size_t i = 0; i < v.size(); ++i) os_ << v[i] << ((i > 0 && i % 10 == 0) ? '\n' : ' ');
        }
        os_ << "\n";
    }

private:
    std::ofstream os_;
    bool binary_;
    int perLine_ = 0;
};

// Values are written as floats, clipped to +-1e37; minus zero is written as
// zero.
float legacyFloat(double x) {
    const double m = std::min(std::fabs(x), 1e37);
    return static_cast<float>(x >= 0 || std::isnan(x) ? m : -m);
}

// Appends tuple i of v (nc components, OpenFOAM order) in VTK order.
void appendLegacy(std::vector<float>& out, const std::vector<double>& v, std::size_t i, int nc) {
    for (int k = 0; k < nc; ++k) out.push_back(legacyFloat(component(v, i, nc, k)));
}

// Cells as OpenFOAM 13's foamToVTK sends them to VTK. With polyhedra "none"
// every cell that is not a hexahedron, prism, pyramid or tetrahedron is
// split into pyramids (quadrilateral faces) and tetrahedra (other faces,
// triangulated) about a point added at the cell centre; the first piece
// keeps the cell's index, the others follow the original cells. "polyhedra"
// writes those cells as VTK polyhedra instead, "all" every cell.
struct LegacyTopo {
    std::vector<std::vector<std::int32_t>> verts;  // per VTK cell
    std::vector<std::int32_t> types;
    std::vector<label> addPointCells;  // cell of each added point
    std::vector<label> superCells;     // original cell of each added VTK cell
    bool approximateSplit = false;     // a face of more than four points was split
};

LegacyTopo buildLegacyTopo(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres, int polyhedra) {
    (void)cellCentres;
    LegacyTopo t;
    const label nCells = mesh.nCells;
    const std::vector<std::vector<label>> cellFaces = functionObjects::shapes::cellFaces(mesh);
    t.verts.resize(static_cast<std::size_t>(nCells));
    t.types.resize(static_cast<std::size_t>(nCells));
    std::vector<label> pts;
    for (label c = 0; c < nCells; ++c) {
        const std::vector<label>& cf = cellFaces[static_cast<std::size_t>(c)];
        std::int32_t type = vtkPolyhedron;
        if (polyhedra != 2) {
            switch (functionObjects::shapes::shape(mesh, c, cf, pts)) {
                case functionObjects::shapes::Kind::hex:
                    type = vtkHexahedron;
                    break;
                case functionObjects::shapes::Kind::prism:
                    type = vtkWedge;
                    break;
                case functionObjects::shapes::Kind::pyramid:
                    type = vtkPyramid;
                    break;
                case functionObjects::shapes::Kind::tet:
                    type = vtkTetra;
                    break;
                case functionObjects::shapes::Kind::poly:
                    break;
            }
            if (type != vtkPolyhedron && std::find(pts.begin(), pts.end(), label(-1)) != pts.end())
                type = vtkPolyhedron;
        }
        if (type != vtkPolyhedron) {
            t.types[static_cast<std::size_t>(c)] = type;
            for (label p : pts) t.verts[static_cast<std::size_t>(c)].push_back(static_cast<std::int32_t>(p));
            continue;
        }
        if (polyhedra == 0) {
            const auto apex = static_cast<std::int32_t>(mesh.points.size() + t.addPointCells.size());
            t.addPointCells.push_back(c);
            bool first = true;
            auto piece = [&](std::vector<std::int32_t> v, std::int32_t vtkType) {
                std::size_t slot;
                if (first) {
                    slot = static_cast<std::size_t>(c);
                    first = false;
                } else {
                    slot = t.verts.size();
                    t.verts.emplace_back();
                    t.types.push_back(0);
                    t.superCells.push_back(c);
                }
                v.push_back(apex);
                t.verts[slot] = std::move(v);
                t.types[slot] = vtkType;
            };
            for (label f : cf) {
                const label* fp = mesh.face(f);
                const label n = mesh.faceSize(f);
                const bool own = mesh.owner[static_cast<std::size_t>(f)] == c;
                if (n == 4) {
                    std::vector<std::int32_t> q(fp, fp + 4);
                    if (own) std::reverse(q.begin(), q.end());
                    piece(std::move(q), vtkPyramid);
                    continue;
                }
                if (n > 4) t.approximateSplit = true;
                for (label k = 0; k + 2 < n; ++k) {
                    std::vector<std::int32_t> tri{static_cast<std::int32_t>(fp[0]), static_cast<std::int32_t>(fp[k + 1]),
                                                  static_cast<std::int32_t>(fp[k + 2])};
                    if (own) std::reverse(tri.begin(), tri.end());
                    piece(std::move(tri), vtkTetra);
                }
            }
            continue;
        }
        std::vector<std::int32_t>& v = t.verts[static_cast<std::size_t>(c)];
        t.types[static_cast<std::size_t>(c)] = vtkPolyhedron;
        v.push_back(static_cast<std::int32_t>(cf.size()));
        for (label f : cf) {
            const label* fp = mesh.face(f);
            const label n = mesh.faceSize(f);
            v.push_back(static_cast<std::int32_t>(n));
            if (mesh.owner[static_cast<std::size_t>(f)] == c)
                for (label k = 0; k < n; ++k) v.push_back(static_cast<std::int32_t>(fp[k]));
            else
                for (label k = n - 1; k >= 0; --k) v.push_back(static_cast<std::int32_t>(fp[k]));
        }
    }
    return t;
}

// The points of a set of mesh faces in order of first appearance and the
// faces in those local labels (OpenFOAM's PrimitivePatch).
struct LocalFaces {
    std::vector<label> meshPoints;
    std::vector<std::vector<std::int32_t>> faces;
};

LocalFaces localFaces(const PolyMesh& mesh, const std::vector<label>& faceList) {
    LocalFaces lf;
    std::unordered_map<label, std::int32_t> local;
    for (label f : faceList) {
        std::vector<std::int32_t> lfc;
        for (label k = 0; k < mesh.faceSize(f); ++k) {
            const label g = mesh.face(f)[k];
            auto [it, added] = local.emplace(g, static_cast<std::int32_t>(lf.meshPoints.size()));
            if (added) lf.meshPoints.push_back(g);
            lfc.push_back(it->second);
        }
        lf.faces.push_back(std::move(lfc));
    }
    return lf;
}

// Face to point values on a patch: weights 1/|x_point - Cf|.
std::vector<double> faceToPoint(const PolyMesh& mesh, const MeshGeometry& geo, const std::vector<label>& faceList,
                                const LocalFaces& lf, const std::vector<double>& faceValues, int nc) {
    std::vector<double> w(lf.meshPoints.size(), 0.0), s(lf.meshPoints.size() * nc, 0.0);
    for (std::size_t k = 0; k < faceList.size(); ++k) {
        const Vec3& cf = geo.faceCentres[static_cast<std::size_t>(faceList[k])];
        for (std::int32_t lp : lf.faces[k]) {
            const double wi = 1.0 / static_cast<double>(mag(mesh.points[static_cast<std::size_t>(lf.meshPoints[lp])] - cf));
            w[lp] += wi;
            for (int c = 0; c < nc; ++c) s[lp * nc + c] += wi * faceValues[k * nc + c];
        }
    }
    for (std::size_t i = 0; i < w.size(); ++i)
        for (int c = 0; c < nc; ++c) s[i * nc + c] /= w[i];
    return s;
}

void writePolys(LegacyWriter& w, const PolyMesh& mesh, const std::vector<LocalFaces>& parts) {
    std::size_t nPts = 0, nFaces = 0, nData = 0;
    for (const LocalFaces& lf : parts) {
        nPts += lf.meshPoints.size();
        nFaces += lf.faces.size();
        for (const auto& f : lf.faces) nData += f.size() + 1;
    }
    w.os() << "POINTS " << nPts << " float\n";
    std::vector<float> xyz;
    xyz.reserve(3 * nPts);
    for (const LocalFaces& lf : parts)
        for (label g : lf.meshPoints) {
            const Vec3& x = mesh.points[static_cast<std::size_t>(g)];
            for (double v : {double(x.x), double(x.y), double(x.z)}) xyz.push_back(legacyFloat(v));
        }
    w.values(xyz);
    w.os() << "POLYGONS " << nFaces << ' ' << nData << "\n";
    std::vector<std::int32_t> conn;
    conn.reserve(nData);
    std::int32_t offset = 0;
    for (const LocalFaces& lf : parts) {
        for (const auto& f : lf.faces) {
            conn.push_back(static_cast<std::int32_t>(f.size()));
            for (std::int32_t p : f) conn.push_back(p + offset);
        }
        offset += static_cast<std::int32_t>(lf.meshPoints.size());
    }
    w.values(conn);
}

// OpenFOAM's list output: n(a b) for at most one entry, else one entry a line.
std::string foamWordList(const std::vector<std::string>& v) {
    if (v.size() <= 1) return std::to_string(v.size()) + "(" + (v.empty() ? "" : v[0]) + ")";
    std::string s = "\n" + std::to_string(v.size()) + "\n(\n";
    for (const std::string& x : v) s += x + "\n";
    return s + ")\n";
}

struct LegacyField {
    std::string name;
    int nc = 1;
    std::vector<double> cells;     // vol and vol internal fields
    std::vector<double> boundary;  // vol fields (patch faces)
    std::vector<double> points;    // point fields; vol fields: interpolated
};

// OpenFOAM 13's decomposed foamToVTK: each processor converts its own
// directory (processor patches left out), the "Original cells" lines come
// from every processor, prefixed by its number, and the files are linked
// into the case's VTK directory as processor<N>_<file>.
// Point values: OpenFOAM's decomposed volPointInterpolation joins the
// processors at their shared points, which gives the undecomposed case's
// values; a first (silent) pass keeps every processor's fields, the second
// takes the point values from the undecomposed mesh (decomposePar's
// addressing).
struct Par13Field {
    int nc = 1;
    label nInternalFaces = 0;
    std::vector<double> cells, boundary;
};
struct Par13Merged {
    PolyMesh mesh;
    std::unique_ptr<functionObjects::CellPointInterpolation> cellPoint;
    std::unique_ptr<CyclicPointValues> cyclicPoints;
    std::vector<std::vector<label>> cellAddr, faceAddr, pointAddr;
    std::map<std::string, std::vector<double>> cache;
};
struct Par13 {
    int proc = -1, nProcs = 0;
    bool collect = false;
    fs::path root;
    std::string region;
    std::string originalCells;
    std::map<std::string, Par13Field> store;  // "<proc>|<time>|<field>"
    std::shared_ptr<Par13Merged> merged;
    bool mergedFailed = false;
    std::set<std::string> vtkExisted;  // VTK directories there before the first pass
};
Par13& par13() {
    static Par13 p;
    return p;
}

// The undecomposed case's point values of `field` at `time`, or null when
// the undecomposed mesh or decomposePar's addressing are not there.
const std::vector<double>* par13PointValues(const std::string& time, const std::string& field, int nc) {
    Par13& P = par13();
    if (P.mergedFailed) return nullptr;
    if (!P.merged) {
        try {
            auto m = std::make_shared<Par13Merged>();
            m->mesh = io::readPolyMesh(io::polyMeshDir(P.root.string(), P.region));
            for (int q = 0; q < P.nProcs; ++q) {
                const fs::path pm = fs::path(io::polyMeshDir((P.root / ("processor" + std::to_string(q))).string(),
                                                             P.region));
                m->cellAddr.push_back(io::readSetLabels((pm / "cellProcAddressing").string()));
                m->faceAddr.push_back(io::readSetLabels((pm / "faceProcAddressing").string()));
                m->pointAddr.push_back(io::readSetLabels((pm / "pointProcAddressing").string()));
            }
            bool cyclic = false;
            for (const Patch& p : m->mesh.patches) cyclic = cyclic || p.type == "cyclic";
            if (cyclic) {
                const MeshGeometry geo = computeGeometry(m->mesh);
                m->cyclicPoints = std::make_unique<CyclicPointValues>(m->mesh, geo, buildCouplings(m->mesh, geo));
            } else {
                m->cellPoint = std::make_unique<functionObjects::CellPointInterpolation>(m->mesh);
            }
            P.merged = m;
        } catch (const std::exception& e) {
            P.mergedFailed = true;
            io::notices().approximated((P.root / "constant").string(), "-parallel",
                                       std::string("the point values at the processors' shared points are each "
                                                   "processor's own (the undecomposed mesh or decomposePar's "
                                                   "addressing could not be read: ") +
                                           e.what() + ")");
            return nullptr;
        }
    }
    Par13Merged& m = *P.merged;
    const std::string key = time + "|" + field;
    auto hit = m.cache.find(key);
    if (hit != m.cache.end()) return &hit->second;
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const label nCells = m.mesh.nCells, nInt = m.mesh.nInternalFaces(), nB = m.mesh.nBoundaryFaces();
    std::vector<double> cells(sz(nCells) * nc, 0.0), boundary(sz(nB) * nc, 0.0);
    for (int q = 0; q < P.nProcs; ++q) {
        auto it = P.store.find(std::to_string(q) + "|" + key);
        if (it == P.store.end() || it->second.nc != nc) return nullptr;
        const Par13Field& f = it->second;
        const auto& ca = m.cellAddr[sz(q)];
        const auto& fa = m.faceAddr[sz(q)];
        if (ca.size() * nc != f.cells.size()) return nullptr;
        for (std::size_t i = 0; i < ca.size(); ++i)
            for (int k = 0; k < nc; ++k) cells[sz(ca[i]) * nc + k] = f.cells[i * nc + k];
        const std::size_t nbq = f.boundary.size() / nc;
        for (std::size_t b = 0; b < nbq; ++b) {
            const std::size_t fq = sz(f.nInternalFaces) + b;
            if (fq >= fa.size()) return nullptr;
            const label F = std::abs(fa[fq]) - 1;
            if (F < nInt || F >= nInt + nB) continue;  // (processor faces)
            for (int k = 0; k < nc; ++k) boundary[sz(F - nInt) * nc + k] = f.boundary[b * nc + k];
        }
    }
    std::vector<double> points;
    if (m.cyclicPoints) {
        points = m.cyclicPoints->values(cells, boundary, nc);
    } else {
        const std::size_t nPoints = m.mesh.points.size();
        points.assign(nPoints * nc, 0.0);
        for (int k = 0; k < nc; ++k) {
            std::vector<scalar> c(sz(nCells)), b(sz(nB));
            for (std::size_t i = 0; i < c.size(); ++i) c[i] = cells[i * nc + k];
            for (std::size_t i = 0; i < b.size(); ++i) b[i] = boundary[i * nc + k];
            const std::vector<scalar> pv = m.cellPoint->pointValues(c, b);
            for (std::size_t i = 0; i < nPoints; ++i) points[i * nc + k] = pv[i];
        }
    }
    return &(m.cache[key] = std::move(points));
}
const char* const kOriginalCellsMark = "\x01originalCells\n";

int runFoamToVTK13(const std::vector<std::string>& argv);

int runFoamToVTK13Parallel(const std::vector<std::string>& argv, bool links) {
    std::string caseDir = ".";
    std::vector<std::string> serial;
    for (std::size_t i = 0; i < argv.size(); ++i) {
        if (argv[i] == "-parallel") continue;
        if (argv[i] == "-case" && i + 1 < argv.size()) {
            caseDir = argv[++i];
            continue;
        }
        serial.push_back(argv[i]);
    }
    fs::path root = fs::absolute(caseDir).lexically_normal();
    if (root.filename().empty()) root = root.parent_path();
    if (io::fileHandler::hasCollated(root.string())) io::refuse("foamToVTK", "-parallel with collated processor data");
    int nProcs = 0;
    while (fs::is_directory(root / ("processor" + std::to_string(nProcs)))) ++nProcs;
    if (nProcs == 0) throw std::runtime_error("-parallel: no processor directories in " + root.string());
    // (process 0 converts every processor; the others have nothing to do)
    if (launcherRank() != 0) return 0;
    if (launcherSize() != 1 && launcherSize() != nProcs)
        throw std::runtime_error("-parallel: " + std::to_string(launcherSize()) + " processes for " +
                                 std::to_string(nProcs) + " processor directories");
    std::string log0, original;
    std::string region;
    for (std::size_t i = 0; i + 1 < serial.size(); ++i)
        if (serial[i] == "-region") region = serial[i + 1];
    par13() = Par13{};
    par13().nProcs = nProcs;
    par13().root = root;
    par13().region = region;
    const bool points = std::find(serial.begin(), serial.end(), "-noPointValues") == serial.end();
    for (int pass = points ? 0 : 1; pass < 2; ++pass)
    for (int r = 0; r < nProcs; ++r) {
        std::vector<std::string> args = serial;
        args.push_back("-case");
        args.push_back((root / ("processor" + std::to_string(r))).string());
        par13().proc = r;
        par13().collect = pass == 0;
        par13().originalCells.clear();
        std::ostringstream log;
        std::streambuf* old = std::cout.rdbuf(log.rdbuf());
        try {
            const int rc = runFoamToVTK13(args);
            std::cout.rdbuf(old);
            if (rc != 0) {
                par13() = Par13{};
                return rc;
            }
        } catch (...) {
            std::cout.rdbuf(old);
            par13() = Par13{};
            throw;
        }
        if (pass == 0) continue;
        original += par13().originalCells;
        if (r == 0) log0 = log.str();
    }
    par13() = Par13{};
    const std::size_t mark = log0.find(kOriginalCellsMark);
    if (mark != std::string::npos) log0.replace(mark, std::string(kOriginalCellsMark).size(), original);
    const std::string end = "End\n\n";
    if (log0.size() >= end.size() && log0.compare(log0.size() - end.size(), end.size(), end) == 0)
        log0.resize(log0.size() - end.size());
    std::cout << log0;
    if (links) {
        const fs::path vtk = root / "VTK";
        fs::create_directories(vtk);
        std::cout << "Linking all processor files to \"" << vtk.string() << "\"\n";
        for (int r = 0; r < nProcs; ++r) {
            const std::string proc = "processor" + std::to_string(r);
            const fs::path procVtk = root / proc / "VTK";
            if (!fs::is_directory(procVtk)) continue;
            auto link = [&](const fs::path& file, const std::string& shownDir) {
                const fs::path name = vtk / (proc + "_" + file.filename().string());
                std::error_code ec;
                if (fs::is_symlink(name, ec) || fs::exists(name, ec)) return;  // (ln leaves it)
                fs::create_symlink(fs::path("..") / proc / "VTK" / shownDir / file.filename(), name, ec);
            };
            std::vector<fs::path> dirs;
            for (const auto& e : fs::directory_iterator(procVtk))
                if (e.is_directory()) dirs.push_back(e.path());
            for (const fs::path& d : dirs)
                for (const auto& e : fs::directory_iterator(d))
                    if (e.is_regular_file()) link(e.path(), d.filename().string());
            for (const auto& e : fs::directory_iterator(procVtk))
                if (e.is_regular_file()) link(e.path(), ".");
        }
    }
    std::cout << end << "Finalising parallel run\n";
    return 0;
}

int runFoamToVTK13(const std::vector<std::string>& argv) {
    if (par13().proc < 0 && std::find(argv.begin(), argv.end(), "-parallel") != argv.end())
        return runFoamToVTK13Parallel(argv, std::find(argv.begin(), argv.end(), "-noLinks") == argv.end());
    std::string caseDir = ".", region;
    bool binary = true, internal = true, pointValues = true, allPatches = false, faceZones = true,
         useTimeName = false, nearCellValue = false, latest = false, noZero = false, constant = false,
         fieldsGiven = false;
    int polyhedra = 0;
    std::vector<std::string> times, fields, exclude, excludeShown;
    for (std::size_t i = 0; i < argv.size(); ++i) {
        const std::string& s = argv[i];
        auto value = [&]() -> std::string {
            if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
            return argv[++i];
        };
        if (s == "-case") {
            caseDir = value();
        } else if (s == "-region") {
            region = value();
        } else if (s == "-ascii") {
            binary = false;
        } else if (s == "-fields") {
            fields = wordList(value());
            fieldsGiven = true;
        } else if (s == "-noInternal") {
            internal = false;
        } else if (s == "-noPointValues") {
            pointValues = false;
        } else if (s == "-allPatches") {
            allPatches = true;
        } else if (s == "-excludePatches") {
            // wordRes: plain words, quoted regular expressions.
            const std::string text = value();
            static const std::regex tok(R"re("([^"]*)"|([^\s()"]+))re");
            for (auto it = std::sregex_iterator(text.begin(), text.end(), tok); it != std::sregex_iterator(); ++it) {
                const bool quoted = (*it)[1].matched;
                const std::string w = quoted ? (*it)[1].str() : (*it)[2].str();
                exclude.push_back(quoted ? w : std::regex_replace(w, std::regex(R"([.^$|()\[\]{}*+?\\])"), R"(\$&)"));
                excludeShown.push_back(quoted ? "\"" + w + "\"" : w);
            }
        } else if (s == "-noFaceZones") {
            faceZones = false;
        } else if (s == "-noLinks" || s == "-noFunctionObjects") {
        } else if (s == "-useTimeName") {
            useTimeName = true;
        } else if (s == "-nearCellValue") {
            nearCellValue = true;
        } else if (s == "-polyhedra") {
            const std::string v = value();
            if (v == "none")
                polyhedra = 0;
            else if (v == "polyhedra")
                polyhedra = 1;
            else if (v == "all")
                polyhedra = 2;
            else
                throw std::runtime_error("-polyhedra " + v + ": expected none, polyhedra or all");
        } else if (s == "-time") {
            times = wordList(value());
        } else if (s == "-latestTime") {
            latest = true;
        } else if (s == "-noZero") {
            noZero = true;
        } else if (s == "-constant") {
            constant = true;
        } else if (s == "-cellSet" || s == "-faceSet" || s == "-pointSet" || s == "-surfaceFields") {
            io::refuse("foamToVTK", s + " is not supported yet for OpenFOAM 13 cases");
        } else {
            throw std::runtime_error("unknown option " + s + " (vela foamToVTK -help)");
        }
    }

    std::cout << "Create time\n\n";
    if (nearCellValue)
        std::cout << "--> FOAM Warning : \n    From function int main(int, char**)\n    in file foamToVTK.C at line "
                     "358\n    Using neighbouring cell value instead of patch value\n\n";
    if (!pointValues)
        std::cout << "--> FOAM Warning : \n    From function int main(int, char**)\n    in file foamToVTK.C at line "
                     "367\n    Outputting cell values only\n\n";
    if (!excludeShown.empty() || std::find(argv.begin(), argv.end(), "-excludePatches") != argv.end())
        std::cout << "Not including patches " << foamWordList(excludeShown) << "\n\n";

    // Times: all, or -time values (the nearest time) and ranges, -latestTime.
    std::vector<io::TimeDir> all = io::listTimes(caseDir);
    if (constant) {
        io::TimeDir c;
        c.name = "constant";
        c.value = 0;
        all.insert(all.begin(), c);
    }
    std::vector<io::TimeDir> sel;
    std::vector<char> keep(all.size(), times.empty() ? 1 : 0);
    for (const std::string& list : times) {
        std::string tok;
        std::istringstream in(list);
        while (std::getline(in, tok, ',')) {
            if (tok.empty()) continue;
            const std::size_t colon = tok.find(':');
            try {
                if (colon == std::string::npos) {
                    const double v = std::stod(tok);
                    std::size_t best = all.size();
                    for (std::size_t k = 0; k < all.size(); ++k)
                        if (all[k].name != "constant" &&
                            (best == all.size() || std::fabs(all[k].value - v) < std::fabs(all[best].value - v)))
                            best = k;
                    if (best < all.size()) keep[best] = 1;
                } else {
                    const std::string a = tok.substr(0, colon), b = tok.substr(colon + 1);
                    for (std::size_t k = 0; k < all.size(); ++k)
                        if (all[k].name != "constant" && (a.empty() || all[k].value >= std::stod(a)) &&
                            (b.empty() || all[k].value <= std::stod(b)))
                            keep[k] = 1;
                }
            } catch (const std::invalid_argument&) {
                throw std::runtime_error("-time: cannot read '" + tok + "'");
            }
        }
    }
    for (std::size_t k = 0; k < all.size(); ++k) {
        if (!keep[k] && !(constant && all[k].name == "constant")) continue;
        if (noZero && all[k].name != "constant" && all[k].value == 0) continue;
        sel.push_back(all[k]);
    }
    if (latest && !sel.empty()) sel.erase(sel.begin(), sel.end() - 1);
    if (sel.empty()) {
        std::cout << "--> FOAM Warning : \n    From static Foam::instantList Foam::timeSelector::select0(Foam::Time&, "
                     "const Foam::argList&)\n    in file db/Time/timeSelector.C at line 271\n    No time specified "
                     "or available, selecting 'constant'\n";
        io::TimeDir c;
        c.name = "constant";
        c.value = 0;
        sel.push_back(c);
    }
    std::cout << "Create mesh " << (region.empty() ? "" : region + " ") << "for time = " << sel.front().name << "\n\n";

    io::MeshExtras extras;
    const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir, region), &extras);
    const MeshGeometry geo = computeGeometry(mesh);
    std::vector<label> sizes;
    for (const auto& p : mesh.patches) sizes.push_back(p.size);
    const label nCells = mesh.nCells, nInt = mesh.nInternalFaces();
    const std::size_t nPoints = mesh.points.size();

    fs::path casePath = fs::absolute(caseDir).lexically_normal();
    if (casePath.filename().empty()) casePath = casePath.parent_path();
    const std::string caseName = casePath.filename().string();
    fs::path vtkDir = casePath / "VTK";
    if (!region.empty()) vtkDir /= region;
    // (the decomposed run's second pass: as the directory was before the first)
    const bool vtkExisted = par13().proc >= 0 && !par13().collect
                                ? par13().vtkExisted.count(vtkDir.string()) > 0
                                : fs::is_directory(vtkDir);
    if (par13().proc >= 0 && par13().collect && vtkExisted) par13().vtkExisted.insert(vtkDir.string());
    if (vtkExisted) {
        if (!times.empty() || latest || !region.empty()) {
            std::cout << "Keeping old VTK files in \"" << vtkDir.string() << "\"\n\n";
        } else {
            std::cout << "Deleting old VTK files in \"" << vtkDir.string() << "\"\n\n";
            fs::remove_all(vtkDir);
        }
    }
    fs::create_directories(vtkDir);

    // Clouds are not written yet: say so rather than leave them out silently.
    for (const io::TimeDir& td : sel) {
        const fs::path lag = fs::path(caseDir) / td.name / region / "lagrangian";
        std::error_code ec;
        if (fs::is_directory(lag, ec)) {
            std::cerr << "vela foamToVTK: notice: the Lagrangian clouds in " << lag.string()
                      << " are not written (OpenFOAM 13 writes VTK/lagrangian/<cloud>/<cloud>_<index>.vtk)\n";
            break;
        }
    }

    Couplings cyclics;
    for (const Patch& p : mesh.patches)
        if (p.type == "cyclic") {
            cyclics = buildCouplings(mesh, geo);
            break;
        }
    std::unique_ptr<functionObjects::CellPointInterpolation> cellPoint;
    std::unique_ptr<CyclicPointValues> cyclicPoints;
    std::unique_ptr<LegacyTopo> topo;

    // Patches written: all but empty and non-conformal ones.
    auto selectPatches = [&]() {
        std::vector<label> ids;
        std::cout << "Combining patches:\n";
        for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
            const Patch& p = mesh.patches[q];
            if (p.type == "empty" || p.type.rfind("nonConformal", 0) == 0 ||
                (par13().proc >= 0 && p.type == "processor")) {
                std::cout << "    discarding empty/nonConformal/processor patch " << q << " " << p.name << "\n";
            } else if (matches(exclude, p.name)) {
                std::cout << "    excluding patch " << q << " " << p.name << "\n";
            } else {
                ids.push_back(static_cast<label>(q));
                std::cout << "    patch " << q << " " << p.name << "\n";
            }
        }
        return ids;
    };

    for (std::size_t ti = 0; ti < sel.size(); ++ti) {
        const io::TimeDir& td = sel[ti];
        const fs::path tdir = fs::path(caseDir) / td.name / region;
        long long index = static_cast<long long>(ti);
        if (io::fileExists((tdir / "uniform" / "time").string())) {
            const io::Dictionary tdict = io::readDictionary((tdir / "uniform" / "time").string());
            if (tdict.found("index")) index = tdict.get<std::int64_t>("index");
        }
        const std::string timeDesc = useTimeName ? td.name : std::to_string(index);
        std::cout << "Time: " << td.name << "\n";

        // The time's objects in the order OpenFOAM 13's IOobjectList gives
        // them: a 128-bucket hash table of the file names, then a table per
        // class sized by the number of objects.
        std::vector<std::string> names;
        std::map<std::string, std::string> cls, file;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(tdir, ec)) {
            if (!e.is_regular_file(ec)) continue;
            std::string name = e.path().filename().string();
            if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
            if (name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0) {
                name.resize(name.size() - 5);
                if (cls.count(name) || fs::exists(tdir / name) || fs::exists(tdir / (name + ".gz"))) continue;
            }
            const std::string c = fileClass(e.path());
            if (c.empty() || cls.count(name)) continue;
            cls[name] = c;
            file[name] = e.path().string();
            names.push_back(name);
        }
        std::sort(names.begin(), names.end());
        FoamHashOrder allObjects;
        for (const std::string& n : names) allObjects.insert(n);
        auto ofClass = [&](const std::string& c) {
            FoamHashOrder table(names.size());
            for (const std::string& n : allObjects.keys())
                if (cls[n] == c && (!fieldsGiven || std::find(fields.begin(), fields.end(), n) != fields.end()))
                    table.insert(n);
            return table.keys();
        };
        static const char* kinds[5] = {"Scalar", "Vector", "SphericalTensor", "SymmTensor", "Tensor"};
        static const int kindNc[5] = {1, 3, 1, 6, 9};
        const bool anyFields = !(fieldsGiven && fields.empty());

        std::vector<LegacyField> volInternal, vol, point, surf;
        if (anyFields) {
            static const char* labels[5] = {"    volScalarField::Internal   :", "    volVectorField::Internal   :",
                                            "    volSphericalTensorFields::Internal   :",
                                            "    volSymmTensorFields::Internal        :",
                                            "    volTensorFields::Internal  :"};
            for (int k = 0; k < 5; ++k) {
                const std::vector<std::string> list = ofClass(std::string("vol") + kinds[k] + "Field::Internal");
                if (list.empty()) continue;
                std::cout << labels[k];
                for (const std::string& n : list) {
                    std::cout << ' ' << n;
                    const io::FieldData fd = io::readField(file[n], nullptr, nullptr, nCells);
                    volInternal.push_back({n, kindNc[k], fd.internalValues(static_cast<std::size_t>(nCells)), {}, {}});
                }
                std::cout << "\n";
            }
            static const char* vlabels[5] = {
                "    volScalarFields            :", "    volVectorFields            :",
                "    volSphericalTensorFields   :", "    volSymmTensorFields        :",
                "    volTensorFields            :"};
            for (int k = 0; k < 5; ++k) {
                const std::vector<std::string> list = ofClass(std::string("vol") + kinds[k] + "Field");
                if (list.empty()) continue;
                std::cout << vlabels[k];
                for (const std::string& n : list) {
                    std::cout << ' ' << n;
                    Field f = loadVolField(file[n], n, kindNc[k], mesh, extras, sizes, cyclics);
                    vol.push_back({n, kindNc[k], std::move(f.cells), std::move(f.boundary), {}});
                }
                std::cout << "\n";
            }
        }
        if (!pointValues)
            std::cout << "    pointScalarFields : switched off (\"-noPointValues\" (at your option)\n"
                         "    pointVectorFields : switched off (\"-noPointValues\" (at your option)\n";
        if (pointValues && anyFields) {
            static const char* plabels[5] = {
                "    pointScalarFields          :", "    pointVectorFields          :",
                "    pointSphericalTensorFields :", "    pointSymmTensorFields      :",
                "    pointTensorFields          :"};
            for (int k = 0; k < 5; ++k) {
                const std::vector<std::string> list = ofClass(std::string("point") + kinds[k] + "Field");
                if (list.empty()) continue;
                std::cout << plabels[k];
                for (const std::string& n : list) {
                    std::cout << ' ' << n;
                    const io::FieldData fd = io::readField(file[n], nullptr, nullptr, static_cast<label>(nPoints));
                    point.push_back({n, kindNc[k], {}, {}, fd.internalValues(nPoints)});
                }
                std::cout << "\n";
            }
        }
        std::cout << "\n";

        // Point values of the volume fields.
        if (pointValues && !vol.empty()) {
            if (cyclics.nGhosts > 0 && !cyclicPoints)
                cyclicPoints = std::make_unique<CyclicPointValues>(mesh, geo, cyclics);
            else if (cyclics.nGhosts == 0 && !cellPoint)
                cellPoint = std::make_unique<functionObjects::CellPointInterpolation>(mesh);
            for (LegacyField& f : vol) {
                if (par13().proc >= 0) {
                    if (par13().collect) {
                        par13().store[std::to_string(par13().proc) + "|" + td.name + "|" + f.name] =
                            Par13Field{f.nc, mesh.nInternalFaces(), f.cells, f.boundary};
                    } else if (const std::vector<double>* full = par13PointValues(td.name, f.name, f.nc)) {
                        const auto& pa = par13().merged->pointAddr[static_cast<std::size_t>(par13().proc)];
                        if (pa.size() == nPoints) {
                            f.points.assign(nPoints * f.nc, 0.0);
                            for (std::size_t i = 0; i < nPoints; ++i)
                                for (int k = 0; k < f.nc; ++k)
                                    f.points[i * f.nc + k] = (*full)[static_cast<std::size_t>(pa[i]) * f.nc + k];
                            continue;
                        }
                    }
                }
                if (cyclicPoints) {
                    f.points = cyclicPoints->values(f.cells, f.boundary, f.nc);
                    continue;
                }
                f.points.assign(nPoints * f.nc, 0.0);
                for (int k = 0; k < f.nc; ++k) {
                    std::vector<scalar> c(static_cast<std::size_t>(nCells)),
                        b(static_cast<std::size_t>(mesh.nBoundaryFaces()));
                    for (std::size_t i = 0; i < c.size(); ++i) c[i] = f.cells[i * f.nc + k];
                    for (std::size_t i = 0; i < b.size(); ++i) b[i] = f.boundary[i * f.nc + k];
                    const std::vector<scalar> pv = cellPoint->pointValues(c, b);
                    for (std::size_t i = 0; i < nPoints; ++i) f.points[i * f.nc + k] = pv[i];
                }
            }
        }

        if (internal) {
            const fs::path vtkFile = vtkDir / (caseName + "_" + timeDesc + ".vtk");
            std::cout << "    Internal  : \"" << vtkFile.string() << "\"\n";
            if (!topo) {
                topo = std::make_unique<LegacyTopo>(buildLegacyTopo(mesh, geo.cellCentres, polyhedra));
                if (polyhedra == 0) {
                    std::ostringstream line;
                    line << "    Original cells:" << nCells << " points:" << nPoints
                         << "   Additional cells:" << topo->superCells.size()
                         << "  additional points:" << topo->addPointCells.size();
                    if (par13().proc < 0) {
                        std::cout << line.str() << "\n\n";
                    } else {
                        const std::string tag = "[" + std::to_string(par13().proc) + "] ";
                        par13().originalCells += tag + line.str() + "\n" + tag + "\n";
                        std::cout << kOriginalCellsMark;
                    }
                }
                if (topo->approximateSplit)
                    std::cerr << "vela foamToVTK: notice: polyhedral cells with faces of more than four points are "
                                 "split into tetrahedra by a fan from each face's first point, which can differ "
                                 "from OpenFOAM 13's triangulation (cell values are the same)\n";
            }
            const std::size_t nVtk = topo->verts.size(), nAdd = topo->addPointCells.size();
            LegacyWriter w(vtkFile, binary);
            // (a decomposed run's case name is <case>/processor<N>)
            w.header(par13().proc >= 0 ? par13().root.filename().string() + "/" + caseName : caseName,
                     "UNSTRUCTURED_GRID");
            w.os() << "POINTS " << nPoints + nAdd << " float\n";
            std::vector<float> xyz;
            for (const Vec3& x : mesh.points)
                for (double v : {double(x.x), double(x.y), double(x.z)}) xyz.push_back(legacyFloat(v));
            for (label c : topo->addPointCells) {
                const Vec3& x = geo.cellCentres[static_cast<std::size_t>(c)];
                for (double v : {double(x.x), double(x.y), double(x.z)}) xyz.push_back(legacyFloat(v));
            }
            w.values(xyz);
            std::size_t nData = 0;
            for (const auto& v : topo->verts) nData += v.size() + 1;
            w.os() << "CELLS " << nVtk << ' ' << nData << "\n";
            std::vector<std::int32_t> conn;
            conn.reserve(nData);
            for (const auto& v : topo->verts) {
                conn.push_back(static_cast<std::int32_t>(v.size()));
                conn.insert(conn.end(), v.begin(), v.end());
            }
            w.values(conn);
            w.os() << "CELL_TYPES " << nVtk << "\n";
            w.values(topo->types);
            w.os() << "CELL_DATA " << nVtk << "\nFIELD attributes " << 1 + volInternal.size() + vol.size() << "\n";
            w.os() << "cellID 1 " << nVtk << " int\n";
            std::vector<std::int32_t> ids;
            for (label c = 0; c < nCells; ++c) ids.push_back(static_cast<std::int32_t>(c));
            for (label c : topo->superCells) ids.push_back(static_cast<std::int32_t>(c));
            w.values(ids);
            auto cellData = [&](const LegacyField& f) {
                w.os() << f.name << ' ' << f.nc << ' ' << nVtk << " float\n";
                std::vector<float> v;
                v.reserve(nVtk * f.nc);
                for (std::size_t c = 0; c < static_cast<std::size_t>(nCells); ++c) appendLegacy(v, f.cells, c, f.nc);
                for (label c : topo->superCells) appendLegacy(v, f.cells, static_cast<std::size_t>(c), f.nc);
                w.values(v);
            };
            for (const LegacyField& f : volInternal) cellData(f);
            for (const LegacyField& f : vol) cellData(f);
            if (pointValues) {
                w.os() << "POINT_DATA  " << nPoints + nAdd << "\nFIELD attributes " << vol.size() + point.size()
                       << "\n";
                // Point fields: added points get the average of their cell's points.
                for (const LegacyField& f : point) {
                    w.os() << f.name << ' ' << f.nc << ' ' << nPoints + nAdd << " float\n";
                    std::vector<float> v;
                    for (std::size_t i = 0; i < nPoints; ++i) appendLegacy(v, f.points, i, f.nc);
                    const auto cellFacesOf = functionObjects::shapes::cellFaces(mesh);
                    for (label c : topo->addPointCells) {
                        std::set<label> cp;
                        for (label fc : cellFacesOf[static_cast<std::size_t>(c)])
                            for (label k = 0; k < mesh.faceSize(fc); ++k) cp.insert(mesh.face(fc)[k]);
                        std::vector<double> avg(static_cast<std::size_t>(f.nc), 0.0);
                        for (label p : cp)
                            for (int k = 0; k < f.nc; ++k) avg[k] += f.points[static_cast<std::size_t>(p) * f.nc + k];
                        for (double& a : avg) a /= static_cast<double>(cp.size());
                        appendLegacy(v, avg, 0, f.nc);
                    }
                    w.values(v);
                }
                for (const LegacyField& f : vol) {
                    w.os() << f.name << ' ' << f.nc << ' ' << nPoints + nAdd << " float\n";
                    std::vector<float> v;
                    for (std::size_t i = 0; i < nPoints; ++i) appendLegacy(v, f.points, i, f.nc);
                    for (label c : topo->addPointCells) appendLegacy(v, f.cells, static_cast<std::size_t>(c), f.nc);
                    w.values(v);
                }
            }
        }

        const std::vector<label> patchIds = selectPatches();
        // Patch face values of a volume field: the patch values, or the
        // owner cells' values with -nearCellValue.
        auto patchFaceValues = [&](const LegacyField& f, const Patch& p) {
            std::vector<double> v;
            v.reserve(static_cast<std::size_t>(p.size) * f.nc);
            for (label k = 0; k < p.size; ++k) {
                const label face = p.start + k;
                for (int c = 0; c < f.nc; ++c)
                    v.push_back(nearCellValue
                                    ? f.cells[static_cast<std::size_t>(mesh.owner[face]) * f.nc + c]
                                    : f.boundary[static_cast<std::size_t>(face - nInt) * f.nc + c]);
            }
            return v;
        };
        auto writePatchFile = [&](const fs::path& out, const std::string& title, const std::vector<label>& ids,
                                  bool combined) {
            std::vector<LocalFaces> parts;
            std::vector<std::vector<label>> faceLists;
            std::size_t nFaces = 0, nPts = 0;
            for (label pi : ids) {
                const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
                std::vector<label> fl;
                for (label k = 0; k < p.size; ++k) fl.push_back(p.start + k);
                parts.push_back(localFaces(mesh, fl));
                nFaces += fl.size();
                nPts += parts.back().meshPoints.size();
                faceLists.push_back(std::move(fl));
            }
            LegacyWriter w(out, binary);
            w.header(title, "POLYDATA");
            writePolys(w, mesh, parts);
            w.os() << "CELL_DATA " << nFaces << "\nFIELD attributes " << 1 + vol.size() << "\n";
            w.os() << "patchID 1 " << nFaces << " float\n";
            std::vector<float> pid;
            for (label pi : ids)
                for (label k = 0; k < mesh.patches[static_cast<std::size_t>(pi)].size; ++k)
                    pid.push_back(static_cast<float>(pi));
            w.values(pid);
            for (const LegacyField& f : vol) {
                w.os() << f.name << ' ' << f.nc << ' ' << nFaces << " float\n";
                std::vector<float> v;
                for (label pi : ids) {
                    const std::vector<double> pv = patchFaceValues(f, mesh.patches[static_cast<std::size_t>(pi)]);
                    for (std::size_t i = 0; i < pv.size() / f.nc; ++i) appendLegacy(v, pv, i, f.nc);
                }
                w.values(v);
            }
            if (!pointValues) return;
            w.os() << "POINT_DATA  " << nPts << "\nFIELD attributes " << (combined ? 0 : vol.size()) + point.size()
                   << "\n";
            for (const LegacyField& f : point) {
                w.os() << f.name << ' ' << f.nc << ' ' << nPts << " float\n";
                std::vector<float> v;
                for (const LocalFaces& lf : parts)
                    for (label g : lf.meshPoints) appendLegacy(v, f.points, static_cast<std::size_t>(g), f.nc);
                w.values(v);
            }
            if (combined) return;
            for (const LegacyField& f : vol) {
                w.os() << f.name << ' ' << f.nc << ' ' << nPts << " float\n";
                std::vector<float> v;
                for (std::size_t j = 0; j < ids.size(); ++j) {
                    const std::vector<double> fv =
                        patchFaceValues(f, mesh.patches[static_cast<std::size_t>(ids[j])]);
                    const std::vector<double> pv = faceToPoint(mesh, geo, faceLists[j], parts[j], fv, f.nc);
                    for (std::size_t i = 0; i < parts[j].meshPoints.size(); ++i) appendLegacy(v, pv, i, f.nc);
                }
                w.values(v);
            }
        };
        if (allPatches) {
            fs::create_directories(vtkDir / "allPatches");
            const fs::path out = vtkDir / "allPatches" / ("allPatches_" + timeDesc + ".vtk");
            std::cout << "    Combined patches     : \"" << out.string() << "\"\n";
            // OpenFOAM 13 selects (and logs) the patches again for the file.
            writePatchFile(out, "patches", selectPatches(), true);
        } else {
            for (label pi : patchIds) {
                const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
                fs::create_directories(vtkDir / p.name);
                const fs::path out = vtkDir / p.name / (p.name + "_" + timeDesc + ".vtk");
                std::cout << "    Patch     : \"" << out.string() << "\"\n";
                writePatchFile(out, p.name, {pi}, false);
            }
        }

        if (faceZones) {
            // Surface fields on the zone faces (read and listed even with no zones).
            static const char* slabels[2] = {"    surfScalarFields  :", "    surfVectorFields  :"};
            static const char* skinds[2] = {"surfaceScalarField", "surfaceVectorField"};
            std::vector<LegacyField> sf;
            for (int k = 0; k < 2; ++k) {
                const std::vector<std::string> list = ofClass(skinds[k]);
                if (list.empty()) continue;
                std::cout << slabels[k];
                for (const std::string& n : list) {
                    std::cout << ' ' << n;
                    const int nc = k == 0 ? 1 : 3;
                    const io::FieldData fd = io::readField(file[n], &extras.patches, &sizes, nInt);
                    LegacyField f{n, nc, fd.internalValues(static_cast<std::size_t>(nInt)), {}, {}};
                    f.boundary.assign(static_cast<std::size_t>(mesh.nBoundaryFaces()) * nc, 0.0);
                    for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                        const Patch& p = mesh.patches[q];
                        const io::PatchFieldData& pd = fd.patches[q];
                        if (!pd.hasValue || pd.type == "empty") continue;
                        const std::vector<double> v = fd.patchValues(q, static_cast<std::size_t>(p.size));
                        std::copy(v.begin(), v.end(),
                                  f.boundary.begin() + static_cast<std::ptrdiff_t>(p.start - nInt) * nc);
                    }
                    sf.push_back(std::move(f));
                }
                std::cout << "\n";
            }
            for (const io::Zone& z : extras.faceZones) {
                fs::create_directories(vtkDir / z.name);
                const fs::path out = vtkDir / z.name / (z.name + "_" + timeDesc + ".vtk");
                std::cout << "    FaceZone  : \"" << out.string() << "\"\n";
                std::vector<label> fl(z.labels.begin(), z.labels.end());
                const LocalFaces lf = localFaces(mesh, fl);
                LegacyWriter w(out, binary);
                w.header(z.name, "POLYDATA");
                writePolys(w, mesh, {lf});
                w.os() << "CELL_DATA " << fl.size() << "\nFIELD attributes " << sf.size() << "\n";
                for (const LegacyField& f : sf) {
                    w.os() << f.name << ' ' << f.nc << ' ' << fl.size() << " float\n";
                    std::vector<float> v;
                    for (label face : fl) {
                        if (face < nInt)
                            appendLegacy(v, f.cells, static_cast<std::size_t>(face), f.nc);
                        else
                            appendLegacy(v, f.boundary, static_cast<std::size_t>(face - nInt), f.nc);
                    }
                    w.values(v);
                }
            }
        }
    }
    std::cout << "End\n\n";
    return 0;
}

}  // namespace

void writeCellDistVtu(const std::string& file, const std::string& caseName, const PolyMesh& mesh,
                      const std::vector<label>& cellProc) {
    std::vector<std::int32_t> conn, offsets, polyFaces, faceOffsets;
    std::vector<std::uint8_t> types;
    buildVtuCells(mesh, conn, offsets, types, polyFaces, faceOffsets);
    std::ofstream os(file);
    if (!os) throw std::runtime_error("cannot write " + file);
    const int P = 6;
    os << "<?xml version='1.0'?>\n<!-- case='" << caseName
       << "' region='region0' time='0' index='0' -->\n<VTKFile type='UnstructuredGrid' version='0.1' "
          "byte_order='LittleEndian' header_type='UInt64'>\n  <UnstructuredGrid>\n";
    os << "    <Piece NumberOfPoints='" << mesh.points.size() << "' NumberOfCells='" << types.size() << "'>\n";
    writePoints(os, mesh.points, false, P);
    os << "      <Cells>\n";
    writeDataArray(os, "Int32", "connectivity", 1, conn, false, P);
    writeDataArray(os, "Int32", "offsets", 1, offsets, false, P);
    writeDataArray(os, "UInt8", "types", 1, types, false, P);
    if (!faceOffsets.empty()) {
        writeDataArray(os, "Int32", "faces", 1, polyFaces, false, P);
        writeDataArray(os, "Int32", "faceoffsets", 1, faceOffsets, false, P);
    }
    os << "      </Cells>\n      <CellData>\n";
    std::vector<std::int32_t> proc(cellProc.begin(), cellProc.end()), ids(cellProc.size());
    for (std::size_t i = 0; i < ids.size(); ++i) ids[i] = static_cast<std::int32_t>(i);
    writeDataArray(os, "Int32", "procID", 1, proc, false, P);
    writeDataArray(os, "Int32", "cellID", 1, ids, false, P);
    os << "      </CellData>\n    </Piece>\n  </UnstructuredGrid>\n</VTKFile>\n";
}

// v2412's decomposed foamToVTK writes one file per time as the serial run
// does, each holding every processor's piece in turn (processor 0 first;
// points not merged). The processor meshes are joined here into one mesh
// of disjoint pieces: internal faces processor by processor, then each
// (non-processor) patch with the processors' faces in turn, then the
// processor patches. The point values at shared points are the
// undecomposed case's, as OpenFOAM's decomposed volPointInterpolation joins
// the processors (par13PointValues).
struct ParUnion {
    int nProcs = 0;
    fs::path root;
    std::vector<PolyMesh> meshes;
    std::vector<io::MeshExtras> extras;
    std::vector<std::vector<label>> sizes;
    PolyMesh mesh;
    std::vector<label> cellOffset, pointOffset;
    std::vector<std::vector<label>> boundaryMap;  // per processor: its boundary face -> union boundary face
};

ParUnion buildParUnion(const fs::path& root, int nProcs) {
    ParUnion u;
    u.nProcs = nProcs;
    u.root = root;
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    for (int q = 0; q < nProcs; ++q) {
        io::MeshExtras ex;
        u.meshes.push_back(io::readPolyMesh(io::polyMeshDir((root / ("processor" + std::to_string(q))).string()), &ex));
        u.extras.push_back(std::move(ex));
        std::vector<label> sizes;
        for (const Patch& p : u.meshes.back().patches) {
            sizes.push_back(p.size);
            if (p.size > 0 && (p.type == "processorCyclic" || functionObjects::isCoupledPatchType(p.type)) &&
                p.type != "processor")
                io::refuse("foamToVTK", "-parallel with coupled patch " + p.name + " (" + p.type + ")");
        }
        u.sizes.push_back(std::move(sizes));
    }
    PolyMesh& m = u.mesh;
    m.faceOffsets.push_back(0);
    auto addFace = [&](int q, label f) {
        const PolyMesh& pm = u.meshes[sz(q)];
        for (label i = 0; i < pm.faceSize(f); ++i) m.faceVertices.push_back(pm.face(f)[i] + u.pointOffset[sz(q)]);
        m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
        m.owner.push_back(pm.owner[sz(f)] + u.cellOffset[sz(q)]);
    };
    for (int q = 0; q < nProcs; ++q) {
        const PolyMesh& pm = u.meshes[sz(q)];
        u.cellOffset.push_back(m.nCells);
        u.pointOffset.push_back(static_cast<label>(m.points.size()));
        m.points.insert(m.points.end(), pm.points.begin(), pm.points.end());
        m.nCells += pm.nCells;
        u.boundaryMap.emplace_back(sz(pm.nBoundaryFaces()), -1);
    }
    for (int q = 0; q < nProcs; ++q) {
        const PolyMesh& pm = u.meshes[sz(q)];
        for (label f = 0; f < pm.nInternalFaces(); ++f) {
            addFace(q, f);
            m.neighbour.push_back(pm.neighbour[sz(f)] + u.cellOffset[sz(q)]);
        }
    }
    const label nInt = m.nInternalFaces();
    auto addPatchFaces = [&](int q, const Patch& p) {
        const label nIntQ = u.meshes[sz(q)].nInternalFaces();
        for (label f = p.start; f < p.start + p.size; ++f) {
            u.boundaryMap[sz(q)][sz(f - nIntQ)] = m.nFaces() - nInt;
            addFace(q, f);
        }
    };
    for (const Patch& p0 : u.meshes[0].patches) {
        if (p0.type == "processor") continue;
        Patch p = p0;
        p.start = m.nFaces();
        for (int q = 0; q < nProcs; ++q)
            for (const Patch& pq : u.meshes[sz(q)].patches)
                if (pq.name == p0.name) addPatchFaces(q, pq);
        p.size = m.nFaces() - p.start;
        m.patches.push_back(p);
    }
    for (int q = 0; q < nProcs; ++q)
        for (const Patch& pq : u.meshes[sz(q)].patches) {
            if (pq.type != "processor") continue;
            Patch p = pq;
            p.start = m.nFaces();
            addPatchFaces(q, pq);
            p.size = m.nFaces() - p.start;
            m.patches.push_back(p);
        }
    return u;
}

// A field of the joined mesh, read from every processor (whose own
// fields are kept for the undecomposed point values).
Field loadParUnionField(const ParUnion& u, const std::string& time, const std::string& name, int nc) {
    Field out{name, nc, {}, std::vector<double>(static_cast<std::size_t>(u.mesh.nBoundaryFaces()) * nc, 0.0)};
    for (int q = 0; q < u.nProcs; ++q) {
        const auto qi = static_cast<std::size_t>(q);
        const fs::path file = u.root / ("processor" + std::to_string(q)) / time / name;
        Field f = loadVolField(file, name, nc, u.meshes[qi], u.extras[qi], u.sizes[qi], Couplings{});
        out.cells.insert(out.cells.end(), f.cells.begin(), f.cells.end());
        const std::size_t nb = f.boundary.size() / nc;
        for (std::size_t b = 0; b < nb; ++b) {
            const label ub = u.boundaryMap[qi][b];
            if (ub < 0) continue;
            for (int k = 0; k < nc; ++k) out.boundary[static_cast<std::size_t>(ub) * nc + k] = f.boundary[b * nc + k];
        }
        par13().store[std::to_string(q) + "|" + time + "|" + name] =
            Par13Field{nc, u.meshes[qi].nInternalFaces(), std::move(f.cells), std::move(f.boundary)};
    }
    return out;
}

int runFoamToVTK(const std::vector<std::string>& argv) {
    Options o;
    bool parallel = false;
    try {
        // OpenFOAM 13 cases: OpenFOAM 13's legacy-format foamToVTK.
        {
            std::string caseDir = ".";
            for (std::size_t i = 0; i + 1 < argv.size(); ++i)
                if (argv[i] == "-case") caseDir = argv[i + 1];
            if (std::find(argv.begin(), argv.end(), "-help") == argv.end() &&
                io::fileExists((fs::path(caseDir) / "system" / "controlDict").string())) {
                (void)io::readControlDict(caseDir);
                if (io::foundationDialect()) return runFoamToVTK13(argv);
            }
        }
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case") {
                o.caseDir = value();
            } else if (s == "-ascii") {
                o.ascii = true;
            } else if (s == "-no-internal") {
                o.internal = false;
            } else if (s == "-no-boundary") {
                o.boundary = false;
            } else if (s == "-no-point-data") {
                o.pointData = false;
            } else if (s == "-no-lagrangian" || s == "-noFunctionObjects") {
            } else if (s == "-overwrite") {
                o.overwrite = true;
            } else if (s == "-latestTime") {
                o.latest = true;
            } else if (s == "-noZero") {
                o.noZero = true;
            } else if (s == "-time") {
                o.times = wordList(value());
            } else if (s == "-fields") {
                o.fields = wordList(value());
            } else if (s == "-patches") {
                o.patches = wordList(value());
            } else if (s == "-excludePatches") {
                o.excludePatches = wordList(value());
            } else if (s == "-name") {
                o.name = value();
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamToVTK [-case <dir>] [-ascii] [-time <list>] [-latestTime] [-noZero]\n"
                             "                      [-fields <list>] [-patches <list>] [-excludePatches <list>]\n"
                             "                      [-no-internal] [-no-boundary] [-no-point-data] [-name <dir>]\n"
                             "                      [-overwrite] [-legacy]\n"
                             "Write the mesh and volume fields of each time as VTK XML files (VTK/), as\n"
                             "OpenFOAM's foamToVTK does; -legacy writes v2412's legacy VTK files instead\n"
                             "(VTK/<case>_<index>.vtk, VTK/<patch>/<patch>_<index>.vtk). In OpenFOAM 13 cases it writes OpenFOAM 13's legacy\n"
                             "VTK files (VTK/<case>_<index>.vtk and one file per patch and face zone) and takes\n"
                             "OpenFOAM 13's options: -ascii, -fields, -noInternal, -noPointValues, -allPatches,\n"
                             "-excludePatches, -nearCellValue, -noFaceZones, -useTimeName, -polyhedra, -region.\n";
                return 0;
            } else if (s == "-legacy") {
                o.legacy = true;
            } else if (s == "-parallel") {
                parallel = true;
            } else if (s == "-poly-decomp" || s == "-one-boundary" || s == "-surfaceFields" ||
                       s == "-faceZones" || s == "-cellSet" || s == "-cellZone" || s == "-faceSet" ||
                       s == "-pointSet" || s == "-region" || s == "-regions" || s == "-allRegions" ||
                       s == "-with-ids" || s == "-with-point-ids" || s == "-nearCellValue" ||
                       s == "-constant" || s == "-finiteAreaFields" || s == "-processor-fields") {
                io::refuse("foamToVTK", s + " is not supported yet");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela foamToVTK -help)");
            }
        }

        const io::ControlDict control = io::readControlDict(o.caseDir);
        // Decomposed: process 0 writes every processor's piece.
        std::unique_ptr<ParUnion> par;
        std::string timesDir = o.caseDir;
        if (parallel) {
            fs::path root = fs::absolute(o.caseDir).lexically_normal();
            if (root.filename().empty()) root = root.parent_path();
            if (io::fileHandler::hasCollated(root.string()))
                io::refuse("foamToVTK", "-parallel with collated processor data");
            int nProcs = 0;
            while (fs::is_directory(root / ("processor" + std::to_string(nProcs)))) ++nProcs;
            if (nProcs == 0) throw std::runtime_error("-parallel: no processor directories in " + root.string());
            if (launcherRank() != 0) return 0;
            if (launcherSize() != 1 && launcherSize() != nProcs)
                throw std::runtime_error("-parallel: " + std::to_string(launcherSize()) + " processes for " +
                                         std::to_string(nProcs) + " processor directories");
            par = std::make_unique<ParUnion>(buildParUnion(root, nProcs));
            par13() = Par13{};
            par13().root = root;
            par13().nProcs = nProcs;
            timesDir = (root / "processor0").string();
        }
        const bool esi24log = !io::foundationDialect() && io::esiVersion() >= 2412;
        if (esi24log && !o.pointData)
            std::cout << "Point fields and interpolated point data disabled with the '-no-point-data' option\n";
        if (esi24log && o.boundary) {
            auto flat = [](const char* what, const std::vector<std::string>& v) {
                std::cout << what << " (";
                for (std::size_t k = 0; k < v.size(); ++k) std::cout << (k ? " " : "") << v[k];
                std::cout << ")\n\n";
            };
            if (!o.patches.empty()) flat("Including patches", o.patches);
            if (!o.excludePatches.empty()) flat("Excluding patches", o.excludePatches);
        }
        if (!o.fields.empty() && esi24log) {
            std::cout << "Including fields (";
            for (std::size_t k = 0; k < o.fields.size(); ++k) std::cout << (k ? " " : "") << o.fields[k];
            std::cout << ")\n\n";
        }
        const int P = control.writePrecision;
        std::vector<io::TimeDir> all = io::listTimes(timesDir);
        // OpenFOAM v2412 timeSelector::select0: no time directories at all
        // selects 'constant' (as time 0), with a warning.
        if (all.empty() && o.times.empty() && !io::foundationDialect() && io::esiVersion() >= 2412) {
            std::cout << "--> FOAM Warning : \n"
                         "    From static Foam::instantList Foam::timeSelector::select0(Foam::Time&, const "
                         "Foam::argList&)\n"
                         "    in file db/Time/timeSelector.C at line 284\n"
                         "    No time specified or available, selecting 'constant'\n";
            io::TimeDir c;
            c.name = "constant";
            c.value = 0;
            all.push_back(c);
        }
        std::vector<std::pair<io::TimeDir, long long>> times;  // time, position
        for (std::size_t k = 0; k < all.size(); ++k) {
            if (o.noZero && all[k].value == 0) continue;
            if (!o.times.empty()) {
                // Values and ranges: "0.1", "1:5", ":5", "5:" (comma or space separated).
                bool keep = false;
                for (const std::string& list : o.times) {
                    std::string tok;
                    std::istringstream in(list);
                    while (std::getline(in, tok, ',')) {
                        if (tok.empty()) continue;
                        const double v = all[k].value;
                        const std::size_t colon = tok.find(':');
                        try {
                            if (colon == std::string::npos) {
                                if (tok == all[k].name || std::stod(tok) == v) keep = true;
                            } else {
                                const std::string a = tok.substr(0, colon), b = tok.substr(colon + 1);
                                if ((a.empty() || v >= std::stod(a)) && (b.empty() || v <= std::stod(b))) keep = true;
                            }
                        } catch (const std::exception&) {
                            throw std::runtime_error("-time: cannot read '" + tok + "'");
                        }
                    }
                }
                if (!keep) continue;
            }
            times.push_back({all[k], static_cast<long long>(k)});
        }
        if (o.latest && !times.empty()) times.erase(times.begin(), times.end() - 1);
        if (times.empty()) throw std::runtime_error("no time directories selected in " + o.caseDir);

        io::MeshExtras extras;
        const PolyMesh mesh = par ? par->mesh : io::readPolyMesh(io::polyMeshDir(o.caseDir), &extras);
        const MeshGeometry geo = computeGeometry(mesh);
        std::vector<label> sizes;
        for (const auto& p : mesh.patches) sizes.push_back(p.size);
        const label nCells = mesh.nCells, nInt = mesh.nInternalFaces();

        fs::path casePath = fs::absolute(o.caseDir).lexically_normal();
        if (casePath.filename().empty()) casePath = casePath.parent_path();
        const std::string caseName = casePath.filename().string();
        const fs::path vtkDir = fs::path(o.caseDir) / o.name;
        if (o.overwrite) fs::remove_all(vtkDir);

        // Patches written.
        std::vector<label> patchList;
        for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
            const Patch& p = mesh.patches[q];
            if (p.type == "empty" || p.type == "processor" || p.type == "processorCyclic") continue;
            if (!o.patches.empty() && !matches(o.patches, p.name)) continue;
            if (matches(o.excludePatches, p.name)) continue;
            patchList.push_back(static_cast<label>(q));
        }

        // Cells.
        std::vector<std::int32_t> conn, offsets, polyFaces, faceOffsets;
        std::vector<std::uint8_t> types;
        if (o.internal) buildVtuCells(mesh, conn, offsets, types, polyFaces, faceOffsets);
        Couplings cyclics;
        for (const Patch& p : mesh.patches)
            if (p.type == "cyclic") {
                cyclics = buildCouplings(mesh, geo);
                break;
            }
        std::unique_ptr<functionObjects::CellPointInterpolation> cellPoint;
        std::unique_ptr<CyclicPointValues> cyclicPoints;
        if (o.internal && o.pointData && cyclics.nGhosts > 0)
            cyclicPoints = std::make_unique<CyclicPointValues>(mesh, geo, cyclics);
        else if (o.internal && o.pointData)
            cellPoint = std::make_unique<functionObjects::CellPointInterpolation>(mesh);

        std::vector<std::pair<std::string, std::string>> series;  // time name, file
        {
            // Earlier entries of the series file are kept.
            std::ifstream in(vtkDir / (caseName + (o.legacy ? ".vtk.series" : ".vtm.series")));
            static const std::regex re(R"re(\{ "name" : "([^"]*)", "time" : ([^ ]*) \})re");
            std::string line;
            while (std::getline(in, line)) {
                std::smatch m;
                if (std::regex_search(line, m, re)) series.push_back({m[2].str(), m[1].str()});
            }
        }

        // v2412 logs the process memory (kB) around the steps.
        const bool esiMem = !io::foundationDialect() && io::esiVersion() >= 2412;
        if (esiMem) functionObjects::vtkxml::asciiItemsPerLine() = 9;
        auto memKb = [] {
            std::ifstream in("/proc/self/status");
            std::string line;
            while (std::getline(in, line))
                if (line.rfind("VmSize:", 0) == 0) return std::atol(line.c_str() + 7);
            return 0L;
        };
        if (esiMem && !times.empty())
            std::cout << "Initial memory " << memKb() << " kB\nCreate mesh for time = " << times.front().first.name
                      << "\n\nVTK mesh topology: 0 s, " << memKb() << " kB\n";
        for (const auto& [td, position] : times) {
            const fs::path tdir = fs::path(timesDir) / td.name;
            long long index = position;
            if (io::fileExists((tdir / "uniform" / "time").string())) {
                const io::Dictionary tdict = io::readDictionary((tdir / "uniform" / "time").string());
                if (tdict.found("index")) index = tdict.get<std::int64_t>("index");
            }
            const std::string base = caseName + "_" + std::to_string(index);
            std::cout << "Time: " << td.name << "\n";

            // Volume fields, by kind then name.
            std::map<int, std::vector<std::string>> byKind;  // nComponents -> names
            std::error_code ec;
            for (const auto& e : fs::directory_iterator(tdir, ec)) {
                if (!e.is_regular_file(ec)) continue;
                std::string name = e.path().filename().string();
                if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
                if (name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0) continue;
                if (!o.fields.empty() && !matches(o.fields, name)) continue;
                const std::string cls = fileClass(tdir / name);
                const int nc = cls.rfind("vol", 0) == 0 ? io::fieldComponents(cls) : 0;
                if (nc == 1 || nc == 3 || nc == 6 || nc == 9) byKind[nc].push_back(name);
            }
            std::vector<Field> fields;
            static const std::map<int, const char*> kindLabel{
                {1, "volScalar    : "}, {3, "volVector    : "}, {6, "volSymTensor : "}, {9, "volTensor    : "}};
            for (auto& [nc, names] : byKind) {
                std::sort(names.begin(), names.end());
                names.erase(std::unique(names.begin(), names.end()), names.end());
                std::cout << "    " << kindLabel.at(nc);
                for (std::size_t k = 0; k < names.size(); ++k) std::cout << (k ? " " : "") << names[k];
                std::cout << "\n";
                for (const std::string& name : names) {
                    Field f = par ? loadParUnionField(*par, td.name, name, nc)
                                  : loadVolField(tdir / name, name, nc, mesh, extras, sizes, cyclics);
                    fields.push_back(std::move(f));
                }
            }

            fs::create_directories(o.legacy ? vtkDir : vtkDir / base);
            // (v2412 legacy files cannot hold polyhedra: it decomposes them.)
            if (o.legacy && !faceOffsets.empty())
                io::refuse("foamToVTK", "-legacy on a mesh with polyhedral cells (v2412 decomposes them)");
            // v2412 selects 'constant' as time 0 when there are no time directories:
            // the .vtm files and the series name the time by its value.
            const std::string vtmTime = td.name == "constant" ? std::string("0") : td.name;
            // v2412 always opens CellData and PointData, even with no fields.
            const bool emptyDataTags = !io::foundationDialect() && io::esiVersion() >= 2412;
            std::string internalFile;
            if (o.internal) {
                std::vector<VArray> cellArrays, pointArrays;
                for (const Field& f : fields) {
                    VArray a{f.name, f.nc, {}};
                    for (std::size_t c = 0; c < static_cast<std::size_t>(nCells); ++c)
                        appendTuple(a.values, f.cells, c, f.nc);
                    cellArrays.push_back(std::move(a));
                    if (par && o.pointData) {
                        if (const std::vector<double>* full = par13PointValues(td.name, f.name, f.nc)) {
                            VArray q{f.name, f.nc, {}};
                            for (int pq = 0; pq < par->nProcs; ++pq) {
                                const auto& pa = par13().merged->pointAddr[static_cast<std::size_t>(pq)];
                                for (label a : pa) appendTuple(q.values, *full, static_cast<std::size_t>(a), f.nc);
                            }
                            if (q.values.size() == mesh.points.size() * static_cast<std::size_t>(f.nc)) {
                                pointArrays.push_back(std::move(q));
                                continue;
                            }
                        }
                    }
                    if (cyclicPoints) {
                        const std::vector<double> pv = cyclicPoints->values(f.cells, f.boundary, f.nc);
                        VArray q{f.name, f.nc, {}};
                        for (std::size_t i = 0; i < mesh.points.size(); ++i) appendTuple(q.values, pv, i, f.nc);
                        pointArrays.push_back(std::move(q));
                        continue;
                    }
                    if (!cellPoint) continue;
                    // Point values component by component.
                    std::vector<std::vector<scalar>> comp(static_cast<std::size_t>(f.nc));
                    for (int k = 0; k < f.nc; ++k) {
                        std::vector<scalar> c(static_cast<std::size_t>(nCells)),
                            b(static_cast<std::size_t>(mesh.nBoundaryFaces()));
                        for (std::size_t i = 0; i < c.size(); ++i) c[i] = f.cells[i * f.nc + k];
                        for (std::size_t i = 0; i < b.size(); ++i) b[i] = f.boundary[i * f.nc + k];
                        comp[static_cast<std::size_t>(k)] = cellPoint->pointValues(c, b);
                    }
                    std::vector<double> pv(mesh.points.size() * static_cast<std::size_t>(f.nc));
                    for (std::size_t i = 0; i < mesh.points.size(); ++i)
                        for (int k = 0; k < f.nc; ++k) pv[i * f.nc + k] = comp[static_cast<std::size_t>(k)][i];
                    VArray q{f.name, f.nc, {}};
                    for (std::size_t i = 0; i < mesh.points.size(); ++i) appendTuple(q.values, pv, i, f.nc);
                    pointArrays.push_back(std::move(q));
                }
                if (o.legacy) {
                    // v2412 -legacy: VTK/<case>_<index>.vtk.
                    internalFile = base + ".vtk";
                    std::cout << "    Internal  : \"" << (fs::path(o.name) / internalFile).string() << "\"\n";
                    LegacyWriter w(vtkDir / internalFile, !o.ascii, 9);
                    w.header(caseName, "UNSTRUCTURED_GRID");
                    w.os() << "FIELD FieldData 1\nTimeValue 1 1 float\n";
                    w.values(std::vector<float>{static_cast<float>(td.value)});
                    w.os() << "\nPOINTS " << mesh.points.size() << " float\n";
                    std::vector<float> xyz;
                    for (const Vec3& x : mesh.points)
                        for (double v : {double(x.x), double(x.y), double(x.z)}) xyz.push_back(static_cast<float>(v));
                    w.values(xyz);
                    std::vector<std::int32_t> cells;
                    for (std::size_t c = 0; c < types.size(); ++c) {
                        const std::int32_t b = c ? offsets[c - 1] : 0;
                        cells.push_back(offsets[c] - b);
                        for (std::int32_t k = b; k < offsets[c]; ++k) cells.push_back(conn[static_cast<std::size_t>(k)]);
                    }
                    w.os() << "\nCELLS " << types.size() << ' ' << cells.size() << "\n";
                    w.values(cells);
                    w.os() << "\nCELL_TYPES " << types.size() << "\n";
                    w.values(std::vector<std::int32_t>(types.begin(), types.end()));
                    auto data = [&](const char* kind, std::size_t n, const std::vector<VArray>& arrays) {
                        w.os() << "\n" << kind << ' ' << n << "\nFIELD FieldData " << arrays.size() << "\n";
                        for (const VArray& a : arrays) {
                            w.os() << a.name << ' ' << a.nc << ' ' << n << " float\n";
                            w.values(a.values);
                        }
                    };
                    if (!cellArrays.empty()) data("CELL_DATA", types.size(), cellArrays);
                    if (!pointArrays.empty()) data("POINT_DATA", mesh.points.size(), pointArrays);
                } else {
                    internalFile = base + "/internal.vtu";
                    std::cout << "    Internal  : \"" << (fs::path(o.name) / internalFile).string() << "\"\n";
                    std::ofstream os(vtkDir / internalFile);
                    os << "<?xml version='1.0'?>\n<!-- case='" << caseName << "' region='region0' time='" << td.name
                       << "' index='" << index
                       << "' -->\n<VTKFile type='UnstructuredGrid' version='0.1' byte_order='LittleEndian' "
                          "header_type='UInt64'>\n  <UnstructuredGrid>\n";
                    writeTimeValue(os, "    ", td.value, o.ascii, P);
                    os << "    <Piece NumberOfPoints='" << mesh.points.size() << "' NumberOfCells='" << types.size()
                       << "'>\n";
                    writePoints(os, mesh.points, o.ascii, P);
                    os << "      <Cells>\n";
                    writeDataArray(os, "Int32", "connectivity", 1, conn, o.ascii, P);
                    writeDataArray(os, "Int32", "offsets", 1, offsets, o.ascii, P);
                    writeDataArray(os, "UInt8", "types", 1, types, o.ascii, P);
                    if (!faceOffsets.empty()) {
                        writeDataArray(os, "Int32", "faces", 1, polyFaces, o.ascii, P);
                        writeDataArray(os, "Int32", "faceoffsets", 1, faceOffsets, o.ascii, P);
                    }
                    os << "      </Cells>\n";
                    writeArrays(os, "CellData", cellArrays, "", nullptr, o.ascii, P);
                    if (cellArrays.empty() && emptyDataTags) os << "      <CellData>\n      </CellData>\n";
                    writeArrays(os, "PointData", pointArrays, "", nullptr, o.ascii, P);
                    if (pointArrays.empty() && emptyDataTags) os << "      <PointData>\n      </PointData>\n";
                    os << "    </Piece>\n  </UnstructuredGrid>\n</VTKFile>\n";
                }
            }

            std::vector<std::pair<std::string, std::string>> patchFiles;
            if (o.boundary && !patchList.empty()) {
                if (!o.legacy) fs::create_directories(vtkDir / base / "boundary");
                for (label pi : patchList) {
                    const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
                    // (v2412 -legacy: VTK/<patch>/<patch>_<index>.vtk)
                    const std::string file = o.legacy ? p.name + "/" + p.name + "_" + std::to_string(index) + ".vtk"
                                                      : base + "/boundary/" + p.name + ".vtp";
                    if (o.legacy) fs::create_directories(vtkDir / p.name);
                    patchFiles.push_back({p.name, file});
                    std::cout << "    Boundary  : \"" << (fs::path(o.name) / file).string() << "\"\n";
                    // Local points in order of first appearance.
                    std::map<label, std::int32_t> local;
                    std::vector<label> global;
                    std::vector<std::int32_t> pconn, poffs;
                    for (label k = 0; k < p.size; ++k) {
                        const label f = p.start + k;
                        for (label i = 0; i < mesh.faceSize(f); ++i) {
                            const label g = mesh.face(f)[i];
                            auto [it, added] = local.emplace(g, static_cast<std::int32_t>(global.size()));
                            if (added) global.push_back(g);
                            pconn.push_back(it->second);
                        }
                        poffs.push_back(static_cast<std::int32_t>(pconn.size()));
                    }
                    std::vector<Vec3> pts;
                    for (label g : global) pts.push_back(mesh.points[static_cast<std::size_t>(g)]);
                    std::vector<VArray> cellArrays, pointArrays;
                    for (const Field& f : fields) {
                        VArray a{f.name, f.nc, {}};
                        for (label k = 0; k < p.size; ++k)
                            appendTuple(a.values, f.boundary, static_cast<std::size_t>(p.start + k - nInt), f.nc);
                        cellArrays.push_back(std::move(a));
                        if (!o.pointData) continue;
                        // Face to point: weights 1/|x_point - Cf|.
                        std::vector<double> w(global.size(), 0.0), s(global.size() * f.nc, 0.0);
                        for (label k = 0; k < p.size; ++k) {
                            const label face = p.start + k;
                            const Vec3& cf = geo.faceCentres[static_cast<std::size_t>(face)];
                            const std::size_t b = static_cast<std::size_t>(face - nInt);
                            for (std::int32_t i = k ? poffs[static_cast<std::size_t>(k - 1)] : 0;
                                 i < poffs[static_cast<std::size_t>(k)]; ++i) {
                                const std::size_t lp = static_cast<std::size_t>(pconn[static_cast<std::size_t>(i)]);
                                const double wi = 1.0 / static_cast<double>(mag(pts[lp] - cf));
                                w[lp] += wi;
                                for (int c = 0; c < f.nc; ++c) s[lp * f.nc + c] += wi * f.boundary[b * f.nc + c];
                            }
                        }
                        for (std::size_t i = 0; i < global.size(); ++i)
                            for (int c = 0; c < f.nc; ++c) s[i * f.nc + c] /= w[i];
                        VArray q{f.name, f.nc, {}};
                        for (std::size_t i = 0; i < global.size(); ++i) appendTuple(q.values, s, i, f.nc);
                        pointArrays.push_back(std::move(q));
                    }
                    if (o.legacy) {
                        LegacyWriter w(vtkDir / file, !o.ascii, 9);
                        w.header(p.name, "POLYDATA");
                        w.os() << "FIELD FieldData 1\nTimeValue 1 1 float\n";
                        w.values(std::vector<float>{static_cast<float>(td.value)});
                        w.os() << "\nPOINTS " << pts.size() << " float\n";
                        std::vector<float> xyz;
                        for (const Vec3& x : pts)
                            for (double v : {double(x.x), double(x.y), double(x.z)})
                                xyz.push_back(static_cast<float>(v));
                        w.values(xyz);
                        std::vector<std::int32_t> polys;
                        for (std::size_t k = 0; k < poffs.size(); ++k) {
                            const std::int32_t b = k ? poffs[k - 1] : 0;
                            polys.push_back(poffs[k] - b);
                            for (std::int32_t i = b; i < poffs[k]; ++i) polys.push_back(pconn[static_cast<std::size_t>(i)]);
                        }
                        w.os() << "\nPOLYGONS " << poffs.size() << ' ' << polys.size() << "\n";
                        w.values(polys);
                        auto data = [&](const char* kind, std::size_t n, const std::vector<VArray>& arrays) {
                            w.os() << "\n" << kind << ' ' << n << "\nFIELD FieldData " << arrays.size() << "\n";
                            for (const VArray& a : arrays) {
                                w.os() << a.name << ' ' << a.nc << ' ' << n << " float\n";
                                w.values(a.values);
                            }
                        };
                        if (!cellArrays.empty()) data("CELL_DATA", poffs.size(), cellArrays);
                        if (!pointArrays.empty()) data("POINT_DATA", pts.size(), pointArrays);
                        continue;
                    }
                    std::ofstream os(vtkDir / file);
                    os << "<?xml version='1.0'?>\n<!-- patch='" << p.name << "' time='" << td.name << "' index='"
                       << index
                       << "' -->\n<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' "
                          "header_type='UInt64'>\n  <PolyData>\n";
                    writeTimeValue(os, "    ", td.value, o.ascii, P);
                    os << "    <Piece NumberOfPoints='" << pts.size() << "' NumberOfPolys='" << poffs.size() << "'>\n";
                    writePoints(os, pts, o.ascii, P);
                    os << "      <Polys>\n";
                    writeDataArray(os, "Int32", "connectivity", 1, pconn, o.ascii, P);
                    writeDataArray(os, "Int32", "offsets", 1, poffs, o.ascii, P);
                    os << "      </Polys>\n";
                    writeArrays(os, "CellData", cellArrays, "", nullptr, o.ascii, P);
                    writeArrays(os, "PointData", pointArrays, "", nullptr, o.ascii, P);
                    os << "    </Piece>\n  </PolyData>\n</VTKFile>\n";
                }
                if (!o.legacy) {
                    std::vector<std::pair<std::string, std::string>> inner;
                    for (const auto& [n, f] : patchFiles) inner.push_back({n, f.substr(base.size() + 1)});
                    writeVtm(vtkDir / base / "boundary.vtm", vtmTime, td.value, "", inner, P);
                }
            }
            if (!o.legacy) writeVtm(vtkDir / (base + ".vtm"), vtmTime, td.value, internalFile, patchFiles, P);

            // (v2412 -legacy names each file "_<index>" in its series.)
            const std::string entry = o.legacy ? "_" + std::to_string(index) : base + ".vtm";
            series.erase(
                std::remove_if(series.begin(), series.end(), [&](const auto& e) { return e.second == entry; }),
                series.end());
            series.push_back({vtmTime, entry});
            std::sort(series.begin(), series.end(),
                      [](const auto& a, const auto& b) { return std::stod(a.first) < std::stod(b.first); });
            // (The legacy series lists the internal files only.)
            if (!o.legacy || o.internal) {
                std::ofstream ss(vtkDir / (caseName + (o.legacy ? ".vtk.series" : ".vtm.series")));
                ss << "{\n  \"file-series-version\" : \"1.0\",\n  \"files\" : [\n";
                for (std::size_t i = 0; i < series.size(); ++i) {
                    ss << "    { \"name\" : \"" << series[i].second << "\", \"time\" : " << series[i].first
                       << " }" << (i + 1 < series.size() ? "," : "") << "\n";
                }
                ss << "  ]\n}\n";
            }
            if (esiMem)
                std::cout << "Wrote in 0 s, " << memKb() << " kB\n";
            else
                std::cout << "\n";
        }
        if (esiMem)
            std::cout << "\nEnd: 0 s, " << memKb() << " kB (peak)\n\n";
        else
            std::cout << "End\n";
        if (par) {
            std::cout << (esiMem ? "" : "\n") << "Finalising parallel run\n";
            par13() = Par13{};
        }
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamToVTK):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities

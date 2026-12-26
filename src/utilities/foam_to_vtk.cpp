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

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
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

struct Options {
    std::string caseDir = ".";
    bool ascii = false, internal = true, boundary = true, pointData = true, overwrite = false;
    bool latest = false, noZero = false;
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

int runFoamToVTK(const std::vector<std::string>& argv) {
    Options o;
    try {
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
                             "                      [-overwrite]\n"
                             "Write the mesh and volume fields of each time as VTK XML files (VTK/), as\n"
                             "OpenFOAM's foamToVTK does.\n";
                return 0;
            } else if (s == "-legacy" || s == "-poly-decomp" || s == "-one-boundary" || s == "-surfaceFields" ||
                       s == "-faceZones" || s == "-cellSet" || s == "-cellZone" || s == "-faceSet" ||
                       s == "-pointSet" || s == "-region" || s == "-regions" || s == "-allRegions" ||
                       s == "-with-ids" || s == "-with-point-ids" || s == "-nearCellValue" || s == "-parallel" ||
                       s == "-constant" || s == "-finiteAreaFields" || s == "-processor-fields") {
                io::refuse("foamToVTK", s + " is not supported yet");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela foamToVTK -help)");
            }
        }

        const io::ControlDict control = io::readControlDict(o.caseDir);
        if (!o.fields.empty() && !io::foundationDialect() && io::esiVersion() >= 2412) {
            std::cout << "Including fields (";
            for (std::size_t k = 0; k < o.fields.size(); ++k) std::cout << (k ? " " : "") << o.fields[k];
            std::cout << ")\n\n";
        }
        const int P = control.writePrecision;
        std::vector<io::TimeDir> all = io::listTimes(o.caseDir);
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
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(o.caseDir), &extras);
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
            std::ifstream in(vtkDir / (caseName + ".vtm.series"));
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
            const fs::path tdir = fs::path(o.caseDir) / td.name;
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
                    const io::FieldData fd =
                        io::readField((tdir / name).string(), &extras.patches, &sizes, mesh.nCells);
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
                    fields.push_back(std::move(f));
                }
            }

            fs::create_directories(vtkDir / base);
            // v2412 selects 'constant' as time 0 when there are no time directories:
            // the .vtm files and the series name the time by its value.
            const std::string vtmTime = td.name == "constant" ? std::string("0") : td.name;
            // v2412 always opens CellData and PointData, even with no fields.
            const bool emptyDataTags = !io::foundationDialect() && io::esiVersion() >= 2412;
            std::string internalFile;
            if (o.internal) {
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
                std::vector<VArray> cellArrays, pointArrays;
                for (const Field& f : fields) {
                    VArray a{f.name, f.nc, {}};
                    for (std::size_t c = 0; c < static_cast<std::size_t>(nCells); ++c)
                        appendTuple(a.values, f.cells, c, f.nc);
                    cellArrays.push_back(std::move(a));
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
                writeArrays(os, "CellData", cellArrays, "", nullptr, o.ascii, P);
                if (cellArrays.empty() && emptyDataTags) os << "      <CellData>\n      </CellData>\n";
                writeArrays(os, "PointData", pointArrays, "", nullptr, o.ascii, P);
                if (pointArrays.empty() && emptyDataTags) os << "      <PointData>\n      </PointData>\n";
                os << "    </Piece>\n  </UnstructuredGrid>\n</VTKFile>\n";
            }

            std::vector<std::pair<std::string, std::string>> patchFiles;
            if (o.boundary && !patchList.empty()) {
                fs::create_directories(vtkDir / base / "boundary");
                for (label pi : patchList) {
                    const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
                    const std::string file = base + "/boundary/" + p.name + ".vtp";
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
                std::vector<std::pair<std::string, std::string>> inner;
                for (const auto& [n, f] : patchFiles) inner.push_back({n, f.substr(base.size() + 1)});
                writeVtm(vtkDir / base / "boundary.vtm", vtmTime, td.value, "", inner, P);
            }
            writeVtm(vtkDir / (base + ".vtm"), vtmTime, td.value, internalFile, patchFiles, P);

            series.erase(
                std::remove_if(series.begin(), series.end(), [&](const auto& e) { return e.second == base + ".vtm"; }),
                series.end());
            series.push_back({vtmTime, base + ".vtm"});
            std::sort(series.begin(), series.end(),
                      [](const auto& a, const auto& b) { return std::stod(a.first) < std::stod(b.first); });
            std::ofstream ss(vtkDir / (caseName + ".vtm.series"));
            ss << "{\n  \"file-series-version\" : \"1.0\",\n  \"files\" : [\n";
            for (std::size_t i = 0; i < series.size(); ++i) {
                ss << "    { \"name\" : \"" << series[i].second << "\", \"time\" : " << series[i].first << " }"
                   << (i + 1 < series.size() ? "," : "") << "\n";
            }
            ss << "  ]\n}\n";
            if (esiMem)
                std::cout << "Wrote in 0 s, " << memKb() << " kB\n";
            else
                std::cout << "\n";
        }
        if (esiMem)
            std::cout << "\nEnd: 0 s, " << memKb() << " kB (peak)\n\n";
        else
            std::cout << "End\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamToVTK):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities

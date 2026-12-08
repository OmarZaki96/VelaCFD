// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela mapFields <source case> -consistent`: OpenFOAM v1912's mapFields
// utility (mesh-to-mesh mapping of the volume fields of one time), matched
// black-box:
//  - source time: -sourceTime, else the source case's start time; target
//    time: the target case's start time. Only volume fields are mapped.
//  - cells: each target cell centre is located in a source cell (the cell
//    that contains it; centres outside the source mesh keep the target's
//    value). mapNearest takes that cell's value; interpolate (the default)
//    the inverse-distance weighted mean (weights 1/|C - x|) of the cell and
//    its face neighbours; cellPointInterpolate the cellPoint
//    interpolation (cell value and inverse-distance point values on the
//    cell's tetrahedra).
//  - patches with the same name: each target face takes the value of the
//    source patch face nearest to its centre (distance to the face, not to
//    its centre). Every patch type that has a value is mapped (fixedValue
//    included); types without one stay as they are. A source patch without
//    a value (zeroGradient) supplies its owner cell values, noSlip zero.
//  - a field the target time lacks is created with the source's patch
//    types.
#include "vela/utilities/map_fields.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <regex>
#include <stdexcept>

#include "../functionObjects/point_interpolation.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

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

// Volume fields of a time directory: name -> class.
std::map<std::string, std::string> volFieldsIn(const fs::path& dir) {
    std::map<std::string, std::string> out;
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(dir, ec)) {
        if (!e.is_regular_file(ec)) continue;
        std::string name = e.path().filename().string();
        if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
        if (name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0) continue;
        const std::string cls = fileClass(dir / name);
        if (cls.rfind("vol", 0) == 0 && io::fieldComponents(cls) > 0) out[name] = cls;
    }
    return out;
}

struct MeshData {
    PolyMesh mesh;
    io::MeshExtras extras;
    MeshGeometry geo;
    std::vector<label> sizes;
};

MeshData readMesh(const std::string& caseDir) {
    MeshData m;
    m.mesh = io::readPolyMesh(io::polyMeshDir(caseDir), &m.extras);
    m.geo = computeGeometry(m.mesh);
    for (const auto& p : m.mesh.patches) m.sizes.push_back(p.size);
    return m;
}

// Locates points in the cells of a mesh: a cell contains x when x is on the
// inner side of (or on) every face plane. Cells are binned by bounding box.
class CellLocator {
public:
    explicit CellLocator(const MeshData& m) : m_(m) {
        const PolyMesh& mesh = m.mesh;
        const label nCells = mesh.nCells;
        cellFaces_.assign(static_cast<std::size_t>(nCells), {});
        for (label f = 0; f < mesh.nFaces(); ++f) {
            cellFaces_[mesh.owner[f]].push_back(f);
            if (f < mesh.nInternalFaces()) cellFaces_[mesh.neighbour[f]].push_back(f);
        }
        const scalar big = std::numeric_limits<scalar>::max();
        lo_ = {big, big, big};
        hi_ = {-big, -big, -big};
        for (const Vec3& p : mesh.points) {
            lo_ = {std::min(lo_.x, p.x), std::min(lo_.y, p.y), std::min(lo_.z, p.z)};
            hi_ = {std::max(hi_.x, p.x), std::max(hi_.y, p.y), std::max(hi_.z, p.z)};
        }
        const double span = std::max({double(hi_.x - lo_.x), double(hi_.y - lo_.y), double(hi_.z - lo_.z), 1e-300});
        const Vec3 ext = hi_ - lo_;
        tol_ = 1e-12 * span;
        const double cellsPerBin = 8.0;
        const double binSize =
            std::cbrt(std::max<double>(ext.x, span * 1e-3) * std::max<double>(ext.y, span * 1e-3) *
                      std::max<double>(ext.z, span * 1e-3) * cellsPerBin / std::max<label>(nCells, 1));
        auto nb = [&](double e) { return std::max(1, std::min(256, static_cast<int>(std::ceil(e / binSize)))); };
        n_ = {nb(ext.x), nb(ext.y), nb(ext.z)};
        bins_.assign(static_cast<std::size_t>(n_[0]) * n_[1] * n_[2], {});
        for (label c = 0; c < nCells; ++c) {
            Vec3 clo{big, big, big}, chi{-big, -big, -big};
            for (label f : cellFaces_[c]) {
                const label* v = mesh.face(f);
                for (label k = 0; k < mesh.faceSize(f); ++k) {
                    const Vec3& p = mesh.points[v[k]];
                    clo = {std::min(clo.x, p.x), std::min(clo.y, p.y), std::min(clo.z, p.z)};
                    chi = {std::max(chi.x, p.x), std::max(chi.y, p.y), std::max(chi.z, p.z)};
                }
            }
            const auto a = bin(clo), b = bin(chi);
            for (int i = a[0]; i <= b[0]; ++i)
                for (int j = a[1]; j <= b[1]; ++j)
                    for (int k = a[2]; k <= b[2]; ++k) bins_[index(i, j, k)].push_back(c);
        }
    }

    // Lowest-numbered cell containing x, or -1.
    label find(const Vec3& x) const {
        const double tol = 1e-10 * static_cast<double>(std::max({hi_.x - lo_.x, hi_.y - lo_.y, hi_.z - lo_.z}));
        if (x.x < lo_.x - tol || x.y < lo_.y - tol || x.z < lo_.z - tol || x.x > hi_.x + tol || x.y > hi_.y + tol ||
            x.z > hi_.z + tol)
            return -1;
        // As OpenFOAM's findCell: the cell with the nearest centre if it
        // contains x, else the first cell that does. Where x lies on a face
        // and both centres are at the same distance (uniform meshes),
        // round-off decides, so the cell can differ from OpenFOAM's.
        const auto b = bin(x);
        const auto& cand = bins_[index(b[0], b[1], b[2])];
        label nearest = -1;
        double best = std::numeric_limits<double>::max();
        for (label c : cand) {
            const double d = magSqr(m_.geo.cellCentres[c] - x);
            if (d < best) {
                best = d;
                nearest = c;
            }
        }
        if (nearest >= 0 && inside(x, nearest)) return nearest;
        for (label c : cand)
            if (inside(x, c)) return c;
        return -1;
    }

    const std::vector<label>& faces(label c) const { return cellFaces_[c]; }

private:
    bool inside(const Vec3& x, label c) const {
        const PolyMesh& mesh = m_.mesh;
        for (label f : cellFaces_[c]) {
            Vec3 s = m_.geo.faceAreas[f];
            if (mesh.owner[f] != c) s = -s;
            // Points on a face (up to round-off) are inside both cells.
            if (dot(x - m_.geo.faceCentres[f], s) > tol_ * mag(s)) return false;
        }
        return true;
    }
    std::array<int, 3> bin(const Vec3& x) const {
        auto one = [](double v, double lo, double hi, int n) {
            if (hi <= lo) return 0;
            const int i = static_cast<int>((v - lo) / (hi - lo) * n);
            return std::max(0, std::min(n - 1, i));
        };
        return {one(x.x, lo_.x, hi_.x, n_[0]), one(x.y, lo_.y, hi_.y, n_[1]), one(x.z, lo_.z, hi_.z, n_[2])};
    }
    std::size_t index(int i, int j, int k) const { return (static_cast<std::size_t>(k) * n_[1] + j) * n_[0] + i; }

    const MeshData& m_;
    std::vector<std::vector<label>> cellFaces_;
    Vec3 lo_, hi_;
    double tol_ = 0;
    std::array<int, 3> n_{1, 1, 1};
    std::vector<std::vector<label>> bins_;
};

// Squared distance from x to the triangle (a, b, c).
double triDistSqr(const Vec3& x, const Vec3& a, const Vec3& b, const Vec3& c) {
    const Vec3 ab = b - a, ac = c - a, ap = x - a;
    const double d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return magSqr(x - a);
    const Vec3 bp = x - b;
    const double d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return magSqr(x - b);
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return magSqr(x - (a + ab * (d1 / (d1 - d3))));
    const Vec3 cp = x - c;
    const double d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return magSqr(x - c);
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return magSqr(x - (a + ac * (d2 / (d2 - d6))));
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0)
        return magSqr(x - (b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)))));
    const double den = 1.0 / (va + vb + vc);
    return magSqr(x - (a + ab * (vb * den) + ac * (vc * den)));
}

// Squared distance from x to face f (fan of triangles about its centre).
double faceDistSqr(const MeshData& m, label f, const Vec3& x) {
    const label* v = m.mesh.face(f);
    const label n = m.mesh.faceSize(f);
    const Vec3& c = m.geo.faceCentres[f];
    double best = std::numeric_limits<double>::max();
    for (label k = 0; k < n; ++k)
        best = std::min(best, triDistSqr(x, c, m.mesh.points[v[k]], m.mesh.points[v[(k + 1) % n]]));
    return best;
}

// Boundary values of a source field (one tuple per boundary face): the
// patch value, else the owner cell value (zeroGradient and the like),
// noSlip zero.
std::vector<double> boundaryValues(const MeshData& s, const io::FieldData& f, const std::vector<double>& cells) {
    const int nc = f.nComponents;
    const label nInt = s.mesh.nInternalFaces();
    std::vector<double> out(static_cast<std::size_t>(s.mesh.nBoundaryFaces()) * nc, 0.0);
    for (std::size_t q = 0; q < s.mesh.patches.size(); ++q) {
        const Patch& p = s.mesh.patches[q];
        const io::PatchFieldData& pd = f.patches[q];
        const auto n = static_cast<std::size_t>(p.size);
        std::vector<double> v;
        if (pd.hasValue && pd.type != "empty") v = f.patchValues(q, n);
        for (label i = 0; i < p.size; ++i) {
            const label face = p.start + i;
            for (int k = 0; k < nc; ++k) {
                double x;
                if (!v.empty())
                    x = v[i * nc + k];
                else if (pd.type == "noSlip")
                    x = 0;
                else
                    x = cells[static_cast<std::size_t>(s.mesh.owner[face]) * nc + k];
                out[static_cast<std::size_t>(face - nInt) * nc + k] = x;
            }
        }
    }
    return out;
}

struct Args {
    std::string caseDir = ".", source, sourceTime, method = "interpolate";
    bool consistent = false;
};

}  // namespace

int runMapFields(const std::vector<std::string>& argv) {
    Args a;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case")
                a.caseDir = value();
            else if (s == "-consistent")
                a.consistent = true;
            else if (s == "-mapMethod")
                a.method = value();
            else if (s == "-sourceTime")
                a.sourceTime = value();
            else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela mapFields <source case> -consistent [-case <dir>]\n"
                             "                       [-sourceTime <time|latestTime>]\n"
                             "                       [-mapMethod interpolate|mapNearest|cellPointInterpolate]\n"
                             "Map the volume fields of the source case's time onto the target case's start\n"
                             "time (same geometry and patch names, any mesh).\n";
                return 0;
            } else if (s == "-subtract" || s == "-parallelSource" || s == "-parallelTarget" || s == "-sourceRegion" ||
                       s == "-targetRegion" || s == "-sourceDecomposeParDict" || s == "-targetDecomposeParDict") {
                io::refuse("mapFields", s + " is not supported yet");
            } else if (!s.empty() && s[0] == '-') {
                throw std::runtime_error("unknown option " + s + " (vela mapFields -help)");
            } else if (a.source.empty()) {
                a.source = s;
            } else {
                throw std::runtime_error("unexpected argument " + s);
            }
        }
        if (a.source.empty()) throw std::runtime_error("vela mapFields: no source case given (vela mapFields -help)");
        if (a.method != "interpolate" && a.method != "mapNearest" && a.method != "cellPointInterpolate")
            throw std::runtime_error("Unknown mapMethod " + a.method +
                                     ". Valid options are: mapNearest, interpolate and cellPointInterpolate");
        // A relative source case is relative to the target case, as in OpenFOAM.
        fs::path src(a.source);
        if (src.is_relative()) src = fs::path(a.caseDir) / src;
        if (!a.consistent) {
            io::refuse("mapFields",
                       "mapping without -consistent (system/mapFieldsDict patchMap and cuttingPatches) is not "
                       "supported yet; pass -consistent when the source and target have the same patches");
        }

        const io::ControlDict srcControl = io::readControlDict(src.string());
        const io::ControlDict tgtControl = io::readControlDict(a.caseDir);
        std::string sTime;
        if (a.sourceTime.empty()) {
            sTime = io::startTimeDir(src.string(), srcControl).name;
        } else if (a.sourceTime == "latestTime") {
            const auto all = io::listTimes(src.string());
            if (all.empty()) throw std::runtime_error(src.string() + ": no time directories");
            sTime = all.back().name;
        } else {
            const double v = std::stod(a.sourceTime);
            for (const auto& t : io::listTimes(src.string()))
                if (std::abs(t.value - v) <= 1e-12 * std::max(1.0, std::abs(v))) sTime = t.name;
            if (sTime.empty()) throw std::runtime_error(src.string() + ": no time " + a.sourceTime);
        }
        const std::string tTime = io::startTimeDir(a.caseDir, tgtControl).name;
        std::cout << "Source: " << src.string() << "\nTarget: " << a.caseDir << "\n\nSource time: " << sTime
                  << "\nTarget time: " << tTime << "\nCreate meshes\n\n";
        const MeshData S = readMesh(src.string());
        const MeshData T = readMesh(a.caseDir);
        std::cout << "Source mesh size: " << S.mesh.nCells << "\tTarget mesh size: " << T.mesh.nCells << "\n\n";
        std::cout << "Consistently creating and mapping fields for time " << sTime << "\n\n";

        // Addressing: containing source cell of each target cell centre.
        const CellLocator locate(S);
        std::vector<label> cellOf(static_cast<std::size_t>(T.mesh.nCells));
        for (label c = 0; c < T.mesh.nCells; ++c) cellOf[c] = locate.find(T.geo.cellCentres[c]);
        std::unique_ptr<functionObjects::CellPointInterpolation> cellPoint;
        std::vector<functionObjects::CellPointInterpolation::Weights> cpw;
        if (a.method == "cellPointInterpolate") {
            cellPoint = std::make_unique<functionObjects::CellPointInterpolation>(S.mesh);
            for (label c = 0; c < T.mesh.nCells; ++c)
                cpw.push_back(cellOf[c] >= 0 ? cellPoint->weights(T.geo.cellCentres[c], cellOf[c])
                                             : functionObjects::CellPointInterpolation::Weights{});
        }
        // Patch addressing: nearest source face of the same-named patch.
        std::vector<std::vector<label>> faceOf(T.mesh.patches.size());
        std::vector<label> srcPatch(T.mesh.patches.size(), -1);
        for (std::size_t q = 0; q < T.mesh.patches.size(); ++q) {
            const Patch& tp = T.mesh.patches[q];
            for (std::size_t r = 0; r < S.mesh.patches.size(); ++r)
                if (S.mesh.patches[r].name == tp.name) srcPatch[q] = static_cast<label>(r);
            if (srcPatch[q] < 0 || tp.type == "empty") continue;
            const Patch& sp = S.mesh.patches[srcPatch[q]];
            if (sp.size == 0) continue;
            for (label i = 0; i < tp.size; ++i) {
                const Vec3& x = T.geo.faceCentres[tp.start + i];
                label best = sp.start;
                double bd = std::numeric_limits<double>::max();
                for (label j = 0; j < sp.size; ++j) {
                    const double d = faceDistSqr(S, sp.start + j, x);
                    if (d < bd) {
                        bd = d;
                        best = sp.start + j;
                    }
                }
                faceOf[q].push_back(best);
            }
        }

        const io::WriteOptions opts = tgtControl.writeOptions();
        const fs::path sdir = src / sTime, tdir = fs::path(a.caseDir) / tTime;
        std::error_code ec;
        fs::create_directories(tdir, ec);
        const label sInt = S.mesh.nInternalFaces();
        for (const auto& [name, cls] : volFieldsIn(sdir)) {
            const io::FieldData sf = io::readField((sdir / name).string(), &S.extras.patches, &S.sizes, S.mesh.nCells);
            const int nc = sf.nComponents;
            const auto sc = sf.internalValues(static_cast<std::size_t>(S.mesh.nCells));
            const auto sb = boundaryValues(S, sf, sc);
            const bool haveTarget =
                io::fileExists((tdir / name).string()) || io::fileExists((tdir / name).string() + ".gz");
            io::FieldData tf;
            if (haveTarget) {
                tf = io::readField((tdir / name).string(), &T.extras.patches, &T.sizes, T.mesh.nCells);
                if (tf.className != sf.className)
                    throw std::runtime_error((tdir / name).string() + ": class " + tf.className + ", source has " +
                                             sf.className);
            } else {
                // A new field with the source's patch types.
                tf.name = sf.name;
                tf.className = sf.className;
                tf.nComponents = nc;
                tf.dimensions = sf.dimensions;
                tf.extra = sf.extra;
                tf.internal.assign(static_cast<std::size_t>(nc), 0.0);
                for (std::size_t q = 0; q < T.mesh.patches.size(); ++q) {
                    io::PatchFieldData pd;
                    pd.name = T.mesh.patches[q].name;
                    if (srcPatch[q] >= 0) {
                        const auto& sp = sf.patches[srcPatch[q]];
                        pd.type = sp.type;
                        pd.dict = sp.dict;
                        pd.hasValue = sp.hasValue;
                    } else {
                        pd.type = T.mesh.patches[q].type == "empty" ? "empty" : "calculated";
                        pd.dict.setText("type", pd.type);
                        pd.hasValue = pd.type != "empty";
                    }
                    pd.value.assign(static_cast<std::size_t>(nc), 0.0);
                    tf.patches.push_back(std::move(pd));
                }
            }
            std::vector<double> cells = tf.internalValues(static_cast<std::size_t>(T.mesh.nCells));
            std::vector<double> pointVals;
            if (cellPoint) {
                // Component by component.
                pointVals.assign(static_cast<std::size_t>(S.mesh.nPoints()) * nc, 0.0);
                std::vector<scalar> cv(static_cast<std::size_t>(S.mesh.nCells)), bv(sb.size() / nc);
                for (int k = 0; k < nc; ++k) {
                    for (std::size_t i = 0; i < cv.size(); ++i) cv[i] = static_cast<scalar>(sc[i * nc + k]);
                    for (std::size_t i = 0; i < bv.size(); ++i) bv[i] = static_cast<scalar>(sb[i * nc + k]);
                    const auto pv = cellPoint->pointValues(cv, bv);
                    for (std::size_t i = 0; i < pv.size(); ++i) pointVals[i * nc + k] = pv[i];
                }
            }
            for (label c = 0; c < T.mesh.nCells; ++c) {
                const label s = cellOf[c];
                if (s < 0) continue;
                const Vec3& x = T.geo.cellCentres[c];
                for (int k = 0; k < nc; ++k) {
                    double v = sc[static_cast<std::size_t>(s) * nc + k];
                    if (a.method == "interpolate") {
                        double d = mag(S.geo.cellCentres[s] - x);
                        // A centre closer than 1e-5 (absolute, in metres) is a direct
                        // hit and takes that cell's value, as v1912.
                        if (d >= 1e-5) {
                            // Normalised weights first, then the weighted sum (OpenFOAM's
                            // order, so uniform fields stay uniform only where it does).
                            std::vector<label> nbrs{s};
                            std::vector<double> w{1 / d};
                            bool exact = false;
                            for (label f : locate.faces(s)) {
                                if (f >= sInt) continue;
                                const label n = S.mesh.owner[f] == s ? S.mesh.neighbour[f] : S.mesh.owner[f];
                                const double dn = mag(S.geo.cellCentres[n] - x);
                                if (dn < 1e-5) {
                                    v = sc[static_cast<std::size_t>(n) * nc + k];
                                    exact = true;
                                    break;
                                }
                                nbrs.push_back(n);
                                w.push_back(1 / dn);
                            }
                            if (!exact) {
                                double sw = 0;
                                for (double wi : w) sw += wi;
                                v = 0;
                                for (std::size_t i = 0; i < w.size(); ++i)
                                    v += (w[i] / sw) * sc[static_cast<std::size_t>(nbrs[i]) * nc + k];
                            }
                        }
                    } else if (a.method == "cellPointInterpolate") {
                        const auto& w = cpw[c];
                        v = w.w[0] * sc[static_cast<std::size_t>(s) * nc + k] +
                            w.w[1] * pointVals[static_cast<std::size_t>(w.p[0]) * nc + k] +
                            w.w[2] * pointVals[static_cast<std::size_t>(w.p[1]) * nc + k] +
                            w.w[3] * pointVals[static_cast<std::size_t>(w.p[2]) * nc + k];
                    }
                    cells[static_cast<std::size_t>(c) * nc + k] = v;
                }
            }
            tf.internal = std::move(cells);
            tf.internalUniform = false;
            for (std::size_t q = 0; q < T.mesh.patches.size(); ++q) {
                io::PatchFieldData& pd = tf.patches[q];
                if (!pd.hasValue || faceOf[q].empty()) continue;
                pd.value.clear();
                for (label sfc : faceOf[q])
                    for (int k = 0; k < nc; ++k) pd.value.push_back(sb[static_cast<std::size_t>(sfc - sInt) * nc + k]);
                pd.valueUniform = false;
            }
            std::cout << "    interpolating " << name << "\n";
            io::writeField((tdir / name).string(), tf, tTime, opts);
        }
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela mapFields):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities

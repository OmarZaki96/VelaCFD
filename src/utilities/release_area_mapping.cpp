// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela releaseAreaMapping` (OpenFOAM v1912 avalanche module): sets the
// release areas of an avalanche simulation in finite-area fields.
// constant/releaseArea lists `fields ( <name> { default <dimensioned>;
// regions ( <region> { type ...; } ... ); } ... )`. Each field is read from
// the start time (its boundary is kept as read), its internal values set to
// `default` when given, then each region in turn sets the faces whose centre
// it covers:
//   - polygon: faces whose centre (x, y) is not outside the polygon
//     `vertices` + `offset` (Hormann-Agathos point-in-polygon test with
//     points on the boundary counted inside; tolerance 0.001 of the shortest
//     polygon edge) get `value`, times (n & (0 0 -1)) with projectToNormal;
//   - polygonlinear: the same faces get valueAtZero + dfdx (x - x0) +
//     dfdy (y - y0) + dfdz (z - z0), times the same projection;
//   - sphere: faces whose centre lies within r of `center` get the depth of
//     the sphere below the surface along the face normal, times `scale`.
// The area field is written back, and a volume field of the capitalised
// name (zero inside, the area values on the area-mesh patch).

#include "vela/utilities/release_area_mapping.hpp"

#include <cctype>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <utility>

#include "field_files.hpp"
#include "vela/fa/fa_io.hpp"
#include "vela/fa/fa_mesh.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "releaseAreaMapping";

// fa::P3 is a std::array: its operators are not found by argument lookup.
using fa::operator-;

// A list of `name { ... }` entries.
std::vector<std::pair<std::string, io::Dictionary>> namedDicts(const io::TokenList& t, const std::string& where,
                                                               const char* what) {
    std::vector<std::pair<std::string, io::Dictionary>> r;
    std::size_t i = 0;
    if (i < t.size() && t[i].isLabel()) ++i;
    if (i >= t.size() || !t[i].isPunct('(')) throw std::runtime_error(where + ": expected a list of entries");
    for (++i; i < t.size() && !t[i].isPunct(')');) {
        if (!t[i].isStringOrWord()) throw std::runtime_error(where + ": expected an entry name");
        const std::string name = t[i++].text;
        if (i >= t.size() || !t[i].isPunct('{'))
            throw std::runtime_error("Entry " + name + " in " + what + " section is not a valid dictionary.");
        std::string body;
        int depth = 1;
        for (++i; i < t.size(); ++i) {
            if (t[i].isPunct('{')) ++depth;
            if (t[i].isPunct('}') && --depth == 0) break;
            body += t[i].toString() + " ";
        }
        ++i;
        r.emplace_back(name, io::parseDictionary(body, where + "/" + name));
    }
    return r;
}

// Hormann & Agathos (2001), "The point in polygon problem for arbitrary
// polygons", algorithm 7 (boundary-aware winding number), with every
// comparison made within eps = distTol * shortest edge length.
class PointInPolygon {
public:
    enum Result { Outside, Inside, OnVertex, OnEdge };

    PointInPolygon(std::vector<std::array<double, 2>> p, double distTol) : P_(std::move(p)) {
        double minDist2 = 1e15;  // GREAT
        const std::size_t n = P_.size();
        for (std::size_t i = 0; i < n; ++i) {
            const auto& a = P_[(i + n - 1) % n];
            const auto& b = P_[i];
            const double d2 = (b[1] - a[1]) * (b[1] - a[1]) + (b[0] - a[0]) * (b[0] - a[0]);
            if (d2 < minDist2) minDist2 = d2;
        }
        eps_ = distTol * std::sqrt(minDist2);
    }

    Result classify(double rx, double ry) const {
        const std::size_t n = P_.size();
        if (n == 0) return Outside;
        const double detTol = 8.0 * eps_ * eps_;
        auto eq = [&](double a, double b) { return a <= b + eps_ && a >= b - eps_; };
        auto gt = [&](double a, double b) { return a > b + eps_; };
        auto lt = [&](double a, double b) { return a < b - eps_; };
        auto ge = [&](double a, double b) { return a >= b - eps_; };
        if (eq(P_[n - 1][1], ry) && eq(P_[n - 1][0], rx)) return OnVertex;
        long w = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const auto& a = P_[(i + n - 1) % n];  // previous vertex
            const auto& b = P_[i];
            if (eq(b[1], ry)) {
                if (eq(b[0], rx)) return OnVertex;
                if (eq(a[1], ry) && (gt(b[0], rx) == lt(a[0], rx))) return OnEdge;
            }
            if (lt(a[1], ry) == lt(b[1], ry)) continue;  // no crossing
            auto crossing = [&](bool& onEdge) {
                const double det = (a[0] - rx) * (b[1] - ry) - (b[0] - rx) * (a[1] - ry);
                if (std::fabs(det) < detTol) {
                    onEdge = true;
                    return;
                }
                if ((det > 0.0) == gt(b[1], a[1])) w += gt(b[1], a[1]) ? 1 : -1;
            };
            bool onEdge = false;
            if (ge(a[0], rx)) {
                if (gt(b[0], rx))
                    w += gt(b[1], a[1]) ? 1 : -1;
                else
                    crossing(onEdge);
            } else if (gt(b[0], rx)) {
                crossing(onEdge);
            }
            if (onEdge) return OnEdge;
        }
        return w != 0 ? Inside : Outside;
    }

private:
    std::vector<std::array<double, 2>> P_;
    double eps_ = 0;
};

std::vector<fa::P3> readVectorList(const io::Dictionary& d, const std::string& key) {
    return d.get<std::vector<fa::P3>>(key);
}

}  // namespace

int runReleaseAreaMapping(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case") {
                if (i + 1 >= argv.size()) throw std::runtime_error("-case needs a value");
                caseDir = argv[++i];
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela releaseAreaMapping [-case <dir>]\n"
                             "Set the release areas of constant/releaseArea in finite-area fields (OpenFOAM's\n"
                             "avalanche module).\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela releaseAreaMapping -help)");
            }
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        const io::TimeDir t0 = io::startTimeDir(caseDir, control);
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create mesh for time = " << t0.name << "\n\n";
        // The internal faces of a slopeMesh mesh are not sorted by owner
        // (OpenFOAM accepts it; nothing here needs the volume addressing).
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir), nullptr, false);
        const fa::FaMesh aMesh = fa::FaMesh::read(caseDir);
        if (aMesh.hasProcessorPatches()) io::refuse(kTool, "decomposed cases");

        const std::string dictPath = (fs::path(caseDir) / "constant" / "releaseArea").string();
        io::ParseOptions po;
        po.caseDir = caseDir;
        static io::Dictionary releaseArea;
        releaseArea = io::readDictionary(dictPath, po);
        io::notices().watch(releaseArea, dictPath);

        const auto fields = namedDicts(releaseArea.lookupStream("fields"), dictPath + "/fields", "fields");
        const std::size_t nf = static_cast<std::size_t>(aMesh.nFaces());
        for (const auto& [fieldName, fieldsDict] : fields) {
            std::cout << "Reading field " << fieldName << "\n";
            fa::AreaField<double> f = fa::readAreaField<double>(caseDir, t0.name, fieldName, aMesh);
            if (fieldsDict.found("default")) {
                std::cout << "Setting field " << fieldName << " to default value\n";
                const double v = fa::readDimensionedDouble(fieldsDict, "default");
                if (v > -1e99) f.internal.assign(nf, v);
            }
            std::string cap = fieldName;
            cap[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(cap[0])));
            std::cout << "Creating field \"" << cap << "\"\n";
            std::cout << "Reading regions\n";
            const auto regions =
                namedDicts(fieldsDict.lookupStream("regions"), dictPath + "/" + fieldName + "/regions", "boundary");
            for (const auto& [regionName, areaDict] : regions) {
                std::cout << "processing region " << regionName << "\n";
                const std::string type = areaDict.get<std::string>("type");
                if (type == "polygon" || type == "polygonlinear") {
                    const fa::P3 offset = areaDict.get<fa::P3>("offset");
                    const std::vector<fa::P3> vertices = readVectorList(areaDict, "vertices");
                    const bool linear = type == "polygonlinear";
                    const double finit = areaDict.get<double>(linear ? "valueAtZero" : "value");
                    double x0 = 0, y0 = 0, z0 = 0, fx = 0, fy = 0, fz = 0;
                    if (linear) {
                        x0 = areaDict.getOrDefault<double>("x0", 0);
                        y0 = areaDict.getOrDefault<double>("y0", 0);
                        z0 = areaDict.getOrDefault<double>("z0", 0);
                        fx = areaDict.getOrDefault<double>("dfdx", 0);
                        fy = areaDict.getOrDefault<double>("dfdy", 0);
                        fz = areaDict.getOrDefault<double>("dfdz", 0);
                    }
                    const bool projectNormal = areaDict.getOrDefault<bool>("projectToNormal", false);
                    if (linear)
                        std::cout << "linear function with\n"
                                  << "     x0 = " << x0 << ", dfdx = " << fx << "\n"
                                  << "     y0 = " << y0 << ", dfdy = " << fy << "\n"
                                  << "     z0 = " << z0 << ", dfdz = " << fz << "\n";
                    std::vector<std::array<double, 2>> pts;
                    for (const fa::P3& v : vertices) pts.push_back({v[0] + offset[0], v[1] + offset[1]});
                    const PointInPolygon polygon(pts, 0.001);
                    for (std::size_t i = 0; i < nf; ++i) {
                        const fa::P3& c = aMesh.Cf[i];
                        if (polygon.classify(c[0], c[1]) == PointInPolygon::Outside) continue;
                        // projection = n & (0 0 -1) with projectToNormal, else 1.
                        const double proj = projectNormal ? fa::dot(aMesh.Nf[i], fa::P3{0, 0, -1}) : 1.0;
                        f.internal[i] = linear ? (finit + fx * (c[0] - x0) + fy * (c[1] - y0) + fz * (c[2] - z0)) * proj
                                               : finit * proj;
                    }
                } else if (type == "sphere") {
                    const fa::P3 center = areaDict.get<fa::P3>("center");
                    const double rad = areaDict.get<double>("r");
                    const double scale = areaDict.getOrDefault<double>("scale", 1.0);
                    for (std::size_t i = 0; i < nf; ++i) {
                        const fa::P3 d = aMesh.Cf[i] - center;
                        const double magD = fa::mag(d);
                        if (magD < rad) {
                            const fa::P3 mn = -aMesh.Nf[i];
                            const double cy = fa::dot(mn, d);
                            const double cx = std::sqrt(magD * magD - cy * cy);
                            f.internal[i] = scale * (std::sqrt(rad * rad - cx * cx) - cy);
                        }
                    }
                } else {
                    // OpenFOAM ignores other types.
                }
            }
            std::cout << "Writing fields\n";
            const fs::path tdir = fs::path(caseDir) / t0.name;
            io::writeField((tdir / fieldName).string(), fa::areaFieldData(f), t0.name, wo);
            io::writeField((tdir / cap).string(), fa::volFieldFromArea(mesh, aMesh, cap, f.dims, f.internal), t0.name,
                           wo);
        }
        std::cout << "\nEnd\n";
        io::notices().printSummary(std::cout);
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities

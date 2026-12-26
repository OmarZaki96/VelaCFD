// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceMeshExtract <output>`: OpenFOAM v1912's surfaceMeshExtract,
// matched black-box:
//  - patches: all (empty ones too) by default; with -patches and/or
//    -excludePatches the non-empty ones a literal of -patches names, or a
//    regex of -patches matches and no -excludePatches pattern does (without
//    -patches: those no -excludePatches pattern matches); then the faceZones
//    of -faceZones, in zone order;
//  - surface zones numbered in the iteration order of OpenFOAM's
//    HashTable(1024) of the patch names, then the faceZone names; faces in
//    patch order then zone order, stably sorted by surface zone; points in
//    order of first use by those faces;
//  - every selected time is converted; with more than one, the file name
//    gets "_<time>" and only the first time is written (static mesh);
//  - OpenFOAM v2412's -featureAngle: point patches of the extracted faces'
//    feature points added to polyMesh/pointMesh/boundary (meshPoint
//    patches <zone>Edges for edges sharper than the angle within a surface
//    zone, boundaryEdges for points on edges between zones, boundaryPoints
//    for points on more than two zones), as pointMeshTools::
//    featurePointsEdges marks them (the last edge in PrimitivePatch edge
//    order gives a point its direction).
#include "vela/utilities/surface_mesh_extract.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../functionObjects/vtk_xml.hpp"
#include "field_files.hpp"
#include "meshed_surface_io.hpp"
#include "primitive_patch.hpp"
#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace {

// OpenFOAM v2412 VTPsurfaceFormat (binary, the default): the points as
// Float32, the polygons (connectivity and end offsets, Int32) in zone
// order, a "region" cell array when there is more than one zone.
void writeVtpSurface(const std::string& path, const msurf::MeshedSurface& surf) {
    namespace vx = vela::functionObjects::vtkxml;
    std::ostringstream os;
    char stamp[32] = "";
    const std::time_t now = std::time(nullptr);
    std::strftime(stamp, sizeof(stamp), "%Y-%m-%dT%H:%M:%S", std::localtime(&now));
    os << "<?xml version='1.0'?>\n<!-- surface written " << stamp
       << " -->\n<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' header_type='UInt64'>\n"
          "  <PolyData>\n    <Piece NumberOfPoints='"
       << surf.points.size() << "' NumberOfPolys='" << surf.faces.size() << "'>\n";
    std::vector<float> xyz;
    for (const auto& x : surf.points)
        for (int c = 0; c < 3; ++c) xyz.push_back(static_cast<float>(x[static_cast<std::size_t>(c)]));
    os << "      <Points>\n";
    vx::openArray(os, "Float32", "Points", 3, false);
    vx::writeData(os, xyz, false, 6);
    os << "        </DataArray>\n      </Points>\n      <Polys>\n";
    std::vector<std::int32_t> conn, offsets, region;
    for (std::size_t f = 0; f < surf.faces.size(); ++f) {
        for (int v : surf.faces[f]) conn.push_back(static_cast<std::int32_t>(v));
        offsets.push_back(static_cast<std::int32_t>(conn.size()));
        region.push_back(static_cast<std::int32_t>(surf.zone[f]));
    }
    vx::openArray(os, "Int32", "connectivity", 1, false);
    vx::writeData(os, conn, false, 6);
    os << "        </DataArray>\n";
    vx::openArray(os, "Int32", "offsets", 1, false);
    vx::writeData(os, offsets, false, 6);
    os << "        </DataArray>\n      </Polys>\n";
    if (surf.zoneNames.size() > 1) {
        os << "      <CellData>\n";
        vx::openArray(os, "Int32", "region", 1, false);
        vx::writeData(os, region, false, 6);
        os << "        </DataArray>\n      </CellData>\n";
    }
    os << "    </Piece>\n  </PolyData>\n</VTKFile>\n";
    io::writeFileContents(path, os.str(), false);
}

namespace fs = std::filesystem;
constexpr const char* kTool = "surfaceMeshExtract";

// flatOutput(wordRes): N(a "re") (v2412: without the size)
std::string flat(const std::vector<WordRe>& v) {
    std::string s =
        (!io::foundationDialect() && io::esiVersion() >= 2412 ? std::string() : std::to_string(v.size())) + "(";
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i) s += ' ';
        s += v[i].regex ? "\"" + v[i].text + "\"" : v[i].text;
    }
    return s + ")";
}

std::string gName(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%g", v);
    return b;
}

std::string numText(double v, int precision) {
    std::ostringstream os;
    os.precision(precision);
    os << v;
    return os.str();
}

}  // namespace

std::string meshPointPatchText(const std::string& name, const std::vector<label>& pts,
                               const std::vector<std::pair<int, PPoint>>& cons, int precision, bool binary) {
    std::string t = "    " + name + "\n    {\n        type            meshPoint;\n        meshPoints      List<label> ";
    if (binary) {
        // A binary stream writes a contiguous list as "\nN\n(<bytes>)"
        // (no uniform or short form). A pointConstraint is
        // Tuple2<label, vector>: the label, padding, three scalars.
        struct Bin {
            std::int32_t n;
            scalar v[3];
        };
        if (pts.empty() || cons.size() != pts.size())
            throw std::runtime_error("meshPointPatchText: empty or mismatched point patch " + name);
        t += "\n" + std::to_string(pts.size()) + "\n(";
        for (label p : pts) {
            const std::int32_t v = static_cast<std::int32_t>(p);
            t.append(reinterpret_cast<const char*>(&v), sizeof v);
        }
        t += ");\n        constraints     List<pointConstraint> \n" + std::to_string(cons.size()) + "\n(";
        for (const auto& c : cons) {
            Bin b;
            std::memset(&b, 0, sizeof b);
            b.n = c.first;
            for (int k = 0; k < 3; ++k) b.v[k] = static_cast<scalar>(c.second[k]);
            t.append(reinterpret_cast<const char*>(&b), sizeof b);
        }
        return t + ");\n    }\n";
    }
    if (pts.size() <= 10) {
        t += std::to_string(pts.size()) + "(";
        for (std::size_t i = 0; i < pts.size(); ++i) t += (i ? " " : "") + std::to_string(pts[i]);
        t += ");\n";
    } else {
        t += "\n" + std::to_string(pts.size()) + "\n(\n";
        for (label p : pts) t += std::to_string(p) + "\n";
        t += ")\n;\n";
    }
    auto con = [&](const std::pair<int, PPoint>& c) {
        return "(" + std::to_string(c.first) + " (" + numText(c.second[0], precision) + " " +
               numText(c.second[1], precision) + " " + numText(c.second[2], precision) + "))";
    };
    // (pointConstraint is contiguous: two or more equal ones as "N{c}",
    // up to 10 on the line)
    t += "        constraints     List<pointConstraint> ";
    bool uniform = cons.size() > 1;
    for (const auto& c : cons) uniform = uniform && c == cons[0];
    if (uniform) {
        t += std::to_string(cons.size()) + "{" + con(cons[0]) + "};\n";
    } else if (cons.size() <= 10) {
        t += std::to_string(cons.size()) + "(";
        for (std::size_t i = 0; i < cons.size(); ++i) t += (i ? " " : "") + con(cons[i]);
        t += ");\n";
    } else {
        t += "\n" + std::to_string(cons.size()) + "\n(\n";
        for (const auto& c : cons) t += con(c) + "\n";
        t += ")\n;\n";
    }
    return t + "    }\n";
}

int runSurfaceMeshExtract(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region, patchesArg, excludeArg, zonesArg;
    bool havePatches = false, haveExclude = false, haveZones = false, excludeProc = false;
    bool haveFeature = false, extractZonePoints = false;
    double featureAngle = 180;
    TimeOptions topt;
    bool withConstant = false;  // -constant: constant/ first in the times
    std::vector<std::string> args;
    try {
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
            } else if (s == "-patches") {
                patchesArg = value();
                havePatches = true;
            } else if (s == "-excludePatches") {
                excludeArg = value();
                haveExclude = true;
            } else if (s == "-faceZones") {
                zonesArg = value();
                haveZones = true;
            } else if (s == "-featureAngle" && !io::foundationDialect() && io::esiVersion() >= 2412) {
                const std::string v = value();
                std::size_t used = 0;
                featureAngle = std::stod(v, &used);
                if (used != v.size()) throw std::runtime_error("-featureAngle: not a number: " + v);
                haveFeature = true;
            } else if (s == "-extractZonePoints" && !io::foundationDialect() && io::esiVersion() >= 2412) {
                extractZonePoints = true;
            } else if (s == "-excludeProcPatches") {
                excludeProc = true;
            } else if (s == "-time") {
                topt.ranges = value();
                topt.time = true;
            } else if (s == "-latestTime") {
                topt.latest = true;
            } else if (s == "-noZero") {
                topt.noZero = true;
            } else if (s == "-constant") {
                withConstant = true;
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceMeshExtract [-case <dir>] [-region <name>] [-patches <list>]\n"
                             "                           [-excludePatches <list>] [-faceZones <list>]\n"
                             "                           [-excludeProcPatches] [-time <ranges>] [-latestTime]\n"
                             "                           [-noZero] <output.obj|output.stl>\n"
                             "Write boundary patches and faceZones as a surface, as OpenFOAM's\n"
                             "surfaceMeshExtract does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                args.push_back(s);
            }
        }
        if (args.size() != 1) throw std::runtime_error("expected <output> (vela surfaceMeshExtract -help)");
        const std::string userOut = args[0];
        const std::vector<WordRe> include =
            havePatches ? parseWordRes(patchesArg, "-patches", kTool) : std::vector<WordRe>{};
        const std::vector<WordRe> exclude =
            haveExclude ? parseWordRes(excludeArg, "-excludePatches", kTool) : std::vector<WordRe>{};
        const std::vector<WordRe> zonePats =
            haveZones ? parseWordRes(zonesArg, "-faceZones", kTool) : std::vector<WordRe>{};

        const std::string base = fs::path(userOut).filename().string();
        const std::size_t dot = userOut.rfind('.');
        if (base.find('.') == std::string::npos || dot == std::string::npos || dot + 1 == userOut.size())
            throw std::runtime_error("Missing extension on output name " + userOut);
        const std::string ext = userOut.substr(dot + 1);
        const bool vtp = ext == "vtp" && !io::foundationDialect() && io::esiVersion() >= 2412;
        if (ext != "obj" && ext != "stl" && !vtp)
            io::refuse(kTool, "output format ." + ext + " (only .obj, ASCII .stl and v2412 .vtp are written)");

        const fs::path root = fs::absolute(fs::path(caseDir)).lexically_normal();
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        const io::ControlDict control = io::readControlDict(caseDir);
        std::error_code ec;
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (fs::exists(root / t.name / regionPath / "polyMesh", ec))
                io::refuse(kTool, "a mesh in time directory " + t.name + " (moving meshes)");
        std::ostringstream tlog;
        topt.withZero = true;  // timeSelector::select0
        std::vector<io::TimeDir> times = selectTimeDirs(caseDir, topt, &tlog);
        // (timeSelector::select: constant/ only when asked, before the times.)
        if (withConstant) times.insert(times.begin(), io::TimeDir{0.0, "constant"});
        if (times.empty()) {
            // timeSelector::select0 falls back to constant.
            const bool v24 = io::esiVersion() >= 2412;
            tlog << "--> FOAM Warning : \n    From " << (v24 ? "" : "function ")
                 << "static Foam::instantList Foam::timeSelector::select0(Foam::Time&, "
                    "const Foam::argList&)\n    in file db/Time/timeSelector.C at line "
                 << (v24 ? "284" : "258") << "\n    No time specified or available, selecting 'constant'\n";
            times.push_back({0.0, "constant"});
        }
        // (no time directory: the controlDict's startTime)
        double startValue = control.startFrom == "startTime" ? control.startTime : 0.0;
        std::string startName = gName(startValue);
        if (!io::listTimes(caseDir).empty()) {
            const io::TimeDir st = io::startTimeDir(caseDir, control);
            startValue = st.value;
            startName = st.name;
        }

        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir, region), &extras);
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic")
                io::refuse(kTool, "processor patch " + p.name + " (decomposed cases)");

        std::ostream& out = std::cout;
        out << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        out << "Extracting surface from boundaryMesh ...\n\n";
        if (!excludeProc) out << "Including all processor patches.\n\n";
        if (havePatches) out << "Including patches " << flat(include) << "\n\n";
        if (haveExclude) out << "Excluding patches " << flat(exclude) << "\n\n";
        if (!zonePats.empty()) out << "Including faceZones " << flat(zonePats) << "\n\n";
        out << "Reading mesh from time " << gName(startValue) << "\n";
        out << "Create polyMesh " << (region.empty() ? std::string() : region + " ") << "for time = " << startName
            << "\n\n";
        // DebugSwitches pointBoundaryMesh: its construction, patch lookups and
        // reordering reported.
        bool pointBoundaryDebug = false;
        if (const io::Dictionary* ds = control.dict.findDict("DebugSwitches"))
            if (const io::Entry* e = ds->findEntry("pointBoundaryMesh", false, false))
                pointBoundaryDebug = e->isStream() && !e->stream().empty() && e->stream()[0].text != "0";
        const std::vector<std::string> libs =
            controlDictLibs(root, caseDir) ? controlDictLibNames(root, caseDir) : std::vector<std::string>{};
        // The point patch types (as pointMesh/boundary writes them).
        std::vector<std::string> pointTypes;
        if (haveFeature) {
            std::istringstream is(pointBoundaryPatchEntries(mesh, extras, libs, kTool));
            for (std::string line; std::getline(is, line);)
                if (line.rfind("        type ", 0) == 0) {
                    std::string t = line.substr(line.find_first_not_of(' ', 13));
                    if (!t.empty() && t.back() == ';') t.pop_back();
                    pointTypes.push_back(t);
                }
        }
        if (haveFeature) {
            for (const Patch& p : mesh.patches)
                if (isCoupledPatchType(p.type))
                    io::refuse(kTool, "-featureAngle with the coupled patch " + p.name +
                                          " (OpenFOAM synchronises feature points across it)");
            out << "Detecting all sharp (>" << gName(featureAngle) << " degrees) patch edges.\n\n";
            if (extractZonePoints) out << "Extracting all faceZone points as pointPatches.\n\n";
            out << "Create pointMesh for time = " << startName << "\n\n";
            if (pointBoundaryDebug) {
                out << "pointBoundaryMesh::pointBoundaryMesh(const pointMesh&, const polyBoundaryMesh&): "
                       "constructed pointBoundaryMesh:\n";
                for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                    out << "    index:" << q << " patch:" << mesh.patches[q].name << " type:" << pointTypes[q] << "\n";
            }
        }
        out << tlog.str();

        // Patches.
        std::vector<label> patchIds;
        for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
            const Patch& p = mesh.patches[q];
            if (!havePatches && !haveExclude) {
                patchIds.push_back(static_cast<label>(q));
                continue;
            }
            if (p.type == "empty") continue;
            bool accept = false;
            if (!include.empty()) {
                bool literal = false, rx = false;
                for (const WordRe& w : include) {
                    if (!w.regex && w.text == p.name) literal = true;
                    if (w.regex && matchesWordRes({w}, p.name, kTool)) rx = true;
                }
                accept = literal || (rx && !matchesWordRes(exclude, p.name, kTool));
            } else {
                accept = !matchesWordRes(exclude, p.name, kTool);
            }
            if (accept) patchIds.push_back(static_cast<label>(q));
        }
        // faceZones (zone order).
        std::vector<label> zoneIds;
        for (std::size_t z = 0; z < extras.faceZones.size(); ++z)
            if (!zonePats.empty() && matchesWordRes(zonePats, extras.faceZones[z].name, kTool)) {
                zoneIds.push_back(static_cast<label>(z));
                if (static_cast<std::size_t>(z) >= mesh.patches.size())
                    io::refuse(kTool, "faceZone " + extras.faceZones[z].name +
                                          " (its index is past the number of patches: OpenFOAM writes out of bounds)");
                for (const Patch& p : mesh.patches)
                    if (p.name == extras.faceZones[z].name)
                        io::refuse(kTool, "faceZone " + p.name + " named like a patch");
            }

        std::vector<std::string> surfZoneNames;
        // -featureAngle (v2412): pointMeshTools::featurePointsEdges on the
        // extracted faces (patch faces, then zone faces), then the point
        // patches added to the pointMesh and its boundary written.
        auto writeFeaturePointPatches = [&](const std::vector<label>& faceLabels, const std::vector<int>& zoneOf) {
            const std::vector<PPoint> pts = readMeshPointsDouble(io::polyMeshDir(caseDir, region));
            std::vector<std::vector<label>> faces;
            for (label f : faceLabels) {
                std::vector<label> lf;
                for (label i = 0; i < mesh.faceSize(f); ++i) lf.push_back(mesh.face(f)[i]);
                faces.push_back(std::move(lf));
            }
            const PrimitivePatch pp(faces);
            const std::size_t nPts = pts.size();
            const PPoint zero{0, 0, 0};
            // Zones of the faces around each point: (-1,-1) none, (-2,-2) more than two.
            std::vector<std::array<int, 2>> pointZones(nPts, {-1, -1});
            for (std::size_t f = 0; f < faces.size(); ++f)
                for (label p : faces[f]) {
                    auto& z = pointZones[static_cast<std::size_t>(p)];
                    const int zi = zoneOf[f];
                    if (z[0] == -2 || z[0] == zi || z[1] == zi) continue;
                    if (z[0] == -1)
                        z[0] = zi;
                    else if (z[1] == -1)
                        z[1] = zi;
                    else
                        z = {-2, -2};
                }
            std::vector<PPoint> normals;
            for (const auto& f : faces) normals.push_back(faceUnitNormal(f, pts));
            const double featCos = std::cos(featureAngle * 3.14159265358979323846 / 180.0);
            std::vector<PPoint> patchEdgeDir(nPts, zero);
            std::vector<std::pair<int, PPoint>> featEdge(nPts, {-1, zero});
            for (std::size_t e = 0; e < pp.edges.size(); ++e) {
                const auto& ef = pp.edgeFaces[e];
                if (ef.size() < 2) continue;
                const std::size_t f0 = static_cast<std::size_t>(ef[0]), f1 = static_cast<std::size_t>(ef[1]);
                const std::size_t m0 =
                    static_cast<std::size_t>(pp.meshPoints[static_cast<std::size_t>(pp.edges[e][0])]);
                const std::size_t m1 =
                    static_cast<std::size_t>(pp.meshPoints[static_cast<std::size_t>(pp.edges[e][1])]);
                PPoint d{pts[m1][0] - pts[m0][0], pts[m1][1] - pts[m0][1], pts[m1][2] - pts[m0][2]};
                const double m = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
                if (m < 1e-150)
                    d = zero;
                else
                    d = {d[0] / m, d[1] / m, d[2] / m};
                if (zoneOf[f0] != zoneOf[f1]) {
                    patchEdgeDir[m0] = d;
                    patchEdgeDir[m1] = d;
                } else {
                    const PPoint& n0 = normals[f0];
                    const PPoint& n1 = normals[f1];
                    if (n0[0] * n1[0] + n0[1] * n1[1] + n0[2] * n1[2] < featCos) {
                        if (patchEdgeDir[m0] == zero) featEdge[m0] = {zoneOf[f0], d};
                        if (patchEdgeDir[m1] == zero) featEdge[m1] = {zoneOf[f1], d};
                    }
                }
            }
            std::vector<label> multiPts, twoPts;
            std::vector<std::pair<int, PPoint>> multiCons, twoCons;
            for (std::size_t p = 0; p < nPts; ++p)
                if (pointZones[p][0] == -2) {
                    multiPts.push_back(static_cast<label>(p));
                    multiCons.push_back({3, zero});
                    patchEdgeDir[p] = zero;
                    featEdge[p] = {-1, zero};
                }
            for (std::size_t p = 0; p < nPts; ++p)
                if (patchEdgeDir[p] != zero) {
                    twoPts.push_back(static_cast<label>(p));
                    twoCons.push_back({2, patchEdgeDir[p]});
                    featEdge[p] = {-1, zero};
                }
            const std::size_t nZones = surfZoneNames.size();
            std::vector<std::vector<label>> zonePts(nZones);
            std::vector<std::vector<std::pair<int, PPoint>>> zoneCons(nZones);
            for (std::size_t p = 0; p < nPts; ++p)
                if (featEdge[p].first >= 0 || featEdge[p].second != zero) {
                    const std::size_t z = static_cast<std::size_t>(featEdge[p].first);
                    zonePts[z].push_back(static_cast<label>(p));
                    zoneCons[z].push_back({2, featEdge[p].second});
                }
            std::string added;
            label nAdded = 0;
            std::vector<std::string> names, types = pointTypes;
            for (const Patch& p : mesh.patches) names.push_back(p.name);
            auto add = [&](const std::string& name, const std::vector<label>& ps,
                           const std::vector<std::pair<int, PPoint>>& cs, const char* what) {
                if (ps.empty()) return;
                for (const Patch& p : mesh.patches)
                    if (p.name == name) io::refuse(kTool, "-featureAngle: a patch named " + name);
                if (pointBoundaryDebug) {
                    if (names.size() > 10) io::refuse(kTool, "DebugSwitches pointBoundaryMesh with over 10 patches");
                    out << "label pointBoundaryMesh::findPatchID(const word&) const Patch named " << name
                        << " not found.  Available patch names: " << names.size() << "(";
                    for (std::size_t i = 0; i < names.size(); ++i) out << (i ? " " : "") << names[i];
                    out << ")\n";
                }
                names.push_back(name);
                types.push_back("meshPoint");
                added += meshPointPatchText(name, ps, cs, control.writePrecision, control.writeOptions().binary);
                ++nAdded;
                out << "Added " << what << " pointPatch " << name << " with " << ps.size() << " points\n";
            };
            if (extractZonePoints && !zoneIds.empty()) {
                // PatchTools::pointNormals: per patch point the sum of its
                // faces' unit normals (face by face), over (mag + VSMALL).
                std::vector<PPoint> pn(pp.nPoints(), zero);
                for (std::size_t f = 0; f < pp.localFaces.size(); ++f)
                    for (label lp : pp.localFaces[f])
                        for (int k = 0; k < 3; ++k) pn[static_cast<std::size_t>(lp)][k] += normals[f][k];
                for (PPoint& v : pn) {
                    const double m = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) + 1e-300;
                    v = {v[0] / m, v[1] / m, v[2] / m};
                }
                std::vector<label> localOf(nPts, -1);
                for (std::size_t i = 0; i < pp.meshPoints.size(); ++i)
                    localOf[static_cast<std::size_t>(pp.meshPoints[i])] = static_cast<label>(i);
                for (label z : zoneIds) {
                    const io::Zone& fz = extras.faceZones[static_cast<std::size_t>(z)];
                    if (fz.labels.empty()) io::refuse(kTool, "-extractZonePoints with the empty faceZone " + fz.name);
                    std::vector<PPoint> mpn(nPts, zero);
                    for (label f : fz.labels)
                        for (label i = 0; i < mesh.faceSize(f); ++i) {
                            const std::size_t m = static_cast<std::size_t>(mesh.face(f)[i]);
                            mpn[m] = pn[static_cast<std::size_t>(localOf[m])];
                        }
                    std::vector<label> ps;
                    std::vector<std::pair<int, PPoint>> cs;
                    for (std::size_t m = 0; m < nPts; ++m)
                        if (mpn[m] != zero) {
                            ps.push_back(static_cast<label>(m));
                            cs.push_back({1, mpn[m]});
                        }
                    add(fz.name, ps, cs, "zone");
                }
            }
            for (std::size_t z = 0; z < nZones; ++z)
                add(surfZoneNames[z] + "Edges", zonePts[z], zoneCons[z], "feature-edges");
            add("boundaryEdges", twoPts, twoCons, "inter-patch");
            add("boundaryPoints", multiPts, multiCons, "multi-patch");
            if (pointBoundaryDebug) {
                out << "pointBoundaryMesh::reorder(const labelUList&, const bool): reordered pointBoundaryMesh:\n";
                for (std::size_t q = 0; q < names.size(); ++q)
                    out << "    index:" << q << " patch:" << names[q] << " type:" << types[q] << "\n";
            }
            if (nAdded == 0) return;
            const fs::path meshDir = fs::path(io::polyMeshDir(caseDir, region));
            if (fs::exists(meshDir / "pointMesh" / "boundary"))
                io::refuse(kTool, "-featureAngle with an existing pointMesh/boundary");
            const std::string location =
                (fs::path("constant") / regionPath / "polyMesh" / "pointMesh").generic_string();
            const io::WriteOptions wo = control.writeOptions();
            std::string text = io::fileHeader("pointBoundaryMesh", location, "boundary", wo);
            text += std::to_string(mesh.patches.size() + static_cast<std::size_t>(nAdded)) + "\n(\n";
            text += pointBoundaryPatchEntries(mesh, extras, libs, kTool);
            text += added + ")" + io::fileFooter();
            fs::create_directories(meshDir / "pointMesh");
            io::writeFileContents((meshDir / "pointMesh" / "boundary").string(), text, wo.compress);
        };
        for (std::size_t ti = 0; ti < times.size(); ++ti) {
            out << "Time [" << ti << "] = " << times[ti].name;
            std::string outName = userOut;
            if (times.size() > 1) {
                if (ti > 0) {
                    out << "  ... no mesh change.\n";
                    continue;
                }
                outName = userOut.substr(0, dot) + "_" + gName(times[ti].value) + "." + ext;
            }
            out << "\n";
            if (!zoneIds.empty()) {
                // ZoneMesh::names(wordRes): a wordList, inline up to 10 names.
                out << "Additionally extracting faceZones ";
                if (zoneIds.size() <= 10) {
                    out << zoneIds.size() << "(";
                    for (std::size_t k = 0; k < zoneIds.size(); ++k)
                        out << (k ? " " : "") << extras.faceZones[static_cast<std::size_t>(zoneIds[k])].name;
                    out << ")\n";
                } else {
                    out << "\n" << zoneIds.size() << "\n(\n";
                    for (label z : zoneIds) out << extras.faceZones[static_cast<std::size_t>(z)].name << "\n";
                    out << ")\n";
                }
            }

            // Compact zone numbering: HashTable(1024) iteration orders.
            FoamHashOrder patchSize(1024), zoneSize(1024);
            for (label q : patchIds) patchSize.insert(mesh.patches[static_cast<std::size_t>(q)].name);
            for (label z : zoneIds) zoneSize.insert(extras.faceZones[static_cast<std::size_t>(z)].name);
            FoamHashOrder compact(1024);
            std::map<std::string, int> compactId;
            for (const std::string& k : patchSize.keys())
                if (compact.insert(k)) compactId[k] = static_cast<int>(compactId.size());
            for (const std::string& k : zoneSize.keys())
                if (compact.insert(k)) compactId[k] = static_cast<int>(compactId.size());

            std::vector<label> faceLabels;
            std::vector<int> zoneOf;
            for (label q : patchIds) {
                const Patch& p = mesh.patches[static_cast<std::size_t>(q)];
                for (label i = 0; i < p.size; ++i) {
                    faceLabels.push_back(p.start + i);
                    zoneOf.push_back(compactId[p.name]);
                }
            }
            for (label z : zoneIds) {
                const io::Zone& fz = extras.faceZones[static_cast<std::size_t>(z)];
                for (label f : fz.labels) {
                    faceLabels.push_back(f);
                    zoneOf.push_back(compactId[fz.name]);
                }
            }
            // Local points in order of first use.
            std::vector<int> local(mesh.points.size(), -1);
            msurf::MeshedSurface surf;
            std::vector<std::vector<int>> faces;
            for (label f : faceLabels) {
                std::vector<int> lf;
                for (label i = 0; i < mesh.faceSize(f); ++i) {
                    const std::size_t g = static_cast<std::size_t>(mesh.face(f)[i]);
                    if (local[g] < 0) {
                        local[g] = static_cast<int>(surf.points.size());
                        const Vec3& x = mesh.points[g];
                        surf.points.push_back(
                            {static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z)});
                    }
                    lf.push_back(local[g]);
                }
                faces.push_back(std::move(lf));
            }
            surf.zoneNames.resize(compactId.size());
            for (const auto& [n, id] : compactId) surf.zoneNames[static_cast<std::size_t>(id)] = n;
            surfZoneNames = surf.zoneNames;
            for (const std::string& k : compact.keys()) out << "surfZone " << compactId[k] << " : " << k << "\n";
            std::vector<std::size_t> order(faces.size());
            for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
            std::stable_sort(order.begin(), order.end(),
                             [&](std::size_t a, std::size_t b) { return zoneOf[a] < zoneOf[b]; });
            for (std::size_t i : order) {
                surf.faces.push_back(faces[i]);
                surf.zone.push_back(zoneOf[i]);
            }
            const fs::path outPath = fs::path(outName).is_absolute() ? fs::path(outName) : root / outName;
            out << "Writing merged surface to \"" << outPath.lexically_normal().string() << "\"\n";
            if (vtp)
                writeVtpSurface(outPath.string(), surf);
            else if (ext == "obj")
                msurf::writeMeshedObj(outPath.string(), surf, control.writePrecision);
            else
                msurf::writeMeshedStlAscii(outPath.string(), surf, control.writePrecision);
            if (haveFeature) writeFeaturePointPatches(faceLabels, zoneOf);
        }
        out << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities

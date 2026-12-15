// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v1912's lumpedPoint utilities, for cases whose 0/pointDisplacement
// has lumpedPointDisplacement patches (system/lumpedPointMovement):
//  - lumpedPointZones: lumpedPointZones.vtp (the patch faces of each
//    pressure zone, from constant/polyMesh/points, with a zoneId cell
//    field) and initialState.vtp (the initial lumped points);
//  - lumpedPointForces: the pressure force and moment on each zone at each
//    time (p of the time; the mesh points of the time where written, else
//    the previous ones), optionally forces_<index>.vtp (-vtk; index from
//    <time>/uniform/time, else the time's position in the selection);
//  - lumpedPointMovement <responseFile>: every span-th state of a response
//    table relaxed against the initial state by -scale, as state_<n>.vtp
//    (the points with their rotated marker quads) and geom_<n>.vtp (the
//    displaced patches; geom_init.vtp the initial ones), or with -slave the
//    external program of a running case: it waits for the solver's turn to
//    end (the lock file gone), writes the next state to the input file and
//    creates the lock file again.
// The VTP files are written as OpenFOAM does: inline ASCII XML, Float32 points
// at writePrecision digits, six values to a line.
#include "vela/utilities/lumped_point_tools.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <thread>

#include "../functionObjects/vtk_xml.hpp"
#include "field_files.hpp"
#include "primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/lumped_point_movement.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
using V = solvers::LumpedPointState::V;

std::string fmt(double x, int p) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", p, x);
    return buf;
}

std::string vecText(const V& v, int p) { return "(" + fmt(v[0], p) + " " + fmt(v[1], p) + " " + fmt(v[2], p) + ")"; }

// Info << List<vector>: N{v} when uniform, N(..) up to ten, else a block.
std::string listText(const std::vector<V>& v, int p) {
    bool uniform = v.size() > 1;
    for (std::size_t i = 1; uniform && i < v.size(); ++i) uniform = v[i] == v[0];
    std::string s;
    if (uniform) return std::to_string(v.size()) + "{" + vecText(v[0], p) + "}";
    if (v.size() <= 10) {
        s = std::to_string(v.size()) + "(";
        for (std::size_t i = 0; i < v.size(); ++i) s += (i ? " " : "") + vecText(v[i], p);
        return s + ")";
    }
    s = "\n" + std::to_string(v.size()) + "\n(\n";
    for (const V& x : v) s += vecText(x, p) + "\n";
    return s + ")\n";
}

// --- VTK PolyData (inline ASCII) ---------------------------------------------

struct Vtp {
    std::ofstream os;
    int P;
    Vtp(const std::string& path, int precision) : os(path), P(precision) {
        if (!os) throw std::runtime_error("cannot write " + path);
        os << "<?xml version='1.0'?>\n<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' "
              "header_type='UInt64'>\n  <PolyData>\n";
    }
    void points(const std::vector<V>& pts) {
        os << "      <Points>\n";
        floats("Points", 3, pts);
        os << "      </Points>\n";
    }
    void floats(const std::string& name, int nc, const std::vector<V>& v) {
        os << "        <DataArray type='Float32' Name='" << name << "'";
        if (nc > 1) os << " NumberOfComponents='" << nc << "'";
        os << " format='ascii'>\n";
        std::vector<float> f;
        for (const V& x : v)
            for (double c : x) f.push_back(static_cast<float>(c));
        functionObjects::vtkxml::writeData(os, f, true, P);
        os << "        </DataArray>\n";
    }
    void ints(const std::string& name, const std::vector<std::int32_t>& v) {
        os << "        <DataArray type='Int32' Name='" << name << "' format='ascii'>\n";
        functionObjects::vtkxml::writeData(os, v, true, P);
        os << "        </DataArray>\n";
    }
    // Faces of an indirect patch: <Polys> connectivity (local points) and
    // offsets.
    void polys(const std::vector<std::vector<label>>& localFaces) {
        std::vector<std::int32_t> conn, off;
        for (const auto& f : localFaces) {
            for (label v : f) conn.push_back(static_cast<std::int32_t>(v));
            off.push_back(static_cast<std::int32_t>(conn.size()));
        }
        os << "      <Polys>\n";
        ints("connectivity", conn);
        ints("offsets", off);
        os << "      </Polys>\n";
    }
    void end() { os << "  </PolyData>\n</VTKFile>\n"; }
};

std::vector<std::int32_t> identity(std::size_t n, std::int32_t start = 0) {
    std::vector<std::int32_t> v(n);
    for (std::size_t i = 0; i < n; ++i) v[i] = static_cast<std::int32_t>(i) + start;
    return v;
}

// lumpedPointState::writeVTP: the points as vertices and one line, then a
// marker quad per point (the corners +-0.1 in the plane normal to the
// axis, rotated by the point's rotation).
void writeStateVtp(const std::string& path, const solvers::LumpedPointState& s, const V& axis, int P) {
    Vtp w(path, P);
    const std::size_t n = s.points.size();
    w.os << "    <Piece NumberOfPoints='" << n << "' NumberOfVerts='" << n << "' NumberOfLines='1'>\n";
    w.points(s.points);
    w.os << "      <Verts>\n";
    w.ints("connectivity", identity(n));
    w.ints("offsets", identity(n, 1));
    w.os << "      </Verts>\n      <Lines>\n";
    w.ints("connectivity", identity(n));
    w.ints("offsets", {static_cast<std::int32_t>(n)});
    w.os << "      </Lines>\n    </Piece>\n";

    // The corner transform: coordinateRotations::axes(axis) (e3 = axis, e1
    // the best guess orthogonal to it), local axes as columns.
    const double mag1 = std::sqrt(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
    const V a1{axis[0] / mag1, axis[1] / mag1, axis[2] / mag1};
    std::size_t maxC = 0;
    for (std::size_t c = 1; c < 3; ++c)
        if (std::abs(axis[maxC]) < std::abs(axis[c])) maxC = c;
    V a2{0, 0, 0};
    a2[maxC == 2 ? 0 : maxC + 1] = axis[maxC] < 0 ? -1 : 1;
    const double d12 = a1[0] * a2[0] + a1[1] * a2[1] + a1[2] * a2[2];
    for (std::size_t c = 0; c < 3; ++c) a2[c] -= d12 * a1[c];
    const double mag2 = std::sqrt(a2[0] * a2[0] + a2[1] * a2[1] + a2[2] * a2[2]);
    for (double& c : a2) c /= mag2;
    const V a3{a1[1] * a2[2] - a1[2] * a2[1], a1[2] * a2[0] - a1[0] * a2[2], a1[0] * a2[1] - a1[1] * a2[0]};
    // Columns (a2, a1^a2, a1).
    const auto cornerTransform = [&](const V& c) {
        V r{};
        for (std::size_t i = 0; i < 3; ++i) r[i] = a2[i] * c[0] + a3[i] * c[1] + a1[i] * c[2];
        return r;
    };
    static const V kCorners[4] = {{-0.1, -0.1, 0}, {+0.1, -0.1, 0}, {+0.1, +0.1, 0}, {-0.1, +0.1, 0}};
    V corners[4];
    for (int k = 0; k < 4; ++k) corners[k] = cornerTransform(kCorners[k]);

    const std::vector<std::array<double, 9>> rot = s.rotations();
    std::vector<V> pts;
    for (std::size_t i = 0; i < n; ++i) {
        const std::array<double, 9> R = i < rot.size() ? rot[i] : std::array<double, 9>{1, 0, 0, 0, 1, 0, 0, 0, 1};
        for (const V& c : corners) {
            V q;
            for (std::size_t r = 0; r < 3; ++r)
                q[r] = (R[3 * r] * c[0] + R[3 * r + 1] * c[1] + R[3 * r + 2] * c[2]) + s.points[i][r];
            pts.push_back(q);
        }
    }
    w.os << "    <Piece NumberOfPoints='" << 4 * n << "' NumberOfPolys='" << n << "'>\n";
    w.points(pts);
    w.os << "      <Polys>\n";
    w.ints("connectivity", identity(4 * n));
    std::vector<std::int32_t> off;
    for (std::size_t i = 0; i < n; ++i) off.push_back(static_cast<std::int32_t>(4 * (i + 1)));
    w.ints("offsets", off);
    w.os << "      </Polys>\n    </Piece>\n";
    w.end();
}

// --- the case ----------------------------------------------------------------

struct LumpedCase {
    std::string dir;
    std::unique_ptr<io::Case> c;
    io::MeshExtras extras;
    PolyMesh mesh;
    std::vector<Vec3> points0;
    std::vector<label> patchIds;
    std::unique_ptr<solvers::LumpedPointMovement> movement;
    int P = 6;

    // Reads system/lumpedPointMovement and, with `withMesh`, the mesh and
    // the lumpedPointDisplacement patches of 0/pointDisplacement. Returns
    // the utility's exit code when something is missing (1 no movement,
    // 2 no patches), else 0.
    int load(const std::string& caseDir, bool withMesh) {
        dir = caseDir;
        c = std::make_unique<io::Case>(caseDir);
        P = std::max(1, c->control().writePrecision);
        if (!fs::exists(fs::path(caseDir) / "system" / "lumpedPointMovement")) {
            std::cout << "no valid movement given\n";
            return 1;
        }
        if (!withMesh) return 0;
        mesh = io::readPolyMesh(io::polyMeshDir(caseDir), &extras);
        points0 = mesh.points;
        const fs::path pd = fs::path(caseDir) / "0" / "pointDisplacement";
        if (!io::fileExists(pd.string())) {
            std::cout << "no valid pointDisplacement\nno patch list found\n";
            return 2;
        }
        const io::Dictionary d = io::readDictionary(pd.string(), c->parseOptions());
        std::cout << "Reading pointVectorField pointDisplacement\n";
        if (const io::Dictionary* bf = d.findDict("boundaryField")) {
            for (std::size_t q = 0; q < extras.patches.size(); ++q) {
                const io::Dictionary* e = io::findPatchEntry(*bf, extras.patches[q]);
                if (e && e->getOrDefault<std::string>("type", "") == "lumpedPointDisplacement")
                    patchIds.push_back(static_cast<label>(q));
            }
        }
        if (patchIds.empty()) {
            std::cout << "no patch list found\n";
            return 2;
        }
        movement = std::make_unique<solvers::LumpedPointMovement>(*c, mesh, patchIds, points0, std::cout);
        return 0;
    }
};

// The faces of `faces` (mesh face labels) as an indirect patch over
// `points`: the local points in order of first use, the faces in them.
void writePatchPiece(Vtp& w, const PolyMesh& mesh, const std::vector<label>& faces, const std::vector<V>& points,
                     const std::vector<std::int32_t>* zoneId) {
    std::vector<std::vector<label>> fl;
    for (label f : faces) fl.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
    const PrimitivePatch pp(fl);
    std::vector<V> local;
    for (label p : pp.meshPoints) local.push_back(points[static_cast<std::size_t>(p)]);
    w.os << "    <Piece NumberOfPoints='" << pp.nPoints() << "' NumberOfPolys='" << faces.size() << "'>\n";
    w.points(local);
    w.polys(pp.localFaces);
    if (zoneId) {
        w.os << "      <CellData>\n";
        w.ints("zoneId", *zoneId);
        w.os << "      </CellData>\n";
    }
    w.os << "    </Piece>\n";
}

std::vector<V> toV(const std::vector<Vec3>& p) {
    std::vector<V> v;
    v.reserve(p.size());
    for (const Vec3& x : p) v.push_back({static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z)});
    return v;
}

// lumpedPointMovement::writeVTP: the patches displaced by the state.
void writeGeomVtp(const std::string& path, const LumpedCase& lc, const solvers::LumpedPointState& s) {
    Vtp w(path, lc.P);
    for (label pi : lc.patchIds) {
        const Patch& p = lc.mesh.patches[static_cast<std::size_t>(pi)];
        std::vector<label> faces;
        for (label f = p.start; f < p.start + p.size; ++f) faces.push_back(f);
        std::vector<std::vector<label>> fl;
        for (label f : faces) fl.emplace_back(lc.mesh.face(f), lc.mesh.face(f) + lc.mesh.faceSize(f));
        const PrimitivePatch pp(fl);
        const std::vector<Vec3> d = lc.movement->displacements(s, lc.points0, pp.meshPoints);
        std::vector<V> local;
        for (std::size_t k = 0; k < pp.meshPoints.size(); ++k) {
            const Vec3 x = lc.points0[static_cast<std::size_t>(pp.meshPoints[k])];
            local.push_back({static_cast<double>(d[k].x) + static_cast<double>(x.x),
                             static_cast<double>(d[k].y) + static_cast<double>(x.y),
                             static_cast<double>(d[k].z) + static_cast<double>(x.z)});
        }
        w.os << "    <Piece NumberOfPoints='" << pp.nPoints() << "' NumberOfPolys='" << faces.size() << "'>\n";
        w.points(local);
        w.polys(pp.localFaces);
        w.os << "    </Piece>\n";
    }
    w.end();
}

std::string caseOption(const std::vector<std::string>& args, std::size_t& i) {
    if (i + 1 >= args.size()) throw std::runtime_error(args[i] + " needs a value");
    return args[++i];
}

}  // namespace

// --- lumpedPointZones --------------------------------------------------------

int runLumpedPointZones(const std::vector<std::string>& args) {
    try {
        std::string caseDir = ".";
        for (std::size_t i = 0; i < args.size(); ++i) {
            const std::string& s = args[i];
            if (s == "-case") {
                caseDir = caseOption(args, i);
            } else if (s == "-verbose" || s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela lumpedPointZones [-case <dir>]\n"
                             "Write lumpedPointZones.vtp (the pressure zones of the lumpedPointDisplacement\n"
                             "patches) and initialState.vtp (the initial lumped points), as OpenFOAM's\n"
                             "lumpedPointZones does.\n";
                return 0;
            } else if (s == "-region" || s == "-parallel") {
                io::refuse("lumpedPointZones", s + " is not supported");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela lumpedPointZones -help)");
            }
        }
        LumpedCase lc;
        if (const int rc = lc.load(caseDir, true)) return rc;
        const fs::path out = fs::path(caseDir);
        {
            Vtp w((out / "lumpedPointZones.vtp").string(), lc.P);
            const std::vector<V> pts = toV(lc.points0);
            const auto& zones = lc.movement->zones();
            for (std::size_t z = 0; z < zones.size(); ++z) {
                const std::vector<std::int32_t> id(zones[z].size(), static_cast<std::int32_t>(z));
                writePatchPiece(w, lc.mesh, zones[z], pts, &id);
            }
            w.end();
        }
        writeStateVtp((out / "initialState.vtp").string(), lc.movement->state(), lc.movement->axis(), lc.P);
        std::cout << "\nwrote 'lumpedPointZones.vtp'\nwrote 'initialState.vtp'\nEnd\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "vela lumpedPointZones: " << e.what() << "\n";
        return 1;
    }
}

// --- lumpedPointForces -------------------------------------------------------

int runLumpedPointForces(const std::vector<std::string>& args) {
    try {
        std::string caseDir = ".", ranges;
        bool vtk = false, latest = false, noZero = false;
        for (std::size_t i = 0; i < args.size(); ++i) {
            const std::string& s = args[i];
            if (s == "-case") {
                caseDir = caseOption(args, i);
            } else if (s == "-vtk") {
                vtk = true;
            } else if (s == "-latestTime") {
                latest = true;
            } else if (s == "-noZero") {
                noZero = true;
            } else if (s == "-time") {
                ranges = caseOption(args, i);
            } else if (s == "-withZero" || s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela lumpedPointForces [-case <dir>] [-vtk] [-time <ranges>] [-latestTime]\n"
                             "                              [-noZero]\n"
                             "Print the pressure force and moment on each zone of the lumpedPointDisplacement\n"
                             "patches at each time (-vtk: also forces_<index>.vtp), as OpenFOAM's\n"
                             "lumpedPointForces does.\n";
                return 0;
            } else if (s == "-region" || s == "-parallel" || s == "-constant") {
                io::refuse("lumpedPointForces", s + " is not supported");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela lumpedPointForces -help)");
            }
        }
        LumpedCase lc;
        if (const int rc = lc.load(caseDir, true)) return rc;
        std::vector<io::TimeDir> times = io::listTimes(caseDir);
        if (!ranges.empty()) times = selectTimeRanges(times, ranges);
        if (noZero)
            times.erase(std::remove_if(times.begin(), times.end(), [](const io::TimeDir& t) { return t.value == 0; }),
                        times.end());
        if (latest && !times.empty()) times.erase(times.begin(), times.end() - 1);

        PolyMesh& mesh = lc.mesh;
        std::vector<label> sizes;
        for (const auto& p : mesh.patches) sizes.push_back(p.size);
        const label nIn = mesh.nInternalFaces();
        for (std::size_t ti = 0; ti < times.size(); ++ti) {
            const fs::path tdir = fs::path(caseDir) / times[ti].name;
            std::cout << "Time = " << times[ti].name << "\n";
            const fs::path pts = tdir / "polyMesh" / "points";
            if (io::fileExists(pts.string())) {
                const std::vector<PPoint> p = readMeshPointsDouble((tdir / "polyMesh").string());
                if (p.size() != mesh.points.size())
                    throw std::runtime_error(pts.string() + ": " + std::to_string(p.size()) + " points for " +
                                             std::to_string(mesh.points.size()));
                for (std::size_t k = 0; k < p.size(); ++k)
                    mesh.points[k] =
                        Vec3{static_cast<scalar>(p[k][0]), static_cast<scalar>(p[k][1]), static_cast<scalar>(p[k][2])};
                std::cout << "    Read new mesh\n";
            }
            const fs::path pf = tdir / "p";
            if (!io::fileExists(pf.string())) continue;
            std::cout << "Reading volScalarField p\n";
            const io::FieldData fd = io::readField(pf.string(), &lc.extras.patches, &sizes, mesh.nCells);
            const std::vector<double> cells = fd.internalValues(static_cast<std::size_t>(mesh.nCells));
            std::vector<double> boundary(static_cast<std::size_t>(mesh.nBoundaryFaces()), 0.0);
            for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                const Patch& p = mesh.patches[q];
                const io::PatchFieldData& pd = fd.patches[q];
                std::vector<double> v;
                if (pd.hasValue && pd.type != "empty") v = fd.patchValues(q, static_cast<std::size_t>(p.size));
                for (label i = 0; i < p.size; ++i) {
                    const label face = p.start + i;
                    boundary[static_cast<std::size_t>(face - nIn)] =
                        !v.empty() ? v[static_cast<std::size_t>(i)]
                                   : cells[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(face)])];
                }
            }
            // p in Pa (compressible) or p/rho.
            const auto& dims = fd.dimensions.exponents;
            const bool kinematic = !(dims[0] == 1 && dims[1] == -1 && dims[2] == -2 && dims[3] == 0 && dims[4] == 0 &&
                                     dims[5] == 0 && dims[6] == 0);
            std::vector<V> forces, moments;
            lc.movement->forcesAndMoments(
                mesh, [&](label f) { return boundary[static_cast<std::size_t>(f - nIn)]; }, kinematic, forces, moments);
            std::cout << "forces per zone: " << listText(forces, lc.P) << "\n";
            std::cout << "moments per zone: " << listText(moments, lc.P) << "\n";
            if (vtk) {
                long long index = static_cast<long long>(ti);
                if (io::fileExists((tdir / "uniform" / "time").string())) {
                    const io::Dictionary tdict = io::readDictionary((tdir / "uniform" / "time").string());
                    if (tdict.found("index")) index = tdict.get<std::int64_t>("index");
                }
                char name[64];
                std::snprintf(name, sizeof(name), "forces_%06lld.vtp", index);
                std::cout << "    " << name << "\n";
                Vtp w((fs::path(caseDir) / name).string(), lc.P);
                const solvers::LumpedPointState& st = lc.movement->state();
                const std::size_t n = st.points.size();
                w.os << "    <Piece NumberOfPoints='" << n << "' NumberOfVerts='" << n << "'>\n";
                w.points(st.points);
                w.os << "      <Verts>\n";
                w.ints("connectivity", identity(n));
                w.ints("offsets", identity(n, 1));
                w.os << "      </Verts>\n      <PointData>\n";
                if (forces.size() == n) w.floats("forces", 3, forces);
                if (moments.size() == n) w.floats("moments", 3, moments);
                w.os << "      </PointData>\n    </Piece>\n";
                w.end();
            }
        }
        std::cout << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "vela lumpedPointForces: " << e.what() << "\n";
        return 1;
    }
}

// --- lumpedPointMovement -----------------------------------------------------

namespace {

// The response table: response ( { time t; points ..; angles ..; } ... ).
std::vector<std::pair<double, solvers::LumpedPointState>> readResponse(const std::string& path,
                                                                       const io::ParseOptions& opts) {
    const io::Dictionary d = io::readDictionary(path, opts);
    const io::TokenList& toks = d.lookupStream("response");
    std::vector<std::pair<double, solvers::LumpedPointState>> out;
    std::size_t i = 0;
    if (i < toks.size() && toks[i].isLabel()) ++i;
    if (i >= toks.size() || !toks[i].isPunct('('))
        throw std::runtime_error(path + ": response must be a list of dictionaries");
    for (++i; i < toks.size() && !toks[i].isPunct(')');) {
        if (!toks[i].isPunct('{')) throw std::runtime_error(path + ": response: expected '{'");
        std::string body;
        int depth = 0;
        for (; i < toks.size(); ++i) {
            if (toks[i].isPunct('{') && depth++ == 0) continue;
            if (toks[i].isPunct('}') && --depth == 0) break;
            body += toks[i].toString() + " ";
        }
        ++i;
        const std::string where = path + ": response[" + std::to_string(out.size()) + "]";
        const io::Dictionary e = io::parseDictionary(body, where);
        out.emplace_back(e.get<double>("time"), solvers::LumpedPointState::fromDict(e, where));
    }
    return out;
}

}  // namespace

int runLumpedPointMovement(const std::vector<std::string>& args) {
    const char* exe = "lumpedPointMovement";
    try {
        std::string caseDir = ".", responseFile;
        long maxOut = 0, span = 1;
        double relax = 1;
        bool slave = false, removeLock = false;
        for (std::size_t i = 0; i < args.size(); ++i) {
            const std::string& s = args[i];
            if (s == "-case") {
                caseDir = caseOption(args, i);
            } else if (s == "-max") {
                maxOut = std::max(0L, std::stol(caseOption(args, i)));
            } else if (s == "-span") {
                span = std::max(1L, std::stol(caseOption(args, i)));
            } else if (s == "-scale") {
                relax = std::stod(caseOption(args, i));
            } else if (s == "-slave") {
                slave = true;
            } else if (s == "-removeLock") {
                removeLock = true;
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela lumpedPointMovement [-case <dir>] [-max N] [-span N] [-scale factor]\n"
                             "                                [-slave] [-removeLock] <responseFile>\n"
                             "Write VTK files of every span-th state of a response table (state_<n>.vtp,\n"
                             "geom_<n>.vtp), or with -slave answer a running case's lumpedPointDisplacement\n"
                             "exchanges with them, as OpenFOAM's lumpedPointMovement does.\n";
                return 0;
            } else if (s == "-parallel") {
                io::refuse(exe, s + " is not supported");
            } else if (!s.empty() && s[0] == '-') {
                throw std::runtime_error("unknown option " + s + " (vela lumpedPointMovement -help)");
            } else if (responseFile.empty()) {
                responseFile = s;
            } else {
                throw std::runtime_error("unexpected argument " + s);
            }
        }
        if (responseFile.empty()) throw std::runtime_error("expected a response file (vela lumpedPointMovement -help)");

        LumpedCase lc;
        if (const int rc = lc.load(caseDir, !slave)) return rc;
        // The relative response file is relative to the working directory.
        const auto table = readResponse(responseFile, lc.c->parseOptions());
        std::cout << "Using response table with " << table.size() << " entries\n";
        std::cout << "Increment input by " << span << "\n";
        if (maxOut) std::cout << "Stopping after " << maxOut << " outputs\n";

        if (slave) {
            std::cout << "Running as slave responder\n";
            // The movement settings without the mesh (no patches needed).
            const io::Dictionary dict = io::readDictionary(
                (fs::path(caseDir) / "system" / "lumpedPointMovement").string(), lc.c->parseOptions());
            const io::Dictionary& comm = dict.subDict("communication");
            std::string commsDir = comm.get<std::string>("commsDir");
            for (const char* var : {"${FOAM_CASE}", "$FOAM_CASE", "<case>"}) {
                const std::size_t k = commsDir.find(var);
                if (k != std::string::npos) commsDir.replace(k, std::string(var).size(), lc.c->dir());
            }
            if (fs::path(commsDir).is_relative()) commsDir = (fs::path(caseDir) / commsDir).string();
            const fs::path lock = fs::path(commsDir) / "OpenFOAM.lock";
            const fs::path input = fs::path(commsDir) / comm.get<std::string>("inputName");
            const std::string inFmt = comm.get<std::string>("inputFormat");
            if (inFmt != "plain" && inFmt != "dictionary")
                throw std::runtime_error("system/lumpedPointMovement: communication/inputFormat " + inFmt +
                                         " (plain or dictionary)");
            const bool plain = inFmt == "plain";
            std::vector<double> axisList = dict.get<std::vector<double>>("axis");
            const std::vector<double> locations = dict.get<std::vector<double>>("locations");
            if (axisList.size() != 3) throw std::runtime_error("system/lumpedPointMovement: axis must be a vector");
            solvers::LumpedPointState state0;
            for (double l : locations) {
                state0.points.push_back({l * axisList[0], l * axisList[1], l * axisList[2]});
                state0.angles.push_back({0, 0, 0});
            }
            fs::create_directories(commsDir);
            const auto useMaster = [&]() {
                if (!fs::exists(lock)) {
                    std::ofstream os(lock);
                    os << "status=openfoam\n";
                }
            };
            bool master = false;  // the run state: the solver's turn
            long count = 0;
            for (std::size_t index = 0; index < table.size(); index += static_cast<std::size_t>(span)) {
                std::cout << exe << ": waiting for master" << std::endl;
                if (!master) {
                    useMaster();
                    master = true;
                }
                // Wait until the solver removes the lock file; stop if it
                // says done.
                bool done = false;
                while (fs::exists(lock)) {
                    std::ifstream in(lock);
                    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
                    if (content.find("done") != std::string::npos) {
                        done = true;
                        break;
                    }
                    std::this_thread::sleep_for(std::chrono::milliseconds(20));
                }
                if (done) {
                    std::cout << exe << ": stopping status=done was detected" << std::endl;
                    break;
                }
                solvers::LumpedPointState state = table[index].second;
                state.relax(relax, state0);
                {
                    std::ofstream os(input);
                    if (!os) throw std::runtime_error("cannot write " + input.string());
                    state.write(os, plain, lc.P, plain ? nullptr : &table[index].first);
                }
                std::cout << exe << ": updated to state " << index << " - switch to master" << std::endl;
                useMaster();
                if (maxOut && ++count >= maxOut) {
                    std::cout << exe << ": stopping after " << maxOut << " outputs" << std::endl;
                    break;
                }
            }
            if (removeLock) {
                std::cout << exe << ": removing lock file" << std::endl;
                std::error_code ec;
                fs::remove(lock, ec);
                master = false;
            }
            // The coupler's shutdown in the master state.
            if (master && fs::is_directory(commsDir)) {
                std::ofstream os(lock);
                os << "status=done\n";
            }
        } else {
            const fs::path out = fs::path(caseDir);
            writeGeomVtp((out / "geom_init.vtp").string(), lc, lc.movement->state());
            long index = 0;
            for (std::size_t i = 0; i < table.size(); ++i) {
                if (i % static_cast<std::size_t>(span) != 0) continue;
                solvers::LumpedPointState state = table[i].second;
                state.relax(relax, lc.movement->state0());
                std::cout << "output [" << i << "/" << table.size() << "]\n";
                char name[64];
                std::snprintf(name, sizeof(name), "state_%06ld.vtp", index);
                std::cout << "    " << name << "\n";
                writeStateVtp((out / name).string(), state, lc.movement->axis(), lc.P);
                std::snprintf(name, sizeof(name), "geom_%06ld.vtp", index);
                std::cout << "    " << name << "\n";
                writeGeomVtp((out / name).string(), lc, state);
                ++index;
                if (maxOut && index > maxOut) {
                    std::cout << "stopping output after " << maxOut << " outputs\n";
                    break;
                }
            }
        }
        std::cout << exe << ": finishing\n\nEnd\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "vela lumpedPointMovement: " << e.what() << "\n";
        return 1;
    }
}

}  // namespace vela::utilities

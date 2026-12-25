// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setAlphaField`: OpenFOAM v1912's setAlphaField, reproduced from its
// observed output. A volume fraction field is set from a plane, sphere,
// cylinder or sine wave (system/setAlphaFieldDict):
//
//  - The shape gives a signed value at every mesh point, positive inside
//    the phase: sphere r - |x - o|, cylinder r - (distance to the axis),
//    plane -(x - o).n, sin A sin(2 pi (x - o).d / period) - (x - o).up
//    (plane and sin directions normalised; the cylinder's used as given,
//    r - sqrt(|x - o|^2 - ((x - o).d)^2)).
//  - Point values within 1e-14 of zero count as on the surface. Cells
//    with no point strictly outside get 1, cells with no point strictly
//    inside keep their value.
//    A cut cell gets the volume of its inside part over the cell volume:
//    each face is cut along its edges (linear interpolation of the point
//    values), and the inside part is closed by the polygon of the cut
//    points. Volumes are OpenFOAM's (face centre / area vectors, pyramids
//    from the mean face centre).
//  - Patch values: a cut boundary face takes its inside area fraction, a
//    face with every point inside 0 (sic), other faces keep their value;
//    here the raw values are used, an exact zero counting as inside.
//    The field is written with 18 digits whatever writePrecision is.
//
// Results agree with OpenFOAM to round-off. Cut cells with warped faces
// (OpenFOAM treats them differently) and faces cut more than once are
// refused.
//
// In the OpenFOAM v2412 dialect it is v2412's setAlphaField: the implicit
// functions (plane with `normal`, sphere, cylinder with a normalised
// direction, sin with a phase, ellipsoid (registered by v2412 as
// ellipsoidImplicitFunction), paraboloid, composedFunction) and
// cutCellIso/cutFaceIso with v2412's arithmetic, so the values agree to the
// last bit. Uncut cells get 0 or 1; every boundary face takes its inside
// area fraction; `invert` flips the field; v2412's log.
#include "vela/utilities/set_alpha_field.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "setAlphaField";

struct D3 {
    double x = 0, y = 0, z = 0;
};
D3 operator+(D3 a, D3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
D3 operator-(D3 a, D3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
D3 operator*(double s, D3 a) { return {s * a.x, s * a.y, s * a.z}; }
double dot(D3 a, D3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
D3 cross(D3 a, D3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double mag(D3 a) { return std::sqrt(dot(a, a)); }

struct CA {
    D3 centre, area;
};

// OpenFOAM's face centre and area vector.
CA faceCentreArea(const std::vector<D3>& p) {
    const std::size_t n = p.size();
    if (n == 3) return {(1.0 / 3.0) * (p[0] + p[1] + p[2]), 0.5 * cross(p[1] - p[0], p[2] - p[0])};
    D3 est = p[0];
    for (std::size_t k = 1; k < n; ++k) est = est + p[k];
    est = (1.0 / static_cast<double>(n)) * est;
    D3 sumN, sumAc;
    double sumA = 0;
    for (std::size_t k = 0; k < n; ++k) {
        const D3& a = p[k];
        const D3& b = p[(k + 1) % n];
        const D3 c = a + b + est;
        const D3 nn = cross(b - a, est - a);
        const double aa = mag(nn);
        sumN = sumN + nn;
        sumA += aa;
        sumAc = sumAc + aa * c;
    }
    if (sumA < 1e-300) return {est, D3{}};
    return {(1.0 / 3.0) * ((1.0 / sumA) * sumAc), 0.5 * sumN};
}

// OpenFOAM's volume of a closed polyhedron given its outward faces.
double volumeOf(const std::vector<CA>& fs) {
    D3 est;
    for (const CA& f : fs) est = est + f.centre;
    est = (1.0 / static_cast<double>(fs.size())) * est;
    double vol = 0;
    for (const CA& f : fs) vol += dot(f.area, f.centre - est);
    return vol / 3.0;
}

D3 vecOf(const io::Dictionary& d, const std::string& key) {
    const auto a = d.get<std::array<double, 3>>(key);
    return {a[0], a[1], a[2]};
}

D3 unit(D3 a, const std::string& what) {
    const double m = mag(a);
    if (!(m > 0)) throw std::runtime_error(what + " has zero length");
    return (1.0 / m) * a;
}

// ---- OpenFOAM v2412: implicit functions and cutCellIso ----

constexpr double kRootVSmall = 1e-150;
constexpr double kVSmall = 1e-300;

D3 divide(D3 a, double s) { return {a.x / s, a.y / s, a.z / s}; }

// vector::normalise: zero below ROOTVSMALL, else divided by the magnitude.
D3 normalise2412(D3 a) {
    const double m = mag(a);
    return m < kRootVSmall ? D3{} : divide(a, m);
}

// v2412's implicit functions (alphaFieldFunctions), positive inside.
struct ImplicitFunction {
    std::string type, mode;
    D3 origin, dir, up, semi, coeffs;
    double radius = 0, scale = 1, period = 1, phase = 0, amplitude = 0;
    double proj[9] = {};
    std::vector<ImplicitFunction> parts;

    static ImplicitFunction read(const io::Dictionary& d) {
        ImplicitFunction f;
        f.type = d.get<std::string>("type");
        if (f.type == "plane") {
            f.origin = vecOf(d, "origin");
            f.dir = normalise2412(vecOf(d, "normal"));
        } else if (f.type == "sphere" || f.type == "cylinder") {
            f.origin = vecOf(d, "origin");
            f.radius = d.get<double>("radius");
            f.scale = d.found("scale") ? d.get<double>("scale") : 1.0;
            if (f.type == "cylinder") {
                f.dir = normalise2412(vecOf(d, "direction"));
                const double a[3] = {f.dir.x, f.dir.y, f.dir.z};
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j) f.proj[3 * i + j] = (i == j ? 1.0 : 0.0) - a[i] * a[j];
            }
        } else if (f.type == "sin") {
            f.period = d.get<double>("period");
            f.phase = d.found("phase") ? d.get<double>("phase") : 0.0;
            f.amplitude = d.get<double>("amplitude");
            f.up = normalise2412(vecOf(d, "up"));
            f.dir = normalise2412(vecOf(d, "direction"));
            f.origin = vecOf(d, "origin");
        } else if (f.type == "ellipsoidImplicitFunction") {  // (v2412 registers it under this name)
            f.semi = vecOf(d, "semiAxis");
        } else if (f.type == "paraboloid") {
            f.coeffs = vecOf(d, "coeffs");
        } else if (f.type == "composedFunction") {
            f.mode = d.get<std::string>("mode");
            if (f.mode != "add" && f.mode != "subtract" && f.mode != "minDist" && f.mode != "intersect")
                throw std::runtime_error(f.mode + " is not in enumeration: 4(add subtract minDist intersect)");
            for (const io::Entry* e : d.subDict("composedFunction").entries()) {
                if (!e->isDict()) throw std::runtime_error("Entry " + e->keyword() + " is not a dictionary");
                f.parts.push_back(read(e->dict()));
            }
            if (f.parts.empty()) io::refuse(kTool, "an empty composedFunction");
        } else {
            throw std::runtime_error("Unknown implicitFunction type " + f.type +
                                     "\n\nValid implicitFunction types :\n\n7(composedFunction cylinder "
                                     "ellipsoidImplicitFunction paraboloid plane sin sphere)");
        }
        return f;
    }

    double value(const D3& p) const {
        if (type == "plane") {
            const D3 m{-dir.x, -dir.y, -dir.z};
            return dot(m, origin - p);
        }
        if (type == "sphere") return (-mag(p - origin) + radius) * scale;
        if (type == "cylinder") {
            const D3 v = p - origin;
            const D3 q{proj[0] * v.x + proj[1] * v.y + proj[2] * v.z, proj[3] * v.x + proj[4] * v.y + proj[5] * v.z,
                       proj[6] * v.x + proj[7] * v.y + proj[8] * v.z};
            return (-mag(q) + radius) * scale;
        }
        if (type == "sin") {
            constexpr double kPi = 3.14159265358979323846;
            const D3 v = p - origin;
            const double x = dot(v, dir);
            const double z = dot(v, D3{-up.x, -up.y, -up.z});
            return z - amplitude * std::sin(2 * kPi * x / period + phase);
        }
        if (type == "ellipsoidImplicitFunction") {
            const double a = (p.x - origin.x) / semi.x, b = (p.y - origin.y) / semi.y, c = (p.z - origin.z) / semi.z;
            return -std::sqrt(a * a + b * b + c * c) + 1;
        }
        if (type == "paraboloid") return coeffs.x * (p.x * p.x) + coeffs.y * p.x * p.y + coeffs.z * (p.y * p.y) - p.z;
        // composedFunction
        std::vector<double> v;
        for (const ImplicitFunction& f : parts) v.push_back(f.value(p));
        std::size_t k = 0;
        if (mode == "minDist") {
            for (std::size_t i = 1; i < v.size(); ++i)
                if (std::abs(v[i]) < std::abs(v[k])) k = i;
        } else if (mode == "add") {
            for (std::size_t i = 1; i < v.size(); ++i)
                if (v[k] < v[i]) k = i;
        } else if (mode == "intersect") {
            for (std::size_t i = 1; i < v.size(); ++i)
                if (v[i] < v[k]) k = i;
        } else {  // subtract: the smallest of the others, if below the first and the first is >= 0
            if (v.size() < 2) return v[0];
            std::size_t m = 1;
            for (std::size_t i = 2; i < v.size(); ++i)
                if (v[i] < v[m]) m = i;
            k = (v[m] < v[0] && v[0] >= 0) ? m : 0;
        }
        return v[k];
    }
};

// cutFace::calcSubFaceCentreAndArea.
void subFaceCentreArea(const std::vector<D3>& p, D3& centre, D3& area) {
    const std::size_t n = p.size();
    if (n == 3) {
        centre = (1.0 / 3.0) * ((p[0] + p[1]) + p[2]);
        area = 0.5 * cross(p[1] - p[0], p[2] - p[0]);
        return;
    }
    D3 fc = p[0];
    for (std::size_t k = 1; k < n; ++k) fc = fc + p[k];
    fc = divide(fc, static_cast<double>(n));
    D3 sumN, sumAc;
    double sumA = 0;
    for (std::size_t k = 0; k < n; ++k) {
        const D3& next = p[(k + 1) % n];
        const D3 c = (p[k] + next) + fc;
        const D3 nn = cross(next - p[k], fc - p[k]);
        const double a = mag(nn);
        sumN = sumN + nn;
        sumA += a;
        sumAc = sumAc + a * c;
    }
    if (sumA < kRootVSmall) {
        centre = fc;
        area = D3{};
    } else {
        centre = divide((1.0 / 3.0) * sumAc, sumA);
        area = 0.5 * sumN;
    }
}

// cutFaceIso::calcSubFace at cut value 0: -1 inside ("below"), 1 outside,
// 0 cut; the inside part's centre and area, and the cut's points.
struct SubFace {
    int status = -1;
    D3 centre, area;
    std::vector<D3> surface;
};

SubFace subFace2412(const PolyMesh& mesh, label fi, const std::vector<D3>& pts, const std::vector<double>& f,
                    const std::vector<D3>& faceCentres, const std::vector<D3>& faceAreas) {
    SubFace r;
    const label n = mesh.faceSize(fi);
    const label* v = mesh.face(fi);
    std::vector<double> st(static_cast<std::size_t>(n));
    label inLiquid = 0, first = -1;
    for (label i = 0; i < n; ++i) {
        double x = f[static_cast<std::size_t>(v[i])] - 0.0;
        if (std::abs(x) < 10 * 1e-15) x = 0;
        st[static_cast<std::size_t>(i)] = x;
        if (x > 10 * 1e-15) {
            ++inLiquid;
            if (first == -1) first = i;
        }
    }
    if (inLiquid == n) {
        r.status = -1;
        r.centre = faceCentres[static_cast<std::size_t>(fi)];
        r.area = faceAreas[static_cast<std::size_t>(fi)];
        return r;
    }
    if (inLiquid == 0) {
        r.status = 1;
        return r;
    }
    std::vector<D3> sub;
    for (label i = first; i < first + n; ++i) {
        const label idx = i % n, nextIdx = (i + 1) % n;
        const double a = st[static_cast<std::size_t>(idx)], b = st[static_cast<std::size_t>(nextIdx)];
        const D3& pa = pts[static_cast<std::size_t>(v[idx])];
        if (a > 0) {
            sub.push_back(pa);
        } else if (a == 0) {
            sub.push_back(pa);
            r.surface.push_back(pa);
        }
        if ((a < 0 && b > 0) || (a > 0 && b < 0)) {
            const D3 dirv = pts[static_cast<std::size_t>(v[nextIdx])] - pa;
            const double w = (0.0 - a) / (b - a);
            const D3 x = pa + w * dirv;
            sub.push_back(x);
            r.surface.push_back(x);
        }
    }
    if (sub.size() >= 3) {
        r.status = 0;
        subFaceCentreArea(sub, r.centre, r.area);
    } else {
        r.status = -1;  // (centre and area stay zero)
    }
    return r;
}

D3 average(const std::vector<D3>& v) {
    D3 s;
    for (const D3& x : v) s = s + x;
    return divide(s, static_cast<double>(v.size()));
}

double signOf(double x) { return x >= 0 ? 1.0 : -1.0; }

// cutCellIso::calcSubCell at cut value 0 -> the cell's volume of fluid.
double cellVof2412(const PolyMesh& mesh, const std::vector<label>& faces, double vol, const std::vector<D3>& pts,
                   const std::vector<double>& f, const std::vector<D3>& faceCentres, const std::vector<D3>& faceAreas) {
    bool fullyBelow = true, fullyAbove = true;
    label nBelow = 0;
    std::vector<D3> centres, areas;
    std::vector<std::vector<D3>> edges;
    for (label fi : faces) {
        SubFace sf = subFace2412(mesh, fi, pts, f, faceCentres, faceAreas);
        if (sf.status == 0) {
            centres.push_back(sf.centre);
            areas.push_back(sf.area);
            edges.push_back(std::move(sf.surface));
            fullyBelow = fullyAbove = false;
        } else if (sf.status == -1) {
            centres.push_back(sf.centre);
            areas.push_back(sf.area);
            fullyAbove = false;
            ++nBelow;
        } else {
            fullyBelow = false;
        }
    }
    if (fullyAbove) return 0;
    if (fullyBelow) return 1;
    // calcGeomDataCutFace
    const D3 subCentre = average(centres);
    D3 fc;
    label np = 0;
    for (const auto& e : edges)
        for (const D3& p : e) {
            fc = fc + p;
            ++np;
        }
    if (np > 0) fc = divide(fc, static_cast<double>(np));
    D3 sumN, sumAc;
    double sumA = 0;
    for (const auto& e : edges)
        for (std::size_t k = 0; k + 1 < e.size(); ++k) {
            const D3& next = e[k + 1];
            const D3 c = (e[k] + next) + fc;
            const D3 nn = cross(next - e[k], fc - e[k]);
            const double a = mag(nn);
            sumN = sumN + signOf(dot(nn, sumN)) * nn;
            sumA += a;
            sumAc = sumAc + a * c;
        }
    D3 faceCentre, faceArea;
    if (sumA < kRootVSmall) {
        faceCentre = fc;
    } else {
        faceCentre = divide((1.0 / 3.0) * sumAc, sumA);
        faceArea = 0.5 * sumN;
    }
    if (dot(faceArea, faceCentre - subCentre) >= 0) faceArea = -1.0 * faceArea;
    if (mag(faceArea) < kRootVSmall) return nBelow == 0 ? 0.0 : 1.0;
    centres.push_back(faceCentre);
    areas.push_back(faceArea);
    // calcCellData
    const D3 cEst = average(centres);
    double v = 0;
    for (std::size_t i = 0; i < centres.size(); ++i) v += std::max(std::abs(dot(areas[i], centres[i] - cEst)), kVSmall);
    v /= 3;
    return v / vol;
}

}  // namespace

int runSetAlphaField(const std::vector<std::string>& args) {
    std::string caseDir = ".", dictArg;
    try {
        for (std::size_t i = 0; i < args.size(); ++i) {
            const std::string& s = args[i];
            const bool more = i + 1 < args.size();
            if (s == "-case" && more) {
                caseDir = args[++i];
            } else if (s == "-dict" && more) {
                dictArg = args[++i];
            } else if (s == "-decomposeParDict" && more) {
                ++i;  // only read in parallel runs
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela setAlphaField [-case <dir>] [-dict <file>]\n"
                             "Set a volume fraction field from a plane, sphere, cylinder or sine wave\n"
                             "(system/setAlphaFieldDict), as OpenFOAM's setAlphaField does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela setAlphaField -help)");
            }
        }
        const fs::path root(caseDir);
        io::ControlDict control;
        try {
            control = io::readControlDict(caseDir);
        } catch (const std::exception& e) {
            io::refuse(kTool, std::string("cannot read the controlDict as OpenFOAM does: ") + e.what());
        }
        const io::WriteOptions wo = control.writeOptions();
        const double t0 = control.startFrom == "startTime" ? control.startTime : 0.0;
        io::TimeDir now{t0, io::timeName(t0, control)};
        if (control.startFrom != "startTime" && !io::listTimes(caseDir).empty())
            now = io::startTimeDir(caseDir, control);
        std::error_code ec;
        for (const io::TimeDir& td : io::listTimes(caseDir))
            if (fs::exists(root / td.name / "polyMesh" / "points", ec) ||
                fs::exists(root / td.name / "polyMesh" / "faces", ec))
                io::refuse(kTool, "a mesh in time directory " + td.name);
        const bool esi2412 = !io::foundationDialect() && io::esiVersion() >= 2412;
        std::cout << "Create time\n\n";
        if (esi2412) printOptimisationSwitches(control, kTool);
        std::cout << "Create mesh for time = " << now.name << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir, "");
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras, false);
        std::vector<D3> pts;
        {
            std::string resolved;
            io::Lexer lx(io::readFileContents((fs::path(pmDir) / "points").string(), &resolved), resolved);
            io::FileHeader h;
            if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
            const std::vector<double> xyz = lx.readScalarList(3);
            for (std::size_t i = 0; i + 2 < xyz.size(); i += 3) pts.push_back({xyz[i], xyz[i + 1], xyz[i + 2]});
        }
        if (static_cast<label>(pts.size()) != mesh.nPoints()) throw std::runtime_error("points: unexpected size");

        // The dictionary.
        // -dict: another dictionary, relative to the case (OpenFOAM's
        // IOobject::selectIO; a directory holds setAlphaFieldDict). The log
        // names its file.
        fs::path dictPath = root / "system" / "setAlphaFieldDict";
        std::string dictName = "setAlphaFieldDict";
        if (!dictArg.empty()) {
            fs::path p(dictArg);
            if (p.is_relative()) p = root / p;
            std::error_code dec;
            if (fs::is_directory(p, dec)) p /= "setAlphaFieldDict";
            dictPath = p;
            dictName = p.filename().string();
        }
        std::cout << "Reading " << dictName << (esi2412 ? "\n" : "\n\n");
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary d = io::readDictionary(dictPath.string(), po);
        const std::string fieldName = d.get<std::string>("field");
        const std::string type = d.get<std::string>("type");
        if (!esi2412 && type != "plane" && type != "sphere" && type != "cylinder" && type != "sin")
            throw std::runtime_error(type + " is not in enumeration: 4(plane sphere cylinder sin)");

        // The field.
        const fs::path fieldPath = root / now.name / fieldName;
        std::cout << "Reading field " << fieldName << "\n\n";
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);
        io::FieldData f;
        try {
            f = io::readField(fieldPath.string(), &extras.patches, &sizes, mesh.nCells, po);
        } catch (const io::UnsupportedError&) {
            throw;
        } catch (const std::exception& e) {
            io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
        }
        if (f.className != "volScalarField")
            io::refuse(kTool, fieldPath.string() + ": " + f.className + " (a volScalarField is needed)");
        const std::vector<double> old = f.internalValues(static_cast<std::size_t>(mesh.nCells));

        if (esi2412) {
            // v2412: the implicit function's value at every point, then
            // cutCellIso on every cell and cutFaceIso on every boundary face.
            const bool invert = d.found("invert") && d.get<bool>("invert");
            if (d.found("writeOBJ") && d.get<bool>("writeOBJ")) io::refuse(kTool, "writeOBJ");
            const ImplicitFunction func = ImplicitFunction::read(d);
            std::vector<double> fv(pts.size());
            for (std::size_t i = 0; i < pts.size(); ++i) fv[i] = func.value(pts[i]);
            const MeshGeometry g = computeGeometry(mesh);
            std::vector<D3> fcs, fas;
            for (const Vec3& x : g.faceCentres) fcs.push_back({double(x.x), double(x.y), double(x.z)});
            for (const Vec3& x : g.faceAreas) fas.push_back({double(x.x), double(x.y), double(x.z)});
            std::vector<std::vector<label>> cells(static_cast<std::size_t>(mesh.nCells));
            for (label fi = 0; fi < mesh.nFaces(); ++fi)
                cells[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(fi)])].push_back(fi);
            for (label fi = 0; fi < mesh.nInternalFaces(); ++fi)
                cells[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(fi)])].push_back(fi);
            std::vector<double> alpha(static_cast<std::size_t>(mesh.nCells));
            for (label c = 0; c < mesh.nCells; ++c) {
                const double v = cellVof2412(mesh, cells[static_cast<std::size_t>(c)],
                                             double(g.cellVolumes[static_cast<std::size_t>(c)]), pts, fv, fcs, fas);
                alpha[static_cast<std::size_t>(c)] = std::min(std::max(v, 0.0), 1.0);
                if (invert) alpha[static_cast<std::size_t>(c)] = 1 - alpha[static_cast<std::size_t>(c)];
            }
            io::WriteOptions fo = wo;
            fo.precision = 18;
            for (std::size_t p = 0; p < f.patches.size(); ++p) {
                io::PatchFieldData& pd = f.patches[p];
                const Patch& mp = mesh.patches[p];
                std::vector<double> pi;
                for (label i = 0; i < mp.size; ++i)
                    pi.push_back(old[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(mp.start + i)])]);
                bool owner = true;
                if (const io::Entry* e = extras.patches[p].dict.findEntry("neighbourPatch", false, false))
                    if (e->isStream() && !e->stream().empty())
                        for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                            if (mesh.patches[q].name == e->stream()[0].text) owner = p < q;
                try {
                    writtenForm(pd, pi, 1, mp.size, owner, fo, fieldPath.string() + ": patch " + mp.name, kTool,
                                f.name);
                } catch (const io::UnsupportedError&) {
                    throw;
                } catch (const std::exception& e) {
                    io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
                }
                if (pd.type != "cyclicAMI" && noValuePatchTypes().count(pd.type)) pd.hasValue = false;
                if (pd.hasValue && mp.size > 0) {
                    if (invert && pd.type != "fixedValue" && pd.type != "calculated" && pd.type != "inletOutlet" &&
                        pd.type != "outletInlet" && pd.type != "mixed")
                        io::refuse(kTool, "invert with a " + pd.type + " patch (" + mp.name + ")");
                    std::vector<double> full(static_cast<std::size_t>(mp.size));
                    for (label i = 0; i < mp.size; ++i) {
                        const label fi = mp.start + i;
                        const SubFace sf = subFace2412(mesh, fi, pts, fv, fcs, fas);
                        double x = mag(sf.area) / mag(fas[static_cast<std::size_t>(fi)]);
                        // (`alpha = 1 - alpha` leaves fixedValue patches as
                        // they were: their assignment does nothing.)
                        if (invert && pd.type != "fixedValue") x = 1 - x;
                        full[static_cast<std::size_t>(i)] = x;
                    }
                    if (pd.valueInPlace) {
                        pd.dict.setText("value", entryText(full, 1, "scalar", fo));
                    } else {
                        pd.valueUniform = allSame(full, 1);
                        pd.value = pd.valueUniform ? std::vector<double>{full[0]} : full;
                    }
                }
                if (mp.size == 0 && pd.hasValue) io::refuse(kTool, "patch " + mp.name + ": a value on an empty patch");
            }
            f.internalUniform = allSame(alpha, 1);
            f.internal = f.internalUniform ? std::vector<double>{alpha.empty() ? 0.0 : alpha[0]} : alpha;
            f.extra = io::Dictionary();
            std::cout << "Writing new alpha field " << fieldName << "\n";
            io::writeField(fieldPath.string(), f, now.name, fo);
            double sav = 0, mn = alpha.empty() ? 0 : alpha[0], mx = mn;
            for (label c = 0; c < mesh.nCells; ++c) {
                sav += double(g.cellVolumes[static_cast<std::size_t>(c)]) * alpha[static_cast<std::size_t>(c)];
                mn = std::min(mn, alpha[static_cast<std::size_t>(c)]);
                mx = std::max(mx, alpha[static_cast<std::size_t>(c)]);
            }
            std::ostringstream os;
            os << std::setprecision(wo.precision > 0 ? wo.precision : 6) << "sum(alpha*V):" << sav
               << ", 1-max(alpha1): " << 1 - mx << " min(alpha1): " << mn;
            std::cout << os.str() << "\n\nEnd\n\n";
            return 0;
        }

        // Point values, positive inside.
        std::cout << "Processing type '" << type << "'\n\n";
        const D3 o = vecOf(d, "origin");
        std::vector<double> fp(pts.size());
        if (type == "sphere") {
            const double r = d.get<double>("radius");
            for (std::size_t i = 0; i < pts.size(); ++i) fp[i] = r - mag(pts[i] - o);
        } else if (type == "cylinder") {
            // The direction is used as given (OpenFOAM stops with a floating
            // point exception when it is not a unit vector and a point's
            // squared distance comes out negative).
            const double r = d.get<double>("radius");
            const D3 ax = vecOf(d, "direction");
            for (std::size_t i = 0; i < pts.size(); ++i) {
                const D3 x = pts[i] - o;
                const double a = dot(x, ax);
                const double q = dot(x, x) - a * a;
                if (q < 0)
                    throw std::runtime_error(
                        "cylinder direction: floating point exception (the direction is not a unit vector)");
                fp[i] = r - std::sqrt(q);
            }
        } else if (type == "plane") {
            const D3 n = unit(vecOf(d, "direction"), "direction");
            for (std::size_t i = 0; i < pts.size(); ++i) fp[i] = -dot(pts[i] - o, n);
        } else {
            const D3 dir = unit(vecOf(d, "direction"), "direction");
            const D3 up = unit(vecOf(d, "up"), "up");
            const double period = d.get<double>("period");
            const double amp = d.get<double>("amplitude");
            constexpr double kPi = 3.14159265358979323846;
            for (std::size_t i = 0; i < pts.size(); ++i) {
                const D3 x = pts[i] - o;
                fp[i] = amp * std::sin(2 * kPi * dot(x, dir) / period) - dot(x, up);
            }
        }
        // Values within 1e-14 of zero count as on the surface: a cell is cut
        // only when it has points strictly on both sides.
        // Boundary faces use the raw values (exact zeros moved inside).
        std::vector<double> fface = fp;
        for (double& x : fface)
            if (x == 0) x = 1e-14;
        for (double& x : fp)
            if (std::abs(x) < 1e-14) x = 0;
        auto inside = [&](label v) { return fp[static_cast<std::size_t>(v)] > 0; };
        auto outside = [&](label v) { return fp[static_cast<std::size_t>(v)] < 0; };

        // Cell faces, outward.
        std::vector<std::vector<std::pair<label, bool>>> cellFaces(static_cast<std::size_t>(mesh.nCells));
        for (label fi = 0; fi < mesh.nFaces(); ++fi)
            cellFaces[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(fi)])].push_back({fi, false});
        for (label fi = 0; fi < mesh.nInternalFaces(); ++fi)
            cellFaces[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(fi)])].push_back({fi, true});
        auto faceVerts = [&](label fi, bool flip) {
            std::vector<label> q(mesh.face(fi), mesh.face(fi) + mesh.faceSize(fi));
            if (flip) std::reverse(q.begin(), q.end());
            return q;
        };
        using Edge = std::pair<label, label>;
        auto cutPoint = [&](label a, label b) {
            if (a > b) std::swap(a, b);
            const double fa = fp[static_cast<std::size_t>(a)], fb = fp[static_cast<std::size_t>(b)];
            const double lam = (0 - fa) / (fb - fa);
            const D3& pa = pts[static_cast<std::size_t>(a)];
            return pa + lam * (pts[static_cast<std::size_t>(b)] - pa);
        };

        std::vector<double> alpha(static_cast<std::size_t>(mesh.nCells));
        for (label c = 0; c < mesh.nCells; ++c) {
            const auto& cf = cellFaces[static_cast<std::size_t>(c)];
            bool any = false, all = true;
            for (const auto& [fi, flip] : cf)
                for (label k = 0; k < mesh.faceSize(fi); ++k) {
                    const label v = mesh.face(fi)[k];
                    any = any || inside(v);
                    all = all && !outside(v);
                }
            if (all || !any) {
                // Cells with no point inside keep their value.
                alpha[static_cast<std::size_t>(c)] = all ? 1.0 : old[static_cast<std::size_t>(c)];
                continue;
            }
            std::vector<CA> full, part;
            std::map<Edge, D3> cuts;
            std::map<Edge, Edge> next;  // isoface chain
            Edge start{-1, -1};
            for (const auto& [fi, flip] : cf) {
                const std::vector<label> q = faceVerts(fi, flip);
                std::vector<D3> fpts, poly;
                std::vector<std::pair<Edge, bool>> crossings;  // edge, leaving the inside
                for (std::size_t k = 0; k < q.size(); ++k) {
                    const label a = q[k], b = q[(k + 1) % q.size()];
                    fpts.push_back(pts[static_cast<std::size_t>(a)]);
                    if (inside(a)) poly.push_back(pts[static_cast<std::size_t>(a)]);
                    if (inside(a) != inside(b)) {
                        const Edge e{std::min(a, b), std::max(a, b)};
                        const D3 x = cutPoint(a, b);
                        poly.push_back(x);
                        cuts[e] = x;
                        crossings.push_back({e, inside(a)});
                    }
                }
                const CA fa = faceCentreArea(fpts);
                full.push_back(fa);
                if (crossings.size() > 2)
                    io::refuse(kTool,
                               "cell " + std::to_string(c) + ": face " + std::to_string(fi) + " is cut more than once");
                if (!crossings.empty()) {
                    // A warped face: OpenFOAM's cut differs from the polygon's.
                    const double am = mag(fa.area);
                    const D3 n = (1.0 / am) * fa.area;
                    for (const D3& x : fpts)
                        if (std::abs(dot(x - fa.centre, n)) > 1e-10 * std::sqrt(am))
                            io::refuse(kTool, "cell " + std::to_string(c) + ": cut face " + std::to_string(fi) +
                                                  " is not planar");
                    const Edge from = crossings[0].second ? crossings[0].first : crossings[1].first;
                    const Edge to = crossings[0].second ? crossings[1].first : crossings[0].first;
                    next[from] = to;
                    if (start.first < 0) start = from;
                }
                if (poly.size() >= 3) part.push_back(faceCentreArea(poly));
            }
            // The cut polygon, closing the inside part.
            std::vector<D3> iso;
            Edge e = start;
            do {
                iso.push_back(cuts.at(e));
                auto it = next.find(e);
                if (it == next.end() || iso.size() > next.size())
                    io::refuse(kTool, "cell " + std::to_string(c) + ": the cut is not a single loop");
                e = it->second;
            } while (e != start);
            if (iso.size() != next.size())
                io::refuse(kTool, "cell " + std::to_string(c) + ": the cut is not a single loop");
            CA ic = faceCentreArea(iso);
            D3 sumA;
            for (const CA& x : part) sumA = sumA + x.area;
            if (dot(ic.area, sumA) > 0) ic.area = -1.0 * ic.area;
            part.push_back(ic);
            alpha[static_cast<std::size_t>(c)] = volumeOf(part) / volumeOf(full);
        }

        // Summary line, at the write precision as OpenFOAM's Info.
        {
            double sv = 0, sav = 0, mn = alpha.empty() ? 0 : alpha[0], mx = mn;
            for (label c = 0; c < mesh.nCells; ++c) {
                std::vector<CA> full;
                for (const auto& [fi, flip] : cellFaces[static_cast<std::size_t>(c)]) {
                    std::vector<D3> fpts;
                    for (label v : faceVerts(fi, flip)) fpts.push_back(pts[static_cast<std::size_t>(v)]);
                    full.push_back(faceCentreArea(fpts));
                }
                const double v = volumeOf(full);
                sv += v;
                sav += alpha[static_cast<std::size_t>(c)] * v;
                mn = std::min(mn, alpha[static_cast<std::size_t>(c)]);
                mx = std::max(mx, alpha[static_cast<std::size_t>(c)]);
            }
            std::ostringstream os;
            os << std::setprecision(wo.precision > 0 ? wo.precision : 6) << "Phase-1 volume fraction = " << sav / sv
               << "  Min(" << fieldName << ") = " << mn << "  Max(" << fieldName << ") - 1 = " << mx - 1;
            std::cout << os.str() << "\n\n";
        }

        // OpenFOAM writes the field with 18 digits whatever writePrecision is.
        io::WriteOptions fo = wo;
        fo.precision = 18;
        // Boundary faces: a cut face takes its inside area fraction, a face
        // with every point inside 0 (as OpenFOAM writes it), other faces
        // keep their value.
        // For boundary faces a point exactly on the surface counts as just
        // inside (OpenFOAM gives such faces a vanishing inside fraction,
        // while their cells keep their value).
        auto faceValue = [&](label fi, double was) {
            auto inside = [&](label v) { return fface[static_cast<std::size_t>(v)] > 0; };
            auto cutPoint = [&](label a, label b) {
                if (a > b) std::swap(a, b);
                const double fa = fface[static_cast<std::size_t>(a)], fb = fface[static_cast<std::size_t>(b)];
                const D3& pa = pts[static_cast<std::size_t>(a)];
                return pa + ((0 - fa) / (fb - fa)) * (pts[static_cast<std::size_t>(b)] - pa);
            };
            std::vector<label> q(mesh.face(fi), mesh.face(fi) + mesh.faceSize(fi));
            bool any = false, all = true;
            for (label v : q) {
                any = any || inside(v);
                all = all && inside(v);
            }
            if (all) return 0.0;
            if (!any) return was;
            std::vector<D3> fpts, poly;
            for (std::size_t k = 0; k < q.size(); ++k) {
                const label a = q[k], b = q[(k + 1) % q.size()];
                fpts.push_back(pts[static_cast<std::size_t>(a)]);
                if (inside(a)) poly.push_back(pts[static_cast<std::size_t>(a)]);
                if (inside(a) != inside(b)) poly.push_back(cutPoint(a, b));
            }
            return mag(faceCentreArea(poly).area) / mag(faceCentreArea(fpts).area);
        };

        // Patches as OpenFOAM writes them back (built from the values read).
        for (std::size_t p = 0; p < f.patches.size(); ++p) {
            io::PatchFieldData& pd = f.patches[p];
            const Patch& mp = mesh.patches[p];
            std::vector<double> pi;
            for (label i = 0; i < mp.size; ++i)
                pi.push_back(old[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(mp.start + i)])]);
            bool owner = true;
            if (const io::Entry* e = extras.patches[p].dict.findEntry("neighbourPatch", false, false))
                if (e->isStream() && !e->stream().empty())
                    for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                        if (mesh.patches[q].name == e->stream()[0].text) owner = p < q;
            try {
                writtenForm(pd, pi, 1, mp.size, owner, fo, fieldPath.string() + ": patch " + mp.name, kTool, f.name);
            } catch (const io::UnsupportedError&) {
                throw;
            } catch (const std::exception& e) {
                io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
            }
            if (pd.type != "cyclicAMI" && noValuePatchTypes().count(pd.type)) pd.hasValue = false;
            if (pd.hasValue && mp.size > 0) {
                std::vector<double> full = pd.value;
                if (pd.valueUniform)
                    full.assign(static_cast<std::size_t>(mp.size), pd.value.empty() ? 0.0 : pd.value[0]);
                if (static_cast<label>(full.size()) != mp.size)
                    io::refuse(kTool, fieldPath.string() + ": patch " + mp.name + ": unexpected value size");
                for (label i = 0; i < mp.size; ++i)
                    full[static_cast<std::size_t>(i)] = faceValue(mp.start + i, full[static_cast<std::size_t>(i)]);
                if (pd.valueInPlace) {
                    pd.dict.setText("value", entryText(full, 1, "scalar", fo));
                } else {
                    pd.valueUniform = allSame(full, 1);
                    pd.value = pd.valueUniform ? std::vector<double>{full[0]} : full;
                }
            }
            if (mp.size == 0) {
                const char* empty = wo.binary ? "nonuniform 0" : "nonuniform 0()";
                std::vector<std::string> keys;
                for (const io::Entry* e : pd.dict.entries())
                    if (e->isStream() && !e->stream().empty() &&
                        (e->stream()[0].isWord("uniform") || e->stream()[0].isWord("nonuniform")))
                        keys.push_back(e->keyword());
                for (const std::string& k : keys) pd.dict.setText(k, empty);
                if (pd.hasValue) {
                    pd.valueInPlace = true;
                    pd.value.clear();
                    pd.dict.setText("value", empty);
                }
            }
        }
        f.internalUniform = allSame(alpha, 1);
        f.internal = f.internalUniform ? std::vector<double>{alpha.empty() ? 0.0 : alpha[0]} : alpha;
        f.extra = io::Dictionary();
        io::writeField(fieldPath.string(), f, now.name, fo);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela setAlphaField):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities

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

}  // namespace

int runSetAlphaField(const std::vector<std::string>& args) {
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < args.size(); ++i) {
            const std::string& s = args[i];
            const bool more = i + 1 < args.size();
            if (s == "-case" && more) {
                caseDir = args[++i];
            } else if (s == "-decomposeParDict" && more) {
                ++i;  // only read in parallel runs
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela setAlphaField [-case <dir>]\n"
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
        if (control.startFrom != "startTime" && !io::listTimes(caseDir).empty()) now = io::startTimeDir(caseDir, control);
        std::error_code ec;
        for (const io::TimeDir& td : io::listTimes(caseDir))
            if (fs::exists(root / td.name / "polyMesh" / "points", ec) || fs::exists(root / td.name / "polyMesh" / "faces", ec))
                io::refuse(kTool, "a mesh in time directory " + td.name);
        std::cout << "Create time\n\nCreate mesh for time = " << now.name << "\n\n";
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
        std::cout << "Reading setAlphaFieldDict\n\n";
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary d = io::readDictionary((root / "system" / "setAlphaFieldDict").string(), po);
        const std::string fieldName = d.get<std::string>("field");
        const std::string type = d.get<std::string>("type");
        if (type != "plane" && type != "sphere" && type != "cylinder" && type != "sin")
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
        if (f.className != "volScalarField") io::refuse(kTool, fieldPath.string() + ": " + f.className + " (a volScalarField is needed)");
        const std::vector<double> old = f.internalValues(static_cast<std::size_t>(mesh.nCells));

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
                if (q < 0) throw std::runtime_error("cylinder direction: floating point exception (the direction is not a unit vector)");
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
                    io::refuse(kTool, "cell " + std::to_string(c) + ": face " + std::to_string(fi) +
                                          " is cut more than once");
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
            if (iso.size() != next.size()) io::refuse(kTool, "cell " + std::to_string(c) + ": the cut is not a single loop");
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
                if (pd.valueUniform) full.assign(static_cast<std::size_t>(mp.size), pd.value.empty() ? 0.0 : pd.value[0]);
                if (static_cast<label>(full.size()) != mp.size)
                    io::refuse(kTool, fieldPath.string() + ": patch " + mp.name + ": unexpected value size");
                for (label i = 0; i < mp.size; ++i) full[static_cast<std::size_t>(i)] = faceValue(mp.start + i, full[static_cast<std::size_t>(i)]);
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

// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela transformPoints`: OpenFOAM v1912's transformPoints, matched
// black-box:
//  - the operations run in a fixed order whatever the command line order:
//    -translate, then (about -origin, when given) one rotation and -scale;
//  - one rotation is used: -rotate, else -rotate-angle, else -rollPitchYaw,
//    else -yawPitchRoll. -rotate-angle builds the matrix from a quaternion,
//    -rollPitchYaw is Rx(roll) Ry(pitch) Rz(yaw), -yawPitchRoll is
//    Rz(yaw) Ry(pitch) Rx(roll) (degrees); -rotate a b turns a onto b (a
//    reflection through the plane normal to a when b = -a);
//  - the time is -time <value> or the controlDict start time; the points
//    come from the latest polyMesh/points at or before it (else constant)
//    and go back to constant if they came from there, else into the time;
//  - -rotateFields rotates the volume and surface fields of that time
//    (internal values and patch values; other patch entries stay) and
//    rewrites them, only when there is a rotation; point fields stay;
//  - points are written with at least 10 significant digits.
#include "vela/utilities/transform_points.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <map>
#include <optional>
#include <regex>
#include <set>
#include <stdexcept>

#include "field_files.hpp"
#include "par_hooks.hpp"
#include "rotations.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/foam_hash.hpp"
#include "vela/utilities/per_processor.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "transformPoints";

using rotations::axisAngle;
using rotations::mul;
using rotations::rotationTensor;
using rotations::rotX;
using rotations::rotY;
using rotations::rotZ;
using rotations::T33;
using rotations::V3;

// The numbers of an option value such as "(1 0 0)" or "((1 0 0) 45)";
// `counts` lists the accepted numbers of values.
std::vector<double> numbers(const std::string& opt, const std::string& text,
                            std::initializer_list<std::size_t> counts) {
    std::vector<double> v;
    for (const io::Token& t : io::tokenize(text, opt)) {
        if (t.isNumber())
            v.push_back(t.number());
        else if (!t.isPunct('(') && !t.isPunct(')'))
            throw std::runtime_error(opt + ": cannot read '" + text + "'");
    }
    for (std::size_t c : counts)
        if (v.size() == c) return v;
    throw std::runtime_error(opt + ": cannot read '" + text + "'");
}

// Rotate nc-component tuples in place: vectors R v, tensors R T R^T,
// symmTensors (xx xy xz yy yz zz) likewise; scalars stay.
void rotateTuples(std::vector<double>& v, int nc, const T33& r) {
    if (nc == 3) {
        for (std::size_t i = 0; i + 2 < v.size(); i += 3) {
            const double x = v[i], y = v[i + 1], z = v[i + 2];
            for (int k = 0; k < 3; ++k) v[i + k] = r[3 * k] * x + r[3 * k + 1] * y + r[3 * k + 2] * z;
        }
    } else if (nc == 9 || nc == 6) {
        const T33 rt{r[0], r[3], r[6], r[1], r[4], r[7], r[2], r[5], r[8]};
        for (std::size_t i = 0; i + static_cast<std::size_t>(nc) - 1 < v.size(); i += static_cast<std::size_t>(nc)) {
            T33 t;
            if (nc == 9) {
                for (int k = 0; k < 9; ++k) t[k] = v[i + k];
            } else {
                t = {v[i], v[i + 1], v[i + 2], v[i + 1], v[i + 3], v[i + 4], v[i + 2], v[i + 4], v[i + 5]};
            }
            const T33 o = mul(mul(r, t), rt);
            if (nc == 9) {
                for (int k = 0; k < 9; ++k) v[i + k] = o[k];
            } else {
                const double s[6] = {o[0], o[1], o[2], o[4], o[5], o[8]};
                for (int k = 0; k < 6; ++k) v[i + k] = s[k];
            }
        }
    }
}

bool hasPoints(const fs::path& dir) {
    std::error_code ec;
    return fs::exists(dir / "points", ec) || fs::exists(dir / "points.gz", ec);
}

// Reads a volume or surface field and rotates it as OpenFOAM's
// transform(fld, rotT, fld) does, in its written form (internal and patch
// values rotated; other patch entries kept).
io::FieldData rotatedField(const std::string& path, const std::string& name, FieldKind kind, const PolyMesh& mesh,
                           const io::MeshExtras& extras, const std::vector<label>& sizes, const T33& rot,
                           const std::vector<std::string>& libNames, const io::WriteOptions& wo,
                           const io::ParseOptions& po, const char* kTool) {
    io::FieldData f;
    try {
        f = io::readField(path, &extras.patches, &sizes, -1, po);
    } catch (const io::UnsupportedError&) {
        throw;
    } catch (const std::exception& e) {
        // OpenFOAM reads some malformed entries leniently.
        io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
    }
    const int nc = f.nComponents;
    std::vector<double> internal;
    if (kind == FieldKind::vol) internal = f.internalValues(static_cast<std::size_t>(mesh.nCells));
    // Constructor-time values (flowRateInletVelocity, cyclicAMI without
    // a value), then the controlDict libraries' patch types in their own
    // written form, all on the mesh as read (fields are rotated before the
    // points are written).
    std::vector<char> libForm(f.patches.size(), 0);
    if (kind == FieldKind::vol) {
        evaluateUnsetPatchValues(f, internal, nc, mesh, wo, path, kTool);
        if (!libNames.empty()) {
            for (std::size_t p = 0; p < f.patches.size(); ++p) {
                const LibraryPatchType how = libraryPatchType(f.className, f.patches[p].type, libNames);
                if (how == LibraryPatchType::unknown)
                    io::refuse(kTool, path + ": patch " + mesh.patches[p].name + ": " + f.patches[p].type +
                                          " with controlDict libs whose patch field types are not known");
                libForm[p] = how == LibraryPatchType::library;
            }
            decomposeLibraryForms(f, path, mesh, wo, libNames, kTool);
        }
    }
    rotateTuples(f.internal, nc, rot);
    for (std::size_t p = 0; p < f.patches.size(); ++p) {
        io::PatchFieldData& pd = f.patches[p];
        const Patch& mp = mesh.patches[p];
        std::vector<double> pi;
        for (label i = 0; i < mp.size && kind == FieldKind::vol; ++i) {
            const label c = mesh.owner[static_cast<std::size_t>(mp.start + i)];
            for (int k = 0; k < nc; ++k) pi.push_back(internal[static_cast<std::size_t>(c * nc + k)]);
        }
        if (kind == FieldKind::surface) pi.assign(static_cast<std::size_t>(mp.size * nc), 0.0);
        bool owner = true;
        if (const io::Entry* e = extras.patches[p].dict.findEntry("neighbourPatch", false, false))
            if (e->isStream() && !e->stream().empty())
                for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                    if (mesh.patches[q].name == e->stream()[0].text) owner = p < q;
        if (!libNames.empty() && kind == FieldKind::surface && !finiteVolumeTypes().count(pd.type))
            io::refuse(kTool, path + ": patch " + mp.name + ": " + pd.type +
                                  " with libraries loaded from the controlDict (their patch types "
                                  "are written in their own form)");
        if (libForm[p]) {
            // Written in its library form above.
        } else if (kind == FieldKind::surface) {
            // Surface patch fields write their type and value.
            io::Dictionary out;
            out.setText("type", pd.type);
            if (const io::Entry* v = pd.dict.findEntry("value", false, false)) out.set("value", v->stream());
            pd.dict = std::move(out);
            if (!pd.hasValue && mp.size > 0)
                io::refuse(kTool, path + ": patch " + mp.name + ": surface field patch without a value");
            pd.hasValue = true;
        } else {
            try {
                writtenForm(pd, pi, nc, mp.size, owner, wo, path + ": patch " + mp.name, kTool, f.name);
            } catch (const io::UnsupportedError&) {
                throw;
            } catch (const std::exception& e) {
                io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
            }
            spaceIfGeneric(pd, f.className, libNames, wo);
        }
        // Types OpenFOAM writes without a value; an empty
        // patch's value is written "nonuniform 0()".
        if (kind == FieldKind::vol && pd.type != "cyclicAMI" && noValuePatchTypes().count(pd.type)) pd.hasValue = false;
        // A processor patch read without a value takes the cells next to
        // it, and writes them.
        if (kind == FieldKind::vol && pd.type == "processor" && mp.size > 0) {
            rotateTuples(pi, nc, rot);
            pd.value = pi;
            pd.hasValue = true;
            pd.valueUniform = false;
        }
        if (mp.size == 0) {
            // A patch without faces: every field entry and the
            // value are written as empty lists.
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
        if (pd.hasValue && nc > 1 && mp.size > 0) {
            rotateTuples(pd.value, nc, rot);
            if (pd.valueInPlace) {
                const char* lt = nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
                std::vector<double> full = pd.value;
                if (pd.valueUniform) {
                    full.clear();
                    for (label i = 0; i < mp.size; ++i) full.insert(full.end(), pd.value.begin(), pd.value.end());
                }
                setFieldEntry(pd.dict, "value", full, nc, lt, wo, mp.size > 0);
            }
        }
    }
    // Only dimensions, internalField and boundaryField are
    // written back (entries from #include files go).
    f.extra = io::Dictionary();
    f.name = name;
    return f;
}

// OpenFOAM's transformer: position -> (T & p) + t.
struct Transformer13 {
    std::array<double, 9> T{1, 0, 0, 0, 1, 0, 0, 0, 1};
    std::array<double, 3> t{0, 0, 0};
    bool translates = false, transforms = false;
};

// tr1 & tr2 (tr2 first, then tr1), with OpenFOAM's operation order.
Transformer13 compose(const Transformer13& a, const Transformer13& b) {
    Transformer13 r;
    for (int i = 0; i < 3; ++i) {
        r.t[i] = (a.T[3 * i] * b.t[0] + a.T[3 * i + 1] * b.t[1] + a.T[3 * i + 2] * b.t[2]) + a.t[i];
        for (int j = 0; j < 3; ++j)
            r.T[3 * i + j] = a.T[3 * i] * b.T[j] + a.T[3 * i + 1] * b.T[3 + j] + a.T[3 * i + 2] * b.T[6 + j];
    }
    r.translates = a.translates || b.translates;
    r.transforms = a.transforms || b.transforms;
    return r;
}

// dictArgList without a function name: "a=x, b=(1 2 3)" -> named arguments.
std::vector<std::pair<std::string, std::string>> namedArgs13(const std::string& s) {
    std::vector<std::pair<std::string, std::string>> out;
    int level = 0;
    bool named = false;
    std::string name;
    std::size_t start = 0, i = 0;
    for (std::size_t k = 0; k < s.size(); ++k, ++i) {
        const char c = s[k];
        const bool last = k + 1 == s.size();
        if (c == '(') {
            ++level;
        } else if (c == ',' || last) {
            if (last) {
                if (c == ')') --level;
                ++i;
            }
            if (level == 0) {
                if (named) out.emplace_back(name, s.substr(start, i - start));
                named = false;
                start = i + 1;
            }
            if (last) --i;
        } else if (c == '=') {
            name.clear();
            for (char x : s.substr(start, i - start))
                if (!std::isspace(static_cast<unsigned char>(x)) && x != '"' && x != '\'' && x != '/' && x != ';' &&
                    x != '{' && x != '}')
                    name += x;
            start = i + 1;
            named = true;
        } else if (c == ')') {
            --level;
        }
    }
    return out;
}

std::vector<double> numbers13(const std::string& what, const std::string& v) {
    std::vector<double> r;
    std::string cur;
    auto flush = [&] {
        if (cur.empty()) return;
        std::size_t used = 0;
        double x = 0;
        try {
            x = std::stod(cur, &used);
        } catch (const std::exception&) {
            used = 0;
        }
        if (used != cur.size()) throw std::runtime_error("Unknown transformation " + what + ": cannot read " + cur);
        r.push_back(x);
        cur.clear();
    };
    for (char c : v) {
        if (c == '(' || c == ')' || std::isspace(static_cast<unsigned char>(c)))
            flush();
        else
            cur += c;
    }
    flush();
    return r;
}

// OpenFOAM 13's transformation string ("translate=(..), Ry=.., ...", applied
// left to right) as one transformer.
Transformer13 parseTransformations13(const std::string& spec, const char* tool) {
    Transformer13 tr;
    const double degToRad = 3.14159265358979323846 / 180;
    for (const auto& arg : namedArgs13(spec)) {
        const std::string& name = arg.first;
        const std::string& value = arg.second;
        Transformer13 x;
        const std::vector<double> v = numbers13(name, value);
        auto need = [&](std::size_t n) {
            if (v.size() != n)
                throw std::runtime_error("transformation " + name + "=" + value + ": wrong number of values");
        };
        auto rot = [&](const std::array<double, 9>& R) {
            x.T = R;
            x.transforms = true;
        };
        if (name == "translate") {
            need(3);
            x.t = {v[0], v[1], v[2]};
            x.translates = true;
        } else if (name == "scale") {
            need(3);
            x.T = {v[0], 0, 0, 0, v[1], 0, 0, 0, v[2]};
            x.transforms = true;
        } else if (name == "Rx" || name == "Ry" || name == "Rz") {
            need(1);
            const double a = v[0] * degToRad, sn = std::sin(a), c = std::cos(a);
            if (name == "Rx") rot({1, 0, 0, 0, c, -sn, 0, sn, c});
            if (name == "Ry") rot({c, 0, sn, 0, 1, 0, -sn, 0, c});
            if (name == "Rz") rot({c, -sn, 0, sn, c, 0, 0, 0, 1});
        } else if (name == "Ra") {
            need(4);
            const double ax = v[0], ay = v[1], az = v[2], a = v[3] * degToRad, sn = std::sin(a), c = std::cos(a);
            rot({ax * ax * (1 - c) + c, ay * ax * (1 - c) - az * sn, ax * az * (1 - c) + ay * sn,
                 ax * ay * (1 - c) + az * sn, ay * ay * (1 - c) + c, ay * az * (1 - c) - ax * sn,
                 ax * az * (1 - c) - ay * sn, ay * az * (1 - c) + ax * sn, az * az * (1 - c) + c});
        } else {
            io::refuse(tool, "transformation " + name + " with OpenFOAM 13 cases (translate, scale, Rx, Ry, Rz, Ra)");
        }
        tr = compose(x, tr);
    }
    return tr;
}

// OpenFOAM 13's transformPoints "<transformations>" [-pointZone|-pointSet].
int runTransformPoints13(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region, spec, pointZone, pointSet, meshName;
    bool haveSpec = false, rotateFields = false, parallelRun = false;
    for (std::size_t i = 0; i < argv.size(); ++i) {
        const std::string& s = argv[i];
        const bool more = i + 1 < argv.size();
        if (s == "-case" && more) {
            caseDir = argv[++i];
        } else if (s == "-region" && more) {
            region = argv[++i];
        } else if (s == "-mesh" && more) {
            meshName = argv[++i];
        } else if (s == "-pointZone" && more) {
            pointZone = argv[++i];
        } else if (s == "-pointSet" && more) {
            pointSet = argv[++i];
        } else if (s == "-rotateFields") {
            rotateFields = true;
        } else if (s == "-parallel") {
            parallelRun = true;
        } else if (!s.empty() && s[0] == '-') {
            io::refuse(kTool, s + " is not supported yet with OpenFOAM 13 cases");
        } else if (!haveSpec) {
            spec = s;
            haveSpec = true;
        } else {
            throw std::runtime_error("unexpected argument " + s + " (vela transformPoints -help)");
        }
    }
    if (!haveSpec) throw std::runtime_error("Wrong number of arguments, expected 1 found 0");
    const Transformer13 tr = parseTransformations13(spec, kTool);
    if (rotateFields && (!pointZone.empty() || !pointSet.empty()))
        throw std::runtime_error("Rotation of fields across the entire mesh, and limiting the transformation of "
                                 "points to a set, cannot be done simultaneously");
    if (rotateFields && (!region.empty() || !meshName.empty()))
        io::refuse(kTool, "-rotateFields with -region or -mesh in OpenFOAM 13 cases");

    // -parallel: each process transforms its processor's points (and
    // fields); the first one logs. (No communication: a processor's
    // points are its own.)
    struct Quiet {
        std::streambuf* old = nullptr;
        ~Quiet() {
            if (old) std::cout.rdbuf(old);
        }
    } quiet;
    static std::ostream null(nullptr);
    const std::string topDir = caseDir;
    int nRuns = 1;
    if (parallelRun) {
        int nProcs = 0;
        while (fs::is_directory(fs::path(topDir) / ("processor" + std::to_string(nProcs)))) ++nProcs;
        if (nProcs == 0) throw std::runtime_error("-parallel: no processor directories in " + topDir);
        // (Without an MPI launcher one process does every processor.)
        nRuns = launcherSize() == 1 ? nProcs : 1;
        if (launcherSize() != 1 && launcherSize() != nProcs)
            throw std::runtime_error("-parallel: " + std::to_string(launcherSize()) + " processes for " +
                                     std::to_string(nProcs) + " processor directories");
    }
    for (int run = 0; run < nRuns; ++run) {
    const int rank = !parallelRun ? 0 : nRuns > 1 ? run : launcherRank();
    if (parallelRun) {
        caseDir = (fs::path(topDir) / ("processor" + std::to_string(rank))).string();
        if (rank != 0 && !quiet.old) quiet.old = std::cout.rdbuf(null.rdbuf());
        if (rank == 0 && quiet.old) std::cout.rdbuf(quiet.old), quiet.old = nullptr;
    }
    const io::ControlDict control = io::readControlDict(topDir);
    const io::WriteOptions wo = control.writeOptions();
    const StartTime s0 = startTimeOf(control, caseDir);
    std::cout << "Create time\n\n";
    printTimeDefaults(topDir);
    printOptimisationSwitches(control, kTool);
    const fs::path root(caseDir);
    // -mesh <name>: constant/meshes/<name>[/<region>]/polyMesh.
    fs::path regionPath = meshName.empty() ? fs::path() : fs::path("meshes") / meshName;
    if (!region.empty()) regionPath /= region;
    // runTime.findInstance(meshDir, "points").
    fs::path instance = "constant";
    for (const io::TimeDir& td : io::listTimes(caseDir))
        if (td.value <= s0.value + 1e-12 * std::max(1.0, std::abs(s0.value)) &&
            hasPoints(root / td.name / regionPath / "polyMesh"))
            instance = td.name;
    const fs::path pmDir = root / instance / regionPath / "polyMesh";
    std::vector<double> xyz;
    {
        std::string resolved;
        io::Lexer lx(io::readFileContents((pmDir / "points").string(), &resolved), resolved);
        io::FileHeader h;
        if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
        xyz = lx.readScalarList(3);
    }
    const std::size_t nP = xyz.size() / 3;
    std::vector<char> sel(nP, pointZone.empty() && pointSet.empty() ? 1 : 0);
    if (!pointZone.empty()) {
        io::MeshExtras extras;
        (void)io::readPolyMesh(pmDir.string(), &extras, false);
        const io::Zone* z = nullptr;
        for (const io::Zone& q : extras.pointZones)
            if (q.name == pointZone) z = &q;
        if (!z) throw std::runtime_error("pointZone " + pointZone + " not found");
        for (label l : z->labels) sel[static_cast<std::size_t>(l)] = 1;
    } else if (!pointSet.empty()) {
        for (label l : io::readSetLabels((pmDir / "sets" / pointSet).string())) sel[static_cast<std::size_t>(l)] = 1;
    }
    for (std::size_t i = 0; i < nP; ++i) {
        if (!sel[i]) continue;
        double* p = &xyz[3 * i];
        const double x = p[0], y = p[1], z = p[2];
        if (tr.transforms)
            for (int k = 0; k < 3; ++k) p[k] = tr.T[3 * k] * x + tr.T[3 * k + 1] * y + tr.T[3 * k + 2] * z;
        if (tr.translates)
            for (int k = 0; k < 3; ++k) p[k] = p[k] + tr.t[k];
    }
    std::cout << "Writing points into directory \"" << fs::absolute(pmDir).lexically_normal().string() << "\"\n\n";
    io::WriteOptions po = wo;
    if (po.precision > 0 && po.precision < po.pointsMinPrecision) po.precision = po.pointsMinPrecision;
    const std::string location = (instance / regionPath / "polyMesh").string();
    std::vector<Vec3> pts(nP);
    for (std::size_t i = 0; i < nP; ++i)
        pts[i] = Vec3{static_cast<scalar>(xyz[3 * i]), static_cast<scalar>(xyz[3 * i + 1]),
                      static_cast<scalar>(xyz[3 * i + 2])};
    io::writePoints(pts, pmDir.string(), location, wo);
    if (rotateFields) {
        // OpenFOAM 13 then reads the fields of the start time per class
        // (vol, then surface; scalar to tensor), each class in its
        // IOobjectList order, "Reading <class> <name>" for each and then
        // "Transforming <name>" for each, and writes them transformed by
        // the transformation's tensor.
        std::cout << "Create mesh for time = " << s0.name << "\n\n";
        const fs::path tdir = root / s0.name;
        std::error_code ec;
        const auto all = fs::is_directory(tdir, ec) ? fieldsIn(tdir, true) : std::map<std::string, std::string>{};
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir, region), &extras, false);
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);
        io::ParseOptions po;
        po.caseDir = topDir;
        const std::vector<std::string> libNames =
            controlDictLibs(fs::path(topDir), topDir) ? controlDictLibNames(fs::path(topDir), topDir)
                                                      : std::vector<std::string>{};
        FoamHashOrder allObjects;
        for (const auto& [n, c] : all) allObjects.insert(n);
        const T33 R = tr.T;
        std::vector<std::pair<fs::path, io::FieldData>> fields;
        for (const char* gk : {"vol", "surface"})
            for (const char* t : {"Scalar", "Vector", "SphericalTensor", "SymmTensor", "Tensor"}) {
                const std::string cls = std::string(gk) + t + "Field";
                FoamHashOrder table(all.size());
                for (const std::string& n : allObjects.keys())
                    if (all.at(n) == cls) table.insert(n);
                const std::vector<std::string> names = table.keys();
                if (names.empty()) continue;
                if (cls.find("SphericalTensor") != std::string::npos)
                    io::refuse(kTool, (tdir / names[0]).string() + ": " + cls + " fields are not supported yet");
                for (const std::string& n : names) std::cout << "Reading " << cls << " " << n << "\n";
                for (const std::string& n : names) {
                    std::cout << "Transforming " << n << "\n";
                    fields.emplace_back(tdir / n, rotatedField((tdir / n).string(), n, kindOf(cls), mesh, extras,
                                                               sizes, R, libNames, wo, po, kTool));
                }
            }
        for (const auto& [path, f] : fields) io::writeField(path.string(), f, s0.name, wo);
    }
    std::cout << "End\n\n";
    if (parallelRun) std::cout << "Finalising parallel run\n";
    }
    return 0;
}

// The volume and surface fields of the time, rotated by R (read before
// anything is written), with OpenFOAM's log ("Create mesh", "Reading
// <class>: ...", "Transforming <name>").
std::vector<std::pair<fs::path, io::FieldData>> readRotatedFields(const fs::path& root, const std::string& caseDir,
                                                                  const std::string& region, const io::TimeDir& now,
                                                                  const T33& R, const io::WriteOptions& wo,
                                                                  bool regionInLog, const std::string& controlDir) {
    std::vector<std::pair<fs::path, io::FieldData>> fields;
    const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
    const fs::path tdir = root / now.name / regionPath;
    std::error_code ec;
    const std::optional<T33> rot = R;
    // OpenFOAM creates the mesh (and lists the time directory, warning
    // about files without a header) even when the directory is missing.
    std::cout << "Create mesh" << (regionInLog && !region.empty() ? " " + region : std::string())
              << " for time = " << now.name << "\n\n";
    if (fs::is_directory(tdir, ec)) warnFilesWithoutHeader(kTool, tdir, now.name);
    io::MeshExtras extras;
    const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir, region), &extras, false);
    std::vector<label> sizes;
    for (const Patch& p : mesh.patches) sizes.push_back(p.size);
    // (A processor directory's dictionaries are the case's.)
    const std::string& top = controlDir.empty() ? caseDir : controlDir;
    io::ParseOptions po;
    po.caseDir = top;
    const std::vector<std::string> libNames =
        controlDictLibs(fs::path(top), top) ? controlDictLibNames(fs::path(top), top) : std::vector<std::string>{};
    // ReadFields per class in OpenFOAM's order ("Reading <class>: a b"
    // with sorted names), then "Transforming <name>" for each.
    std::vector<std::pair<std::string, std::string>> ordered;
    {
        const auto all = fs::is_directory(tdir, ec) ? fieldsIn(tdir, true) : std::map<std::string, std::string>{};
        for (const char* gk : {"vol", "surface"})
            for (const char* t : {"Scalar", "Vector", "SphericalTensor", "SymmTensor", "Tensor"}) {
                const std::string c = std::string(gk) + t + "Field";
                for (const auto& [n, k] : all)
                    if (k == c) ordered.emplace_back(n, k);
            }
    }
    std::string lastClass;
    for (const auto& [name, cls] : ordered) {
        // OpenFOAM skips backup files when it lists a directory.
        bool backup = !name.empty() && name.back() == '~';
        for (const char* ext : {".bak", ".BAK", ".old", ".save"})
            if (name.size() > std::strlen(ext) &&
                name.compare(name.size() - std::strlen(ext), std::string::npos, ext) == 0)
                backup = true;
        if (backup) continue;
        const FieldKind kind = kindOf(cls);
        if (kind != FieldKind::vol && kind != FieldKind::surface) continue;
        const std::string path = (tdir / name).string();
        if (cls.find("SphericalTensor") != std::string::npos)
            io::refuse(kTool, path + ": " + cls + " fields are not supported yet");
        if (cls != lastClass) {
            std::cout << "Reading " << cls << ":";
            for (const auto& [n2, c2] : ordered) {
                bool bk = !n2.empty() && n2.back() == '~';
                for (const char* ext : {".bak", ".BAK", ".old", ".save"})
                    if (n2.size() > std::strlen(ext) &&
                        n2.compare(n2.size() - std::strlen(ext), std::string::npos, ext) == 0)
                        bk = true;
                if (c2 == cls && !bk) std::cout << " " << n2;
            }
            std::cout << "\n";
            for (const auto& [n2, c2] : ordered) {
                bool bk = !n2.empty() && n2.back() == '~';
                for (const char* ext : {".bak", ".BAK", ".old", ".save"})
                    if (n2.size() > std::strlen(ext) &&
                        n2.compare(n2.size() - std::strlen(ext), std::string::npos, ext) == 0)
                        bk = true;
                if (c2 == cls && !bk) std::cout << "Transforming " << n2 << "\n";
            }
            lastClass = cls;
        }
        io::FieldData f = rotatedField(path, name, kind, mesh, extras, sizes, *rot, libNames, wo, po, kTool);
        fields.emplace_back(tdir / name, std::move(f));
    }
    return fields;
}

// OpenFOAM v2412's transformPoints: -recentre, -translate, then about
// -centre / -auto-centre one rotation (-rotate, -rotate-angle, -rotate-x/y/z,
// -rollPitchYaw, -yawPitchRoll), then -scale, then -cylToCart; the points
// go back to the instance they were read from.
int runTransformPoints2412(const std::vector<std::string>& argv) {
    using V = std::array<double, 3>;
    std::string caseDir = ".", region, timeArg;
    std::map<std::string, std::string> opt;
    std::set<std::string> flags;
    bool parallelRun = false;
    const std::set<std::string> valued{"translate", "centre",      "origin",   "rotate",       "rotate-angle",
                                       "rotate-x",  "rotate-y",    "rotate-z", "rollPitchYaw", "yawPitchRoll",
                                       "scale",     "write-scale", "cylToCart"};
    for (std::size_t i = 0; i < argv.size(); ++i) {
        const std::string& s = argv[i];
        const bool more = i + 1 < argv.size();
        const std::string name = s.size() > 1 && s[0] == '-' ? s.substr(1) : std::string();
        if (s == "-case" && more) {
            caseDir = argv[++i];
        } else if (s == "-region" && more) {
            region = argv[++i];
        } else if (s == "-time" && more) {
            timeArg = argv[++i];
        } else if (valued.count(name) && more) {
            // -origin, -auto-origin and -write-scale: the old names (compat).
            const std::string key = name == "origin" ? "centre" : name == "write-scale" ? "scale" : name;
            opt[key] = argv[++i];
        } else if (s == "-rotateFields") {
            flags.insert("rotateFields");
        } else if (s == "-parallel") {
            parallelRun = true;
        } else if (name == "recentre" || name == "auto-centre" || name == "auto-origin") {
            flags.insert(name == "auto-origin" ? "auto-centre" : name);
        } else if (s == "-help" || s == "-h" || s == "--help") {
            std::cout << "Usage: vela transformPoints [-case <dir>] [-region <name>] [-time <value>]\n"
                         "       [-recentre] [-translate <vector>] [-centre <point> | -auto-centre]\n"
                         "       [-rotate '((a)(b))' | -rotate-angle '((axis) degrees)' | -rotate-x|y|z <deg>\n"
                         "        | -rollPitchYaw <vector> | -yawPitchRoll <vector>] [-scale <scalar|vector>]\n"
                         "       [-cylToCart '((origin) (axis) (direction))']\n"
                         "Transform the mesh points as OpenFOAM v2412's transformPoints does.\n";
            return 0;
        } else if (!s.empty() && s[0] == '-') {
            io::refuse(kTool, s + " is not supported yet (OpenFOAM v2412 dialect)");
        } else {
            throw std::runtime_error("unexpected argument " + s + " (vela transformPoints -help)");
        }
    }
    if (!flags.count("recentre") && opt.size() == opt.count("centre"))
        throw std::runtime_error(
            "No operation supplied, use at least one of the following:\n"
            "    -recentre -translate -rotate -rotate-angle -rotate-x -rotate-y -rotate-z -rollPitchYaw "
            "-yawPitchRoll -scale -cylToCart");

    auto vec3 = [&](const char* o) {
        const auto v = numbers(std::string("-") + o, opt.at(o), {3});
        return V{v[0], v[1], v[2]};
    };
    auto scalar1 = [&](const char* o) { return numbers(std::string("-") + o, opt.at(o), {1})[0]; };
    using rotations::axisAngle2412;
    using rotations::euler2412;
    // Parse everything before touching any file.
    std::optional<T33> rot;
    if (opt.count("rotate")) {
        const auto v = numbers("-rotate", opt["rotate"], {6});
        rot = rotationTensor({v[0], v[1], v[2]}, {v[3], v[4], v[5]});
    } else if (opt.count("rotate-angle")) {
        const auto v = numbers("-rotate-angle", opt["rotate-angle"], {4});
        rot = axisAngle2412({v[0], v[1], v[2]}, v[3]);
    }
    std::vector<double> scaling;
    if (opt.count("scale")) {
        scaling = numbers("-scale", opt["scale"], {1, 3});
        if (scaling.size() == 3 && std::abs(scaling[0] - scaling[1]) <= 1e-300 &&
            std::abs(scaling[0] - scaling[2]) <= 1e-300)
            scaling.resize(1);
        if (scaling.size() == 1 && std::abs(scaling[0] - 1) <= 1e-300) scaling.clear();
    }
    std::optional<rotations::CylToCart2412> cyl;
    if (opt.count("cylToCart")) {
        const auto v = numbers("-cylToCart", opt["cylToCart"], {9});
        std::array<double, 9> a{};
        std::copy(v.begin(), v.end(), a.begin());
        cyl.emplace(a);
    }

    // -parallel: each process transforms its processor's points (and
    // fields), the first one logs; the bounding box of -recentre and
    // -auto-centre would be the whole mesh's.
    const std::string topDir = caseDir;
    int nRuns = 1;
    if (parallelRun) {
        if (flags.count("recentre") || flags.count("auto-centre"))
            io::refuse(kTool, "-parallel with -recentre or -auto-centre (the whole mesh's bounding box)");
        int nProcs = 0;
        while (fs::is_directory(fs::path(topDir) / ("processor" + std::to_string(nProcs)))) ++nProcs;
        if (nProcs == 0) throw std::runtime_error("-parallel: no processor directories in " + topDir);
        nRuns = launcherSize() == 1 ? nProcs : 1;
        if (launcherSize() != 1 && launcherSize() != nProcs)
            throw std::runtime_error("-parallel: " + std::to_string(launcherSize()) + " processes for " +
                                     std::to_string(nProcs) + " processor directories");
    }
    struct Quiet {
        std::streambuf* old = nullptr;
        ~Quiet() {
            if (old) std::cout.rdbuf(old);
        }
    } quiet;
    static std::ostream null(nullptr);
    for (int run = 0; run < nRuns; ++run) {
    const int rank = !parallelRun ? 0 : nRuns > 1 ? run : launcherRank();
    fs::path procPrefix;
    if (parallelRun) {
        procPrefix = "processor" + std::to_string(rank);
        caseDir = (fs::path(topDir) / procPrefix).string();
        if (rank != 0 && !quiet.old) quiet.old = std::cout.rdbuf(null.rdbuf());
        if (rank == 0 && quiet.old) std::cout.rdbuf(quiet.old), quiet.old = nullptr;
    }
    const fs::path root(caseDir);
    const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
    io::ControlDict control;
    try {
        control = io::readControlDict(topDir);
    } catch (const std::exception& e) {
        io::refuse(kTool, std::string("cannot read the controlDict as OpenFOAM does: ") + e.what());
    }
    const io::WriteOptions wo = control.writeOptions();
    auto g = [&](double x) {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.*g", control.writePrecision, x);
        return std::string(buf);
    };
    auto vs = [&](const V& v) { return "(" + g(v[0]) + " " + g(v[1]) + " " + g(v[2]) + ")"; };
    const double t0 = control.startFrom == "startTime" ? control.startTime : 0.0;
    io::TimeDir now{t0, io::timeName(t0, control)};
    if (control.startFrom != "startTime" && !io::listTimes(caseDir).empty()) now = io::startTimeDir(caseDir, control);
    bool constantOnly = false;
    if (timeArg == "constant") {
        constantOnly = true;
    } else if (!timeArg.empty()) {
        std::size_t used = 0;
        double t = 0;
        try {
            t = std::stod(timeArg, &used);
        } catch (const std::exception&) {
            used = 0;
        }
        if (used != timeArg.size()) throw std::runtime_error("-time: cannot read '" + timeArg + "' as a time");
        now = {t, io::timeName(t, control)};
    }
    std::cout << "Create time\n\n";
    printOptimisationSwitches(control, kTool);

    fs::path instance = "constant";
    if (!constantOnly)
        for (const io::TimeDir& td : io::listTimes(caseDir))
            if (td.value <= now.value + 1e-12 * std::max(1.0, std::abs(now.value)) &&
                hasPoints(root / td.name / regionPath / "polyMesh"))
                instance = td.name;
    const fs::path pmDir = root / instance / regionPath / "polyMesh";
    std::vector<double> xyz;
    {
        std::string resolved;
        io::Lexer lx(io::readFileContents((pmDir / "points").string(), &resolved), resolved);
        io::FileHeader h;
        if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
        xyz = lx.readScalarList(3);
    }
    const std::size_t nP = xyz.size() / 3;
    auto apply = [&](auto&& f) {
        for (std::size_t i = 0; i < nP; ++i) f(&xyz[3 * i]);
    };
    auto bbCentre = [&]() {
        V lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
        for (std::size_t i = 0; i < nP; ++i)
            for (int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], xyz[3 * i + k]);
                hi[k] = std::max(hi[k], xyz[3 * i + k]);
            }
        // boundBox::centre(): 0.5*(min + max).
        return V{0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])};
    };
    if (flags.count("recentre")) {
        const V c = bbCentre();
        std::cout << "Adjust centre " << vs(c) << " -> (0 0 0)\n";
        apply([&](double* p) {
            for (int k = 0; k < 3; ++k) p[k] -= c[k];
        });
    }
    if (opt.count("translate")) {
        const V t = vec3("translate");
        std::cout << "Translating points by " << vs(t) << "\n";
        apply([&](double* p) {
            for (int k = 0; k < 3; ++k) p[k] += t[k];
        });
    }
    std::optional<V> centre;
    if (opt.count("centre"))
        centre = vec3("centre");
    else if (flags.count("auto-centre"))
        centre = bbCentre();
    if (centre) {
        std::cout << "Set centre of rotation to " << vs(*centre) << "\n";
        apply([&](double* p) {
            for (int k = 0; k < 3; ++k) p[k] -= (*centre)[k];
        });
    }
    if (rot) {
        if (opt.count("rotate-angle")) {
            const auto v = numbers("-rotate-angle", opt["rotate-angle"], {4});
            std::cout << "Rotating points \n    about " << vs({v[0], v[1], v[2]}) << "\n    angle " << g(v[3]) << "\n";
        }
    } else {
        for (const char* ax : {"rotate-x", "rotate-y", "rotate-z"})
            if (!rot && opt.count(ax)) {
                const double a = scalar1(ax);
                const int k = ax[7] - 'x';
                V axis{0, 0, 0};
                axis[static_cast<std::size_t>(k)] = 1;
                std::cout << "Rotating points about " << ax[7] << "-axis: " << g(a) << "\n";
                rot = axisAngle2412(axis, a);
            }
        if (!rot && opt.count("rollPitchYaw")) {
            const V v = vec3("rollPitchYaw");
            std::cout << "Rotating points by\n    roll  " << g(v[0]) << "\n    pitch " << g(v[1]) << "\n    yaw   "
                      << g(v[2]) << "\n";
            rot = euler2412(v, true);
        } else if (!rot && opt.count("yawPitchRoll")) {
            const V v = vec3("yawPitchRoll");
            std::cout << "Rotating points by\n    yaw   " << g(v[0]) << "\n    pitch " << g(v[1]) << "\n    roll  "
                      << g(v[2]) << "\n";
            rot = euler2412(v, false);
        }
    }
    if (rot) {
        std::cout << "Rotating points by (";
        for (int k = 0; k < 9; ++k) std::cout << (k ? " " : "") << g((*rot)[static_cast<std::size_t>(k)]);
        std::cout << ")\n";
        const T33& r = *rot;
        apply([&](double* p) {
            const double x = p[0], y = p[1], z = p[2];
            for (int k = 0; k < 3; ++k) p[k] = r[3 * k] * x + r[3 * k + 1] * y + r[3 * k + 2] * z;
        });
        if (flags.count("rotateFields")) {
            // fvMesh::write() of the time: the rotated fields.
            const auto fields = readRotatedFields(root, caseDir, region, now, r, wo, true, topDir);
            const std::string location = region.empty() ? now.name : (fs::path(now.name) / regionPath).string();
            for (const auto& [path, f] : fields) io::writeField(path.string(), f, location, wo);
        }
    }
    if (centre) {
        std::cout << "Unset centre of rotation from " << vs(*centre) << "\n";
        apply([&](double* p) {
            for (int k = 0; k < 3; ++k) p[k] += (*centre)[k];
        });
    }
    if (scaling.size() == 1) {
        std::cout << "Scaling points uniformly by " << g(scaling[0]) << "\n";
        apply([&](double* p) {
            for (int k = 0; k < 3; ++k) p[k] *= scaling[0];
        });
    } else if (scaling.size() == 3) {
        std::cout << "Scaling points by " << vs({scaling[0], scaling[1], scaling[2]}) << "\n";
        apply([&](double* p) {
            for (int k = 0; k < 3; ++k) p[k] *= scaling[static_cast<std::size_t>(k)];
        });
    }
    if (cyl)
        apply([&](double* p) {
            const V q = (*cyl)({p[0], p[1], p[2]});
            for (int k = 0; k < 3; ++k) p[k] = q[static_cast<std::size_t>(k)];
        });
    // The log names the instance read; regIOobject::writeObject moves a
    // time instance other than the current one to the current time.
    std::cout << "Writing points into directory \"" << (procPrefix / instance / regionPath / "polyMesh").string()
              << "\"\n\n\nEnd\n\n";
    const fs::path outInstance = instance == "constant" || constantOnly ? instance : fs::path(now.name);
    const fs::path rel = outInstance / regionPath / "polyMesh";
    std::vector<Vec3> pts(nP);
    for (std::size_t i = 0; i < nP; ++i)
        pts[i] = Vec3{static_cast<scalar>(xyz[3 * i]), static_cast<scalar>(xyz[3 * i + 1]),
                      static_cast<scalar>(xyz[3 * i + 2])};
    io::writePoints(pts, (root / rel).string(), rel.string(), wo);
    if (parallelRun) std::cout << "Finalising parallel run\n";
    }
    return 0;
}

}  // namespace

// OpenFOAM 13 transformation string -> T (row-major 3x3), t; position = (T & p) + t
// (T only when transforms, t only when translates).
void foundationTransformer(const std::string& spec, const char* tool, std::array<double, 9>& T,
                           std::array<double, 3>& t, bool& transforms, bool& translates) {
    const Transformer13 tr = parseTransformations13(spec, tool);
    T = tr.T;
    t = tr.t;
    transforms = tr.transforms;
    translates = tr.translates;
}

int runTransformPoints(const std::vector<std::string>& argv) {
    if (!io::foundationDialect() && io::esiVersion() >= 2412) {
        try {
            return runTransformPoints2412(argv);
        } catch (const std::exception& e) {
            std::cerr << "--> VelaCFD FATAL ERROR (vela transformPoints):\n" << e.what() << "\n";
            return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
        }
    }
    if (io::foundationDialect()) {
        try {
            return runTransformPoints13(argv);
        } catch (const std::exception& e) {
            std::cerr << "--> VelaCFD FATAL ERROR (vela transformPoints):\n" << e.what() << "\n";
            return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
        }
    }
    std::string caseDir = ".", region, timeArg;
    std::optional<std::string> translate, rotate, rotateAngle, rpy, ypr, scale, origin;
    bool rotateFields = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            const bool more = i + 1 < argv.size();
            if (s == "-case" && more) {
                caseDir = argv[++i];
            } else if (s == "-region" && more) {
                region = argv[++i];
            } else if (s == "-time" && more) {
                timeArg = argv[++i];
            } else if (s == "-translate" && more) {
                translate = argv[++i];
            } else if (s == "-rotate" && more) {
                rotate = argv[++i];
            } else if (s == "-rotate-angle" && more) {
                rotateAngle = argv[++i];
            } else if (s == "-rollPitchYaw" && more) {
                rpy = argv[++i];
            } else if (s == "-yawPitchRoll" && more) {
                ypr = argv[++i];
            } else if (s == "-scale" && more) {
                scale = argv[++i];
            } else if (s == "-origin" && more) {
                origin = argv[++i];
            } else if (s == "-rotateFields") {
                rotateFields = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela transformPoints [-case <dir>] [-region <name>] [-time <value>]\n"
                             "       [-translate <vector>] [-origin <point>] [-rotate '((a)(b))']\n"
                             "       [-rotate-angle '((axis) degrees)'] [-rollPitchYaw <vector>]\n"
                             "       [-yawPitchRoll <vector>] [-scale <scalar|vector>] [-rotateFields]\n"
                             "Translate, rotate and scale the mesh points (and rotate the fields), as\n"
                             "OpenFOAM's transformPoints does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela transformPoints -help)");
            }
        }
        if (!translate && !rotate && !rotateAngle && !rpy && !ypr && !scale)
            throw std::runtime_error(
                "No operation supplied, use at least one of the following:\n"
                "    -translate -rotate -rotate-angle -rollPitchYaw -yawPitchRoll -scale");

        // Parse everything before touching any file.
        V3 tr{}, org{}, sc{1, 1, 1};
        if (translate) {
            const auto v = numbers("-translate", *translate, {3});
            tr = {v[0], v[1], v[2]};
        }
        if (origin) {
            const auto v = numbers("-origin", *origin, {3});
            org = {v[0], v[1], v[2]};
        }
        std::optional<T33> rot;
        std::vector<double> rotArgs;  // -rotate-angle / -rollPitchYaw / -yawPitchRoll values, for the log
        if (rotate) {
            const auto v = numbers("-rotate", *rotate, {6});
            rot = rotationTensor({v[0], v[1], v[2]}, {v[3], v[4], v[5]});
        } else if (rotateAngle) {
            const auto v = numbers("-rotate-angle", *rotateAngle, {4});
            rotArgs = v;
            rot = axisAngle({v[0], v[1], v[2]}, v[3]);
        } else if (rpy) {
            const auto v = numbers("-rollPitchYaw", *rpy, {3});
            rotArgs = v;
            rot = mul(mul(rotX(v[0]), rotY(v[1])), rotZ(v[2]));
        } else if (ypr) {
            const auto v = numbers("-yawPitchRoll", *ypr, {3});
            rotArgs = v;
            rot = mul(mul(rotZ(v[0]), rotY(v[1])), rotX(v[2]));
        }
        std::size_t nScale = 0;
        if (scale) {
            const auto v = numbers("-scale", *scale, {1, 3});
            nScale = v.size();
            sc = v.size() == 1 ? V3{v[0], v[0], v[0]} : V3{v[0], v[1], v[2]};
        }

        const fs::path root(caseDir);
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        io::ControlDict control;
        try {
            control = io::readControlDict(caseDir);
        } catch (const std::exception& e) {
            // e.g. ${_${FOAM_EXECUTABLE}} expansions OpenFOAM tolerates.
            io::refuse(kTool, std::string("cannot read the controlDict as OpenFOAM does: ") + e.what());
        }
        const io::WriteOptions wo = control.writeOptions();
        // Info numbers at the controlDict writePrecision.
        auto g = [&](double x) {
            char buf[64];
            std::snprintf(buf, sizeof(buf), "%.*g", control.writePrecision, x);
            return std::string(buf);
        };
        auto vec = [&](const V3& v) { return "(" + g(v[0]) + " " + g(v[1]) + " " + g(v[2]) + ")"; };
        const double t0 = control.startFrom == "startTime" ? control.startTime : 0.0;
        io::TimeDir now{t0, io::timeName(t0, control)};
        // As OpenFOAM's Time: startTime even when that directory does not
        // exist; first/latestTime from the time directories.
        if (control.startFrom != "startTime" && !io::listTimes(caseDir).empty())
            now = io::startTimeDir(caseDir, control);
        if (!timeArg.empty()) {
            std::size_t used = 0;
            double t = 0;
            try {
                t = std::stod(timeArg, &used);
            } catch (const std::exception&) {
                used = 0;
            }
            if (used != timeArg.size()) throw std::runtime_error("-time: cannot read '" + timeArg + "' as a time");
            now = {t, io::timeName(t, control)};
        }
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);

        // The points: the latest instance at or before the time.
        fs::path instance = "constant";
        for (const io::TimeDir& td : io::listTimes(caseDir))
            if (td.value <= now.value + 1e-12 * std::max(1.0, std::abs(now.value)) &&
                hasPoints(root / td.name / regionPath / "polyMesh"))
                instance = td.name;
        const fs::path inDir = root / instance / regionPath / "polyMesh";
        std::vector<double> xyz;
        {
            std::string resolved;
            io::Lexer lx(io::readFileContents((inDir / "points").string(), &resolved), resolved);
            io::FileHeader h;
            if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
            xyz = lx.readScalarList(3);
        }
        auto apply = [&](auto&& f) {
            for (std::size_t i = 0; i + 2 < xyz.size(); i += 3) f(&xyz[i]);
        };
        if (translate) {
            std::cout << "Translating points by " << vec(tr) << "\n";
            apply([&](double* p) {
                for (int k = 0; k < 3; ++k) p[k] += tr[k];
            });
        }
        if (origin) std::cout << "Set origin for rotations to " << vec(org) << "\n";
        if (origin && (rot || scale))
            apply([&](double* p) {
                for (int k = 0; k < 3; ++k) p[k] -= org[k];
            });
        if (rot) {
            if (rotateAngle)
                std::cout << "Rotating points \n    about " << vec({rotArgs[0], rotArgs[1], rotArgs[2]})
                          << "\n    angle " << g(rotArgs[3]) << "\n";
            else if (rpy)
                std::cout << "Rotating points by\n    roll  " << g(rotArgs[0]) << "\n    pitch " << g(rotArgs[1])
                          << "\n    yaw   " << g(rotArgs[2]) << "\n";
            else if (ypr)
                std::cout << "Rotating points by\n    yaw   " << g(rotArgs[0]) << "\n    pitch " << g(rotArgs[1])
                          << "\n    roll  " << g(rotArgs[2]) << "\n";
            std::cout << "Rotating points by (";
            for (int k = 0; k < 9; ++k) std::cout << (k ? " " : "") << g((*rot)[static_cast<std::size_t>(k)]);
            std::cout << ")\n";
            const T33& r = *rot;
            apply([&](double* p) {
                const double x = p[0], y = p[1], z = p[2];
                for (int k = 0; k < 3; ++k) p[k] = r[3 * k] * x + r[3 * k + 1] * y + r[3 * k + 2] * z;
            });
        }
        if (scale)
            apply([&](double* p) {
                for (int k = 0; k < 3; ++k) p[k] *= sc[k];
            });
        if (origin && (rot || scale))
            apply([&](double* p) {
                for (int k = 0; k < 3; ++k) p[k] += org[k];
            });

        // Fields of the time, rotated: all read before anything is written.
        std::vector<std::pair<fs::path, io::FieldData>> fields;
        const fs::path tdir = root / now.name / regionPath;
        std::error_code ec;
        if (rot && rotateFields) fields = readRotatedFields(root, caseDir, region, now, *rot, wo, false, "");
        const std::string location = region.empty() ? now.name : (fs::path(now.name) / regionPath).string();
        for (const auto& [path, f] : fields) io::writeField(path.string(), f, location, wo);
        if (scale) {
            if (nScale == 1)
                std::cout << "Scaling points uniformly by " << g(sc[0]) << "\n";
            else
                std::cout << "Scaling points by " << vec(sc) << "\n";
        }
        if (origin) std::cout << "Unset origin for rotations from " << vec(org) << "\n";

        const fs::path outInstance = instance == "constant" ? fs::path("constant") : fs::path(now.name);
        const fs::path outDir = root / outInstance / regionPath / "polyMesh";
        std::cout << "Writing points into directory \"" << fs::absolute(outDir).lexically_normal().string()
                  << "\"\n\n\nEnd\n\n";
        io::WriteOptions po = wo;
        if (po.precision > 0 && po.precision < po.pointsMinPrecision) po.precision = po.pointsMinPrecision;
        const std::string pointsLocation =
            (region.empty() ? outInstance / "polyMesh" : outInstance / regionPath / "polyMesh").string();
        std::string s = io::fileHeader("vectorField", pointsLocation, "points", po);
        io::appendScalarList(s, xyz.data(), xyz.size() / 3, 3, po);
        s += io::fileFooter();
        fs::create_directories(outDir, ec);
        io::writeFileContents((outDir / "points").string(), s, po.compress);
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela transformPoints):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities

// `vela rotateMesh`: OpenFOAM v1912's rotateMesh, matched black-box:
//  - the points (latest instance at or before the start time, else
//    constant) turn by the rotation from <from> onto <to> (both normalised)
//    and are written back there with at least 10 significant digits;
//  - then, for every selected time (all time directories, 0 included;
//    -latestTime, -noZero), the vector, sphericalTensor, symmTensor and
//    tensor volume fields, then the same surface fields, are rotated and
//    rewritten one by one in OpenFOAM's hash-table order of the directory;
//    scalar and point fields stay.
namespace vela::utilities {

int runRotateMesh(const std::vector<std::string>& argv) {
    constexpr const char* tool = "rotateMesh";
    std::string caseDir = ".";
    bool latest = false, noZero = false;
    std::vector<std::string> pos;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-latestTime") {
                latest = true;
            } else if (s == "-noZero") {
                noZero = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela rotateMesh [-case <dir>] [-latestTime] [-noZero] <from> <to>\n"
                             "Rotate the mesh points and the vector/tensor fields of every time by the\n"
                             "rotation from the <from> vector onto the <to> vector, as OpenFOAM's rotateMesh does.\n";
                return 0;
            } else if (s.size() > 1 && s[0] == '-' && !std::isdigit(static_cast<unsigned char>(s[1])) && s[1] != '.') {
                io::refuse(tool, s + " is not supported yet");
            } else {
                pos.push_back(s);
            }
        }
        if (pos.size() != 2) throw std::runtime_error("expected two vectors <from> <to> (vela rotateMesh -help)");
        const auto a = numbers("from", pos[0], {3});
        const auto b = numbers("to", pos[1], {3});
        const T33 rot = rotationTensor({a[0], a[1], a[2]}, {b[0], b[1], b[2]});

        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        // The precision is raised to at least 10 digits before the points
        // are written, and stays so for the fields.
        io::WriteOptions wo = control.writeOptions();
        if (wo.precision > 0 && wo.precision < 10) wo.precision = 10;
        const double t0 = control.startFrom == "startTime" ? control.startTime : 0.0;
        io::TimeDir now{t0, io::timeName(t0, control)};
        if (control.startFrom != "startTime" && !io::listTimes(caseDir).empty())
            now = io::startTimeDir(caseDir, control);
        std::error_code ec;
        for (const io::TimeDir& td : io::listTimes(caseDir))
            if (fs::exists(root / td.name / "polyMesh" / "faces", ec) ||
                fs::exists(root / td.name / "polyMesh" / "faces.gz", ec))
                io::refuse(tool, "a mesh topology in a time directory (" + td.name + "/polyMesh)");
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, tool);

        fs::path instance = "constant";
        for (const io::TimeDir& td : io::listTimes(caseDir))
            if (td.value <= now.value + 1e-12 * std::max(1.0, std::abs(now.value)) &&
                hasPoints(root / td.name / "polyMesh"))
                instance = td.name;
        const fs::path pmDir = root / instance / "polyMesh";
        std::vector<double> xyz;
        {
            std::string resolved;
            io::Lexer lx(io::readFileContents((pmDir / "points").string(), &resolved), resolved);
            io::FileHeader h;
            if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
            xyz = lx.readScalarList(3);
        }
        rotateTuples(xyz, 3, rot);
        {
            io::WriteOptions po = wo;
            if (po.precision > 0 && po.precision < po.pointsMinPrecision) po.precision = po.pointsMinPrecision;
            std::string s = io::fileHeader("vectorField", (instance / "polyMesh").string(), "points", po);
            io::appendScalarList(s, xyz.data(), xyz.size() / 3, 3, po);
            s += io::fileFooter();
            io::writeFileContents((pmDir / "points").string(), s, po.compress);
            std::cout << "Writing points into directory \"" << fs::absolute(pmDir).lexically_normal().string()
                      << "\"\n\n";
        }

        // timeSelector::select0: all times (0 included), -latestTime, -noZero.
        std::vector<std::string> times;
        const auto all = io::listTimes(caseDir);
        if (latest) {
            if (!all.empty() && !(noZero && all.back().value == 0)) times.push_back(all.back().name);
        } else {
            for (const auto& t : all)
                if (!(noZero && t.value == 0)) times.push_back(t.name);
        }
        if (times.empty()) {
            std::cout << "--> FOAM Warning : \n    No time specified or available, selecting 'constant'\n";
            times.push_back("constant");
        }
        std::cout << "Create mesh for time = " << times.front() << "\n\n";
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir), &extras, false);
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);
        io::ParseOptions po;
        po.caseDir = caseDir;
        const std::vector<std::string> libNames =
            controlDictLibs(root, caseDir) ? controlDictLibNames(root, caseDir) : std::vector<std::string>{};
        static const char* const kinds[] = {
            "volVectorField",     "volSphericalTensorField",     "volSymmTensorField",     "volTensorField",
            "surfaceVectorField", "surfaceSphericalTensorField", "surfaceSymmTensorField", "surfaceTensorField"};
        for (const std::string& tn : times) {
            std::cout << "Time = " << tn << "\n";
            const fs::path tdir = root / tn;
            warnFilesWithoutHeader(tool, tdir, tn);
            // IOobjectList of the time: readdir order into 128 buckets.
            FoamHashOrder objs(128);
            std::map<std::string, std::string> cls;
            for (const auto& e : fs::directory_iterator(tdir, ec)) {
                if (!e.is_regular_file(ec)) continue;
                std::string name = e.path().filename().string();
                if (name.empty() || name.back() == '~') continue;
                bool backup = false;
                for (const char* ext : {".bak", ".BAK", ".old", ".save"})
                    if (name.size() > std::strlen(ext) &&
                        name.compare(name.size() - std::strlen(ext), std::string::npos, ext) == 0)
                        backup = true;
                if (backup) continue;
                if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
                const std::string c = fieldClass((tdir / name).string());
                if (c.empty()) continue;
                objs.insert(name);
                cls[name] = c;
            }
            const std::vector<std::string> names = objs.keys();
            for (const char* k : kinds) {
                FoamHashOrder sel(names.size());
                for (const auto& n : names)
                    if (cls[n] == k) sel.insert(n);
                for (const auto& n : sel.keys()) {
                    // Reading a field on AMI patches builds the AMI weights,
                    // whose log OpenFOAM prints (not reproduced).
                    for (const Patch& p : mesh.patches)
                        if (p.type == "cyclicAMI" || p.type == "cyclicACMI" || p.type == "cyclicPeriodicAMI")
                            io::refuse(tool, "fields on a mesh with " + p.type + " patch " + p.name);
                    std::cout << "    Rotating " << n << "\n";
                    const std::string path = (tdir / n).string();
                    if (std::string(k).find("SphericalTensor") != std::string::npos)
                        io::refuse(tool, path + ": " + k + " fields are not supported yet");
                    const io::FieldData f =
                        rotatedField(path, n, kindOf(k), mesh, extras, sizes, rot, libNames, wo, po, tool);
                    io::writeField(path, f, tn, wo);
                }
            }
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela rotateMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities

// `vela flattenMesh`: OpenFOAM v1912's flattenMesh, matched black-box. For
// a 2-D mesh (empty patches): the points below the mean point in the
// normal direction of the first empty face go to the bounding-box minimum
// there, the others to the maximum; then every edge along that normal is
// made parallel to it about its midpoint (held at the mesh centre in the
// empty directions), as twoDPointCorrector does. Points go back where they
// were read, with at least 10 significant digits.
namespace vela::utilities {

int runFlattenMesh(const std::vector<std::string>& argv) {
    constexpr const char* tool = "flattenMesh";
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela flattenMesh [-case <dir>]\n"
                             "Flatten the front and back planes of a 2-D Cartesian mesh, as OpenFOAM's\n"
                             "flattenMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(tool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela flattenMesh -help)");
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        if (wo.precision > 0 && wo.precision < 10) wo.precision = 10;
        const double t0 = control.startFrom == "startTime" ? control.startTime : 0.0;
        io::TimeDir now{t0, io::timeName(t0, control)};
        if (control.startFrom != "startTime" && !io::listTimes(caseDir).empty())
            now = io::startTimeDir(caseDir, control);
        std::error_code ec;
        for (const io::TimeDir& td : io::listTimes(caseDir))
            if (fs::exists(root / td.name / "polyMesh" / "faces", ec) ||
                fs::exists(root / td.name / "polyMesh" / "faces.gz", ec))
                io::refuse(tool, "a mesh topology in a time directory (" + td.name + "/polyMesh)");
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, tool);
        std::cout << "Create polyMesh for time = " << now.name << "\n\n";
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir), &extras, false);

        fs::path instance = "constant";
        for (const io::TimeDir& td : io::listTimes(caseDir))
            if (td.value <= now.value + 1e-12 * std::max(1.0, std::abs(now.value)) &&
                hasPoints(root / td.name / "polyMesh"))
                instance = td.name;
        const fs::path pmDir = root / instance / "polyMesh";
        std::vector<Vec3> pts = io::readPoints((pmDir / "points").string());
        if (pts.empty()) throw std::runtime_error("no points");
        auto cmp = [](Vec3& v, int k) -> scalar& { return k == 0 ? v.x : k == 1 ? v.y : v.z; };
        auto ccmp = [](const Vec3& v, int k) { return k == 0 ? v.x : k == 1 ? v.y : v.z; };
        Vec3 lo = pts[0], hi = pts[0], sum{0, 0, 0};
        for (const Vec3& p : pts) {
            lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
            hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
            sum = {sum.x + p.x, sum.y + p.y, sum.z + p.z};
        }
        auto vtext = [](const Vec3& v) {
            std::string s = "(";
            for (int k = 0; k < 3; ++k) {
                if (k) s += ' ';
                io::appendScalar(s, k == 0 ? v.x : k == 1 ? v.y : v.z, 6);
            }
            return s + ")";
        };
        std::cout << "bounding box: min = " << vtext(lo) << " max = " << vtext(hi) << " metres.\n";
        const double n = static_cast<double>(pts.size());
        const Vec3 mid{static_cast<scalar>(sum.x / n), static_cast<scalar>(sum.y / n), static_cast<scalar>(sum.z / n)};

        // twoDPointCorrector of the mesh as read.
        for (const Patch& p : mesh.patches)
            if (p.type == "wedge" && p.size > 0) io::refuse(tool, "wedge meshes");
        const MeshGeometry g = computeGeometry(mesh);
        Vec3 pn{0, 0, 0}, emptyDir{0, 0, 0};
        bool anyEmpty = false;
        for (const Patch& p : mesh.patches) {
            if (p.type != "empty" || p.size == 0) continue;
            if (!anyEmpty) pn = g.faceAreas[static_cast<std::size_t>(p.start)];
            anyEmpty = true;
            Vec3 s{0, 0, 0};
            for (label i = 0; i < p.size; ++i) {
                const Vec3& a = g.faceAreas[static_cast<std::size_t>(p.start + i)];
                s = {s.x + std::abs(a.x), s.y + std::abs(a.y), s.z + std::abs(a.z)};
            }
            emptyDir = {emptyDir.x + s.x, emptyDir.y + s.y, emptyDir.z + s.z};
        }
        const double mpn = std::sqrt(pn.x * pn.x + pn.y * pn.y + pn.z * pn.z);
        if (mpn < 1e-300) throw std::runtime_error("Cannot determine normal vector from patches.");
        pn = {static_cast<scalar>(pn.x / mpn), static_cast<scalar>(pn.y / mpn), static_cast<scalar>(pn.z / mpn)};
        constexpr double tol = 1.0 - 1e-4;
        int dir = -1;
        for (int k = 0; k < 3 && dir < 0; ++k)
            if (std::abs(ccmp(pn, k)) >= tol) dir = k;
        if (dir < 0) throw std::runtime_error("Plane normal not aligned with the coordinate system");
        std::array<int, 3> solD{1, 1, 1};
        if (anyEmpty) {
            const double m = std::sqrt(emptyDir.x * emptyDir.x + emptyDir.y * emptyDir.y + emptyDir.z * emptyDir.z);
            const Vec3 e = m < 1e-300 ? Vec3{0, 0, 0}
                                      : Vec3{static_cast<scalar>(emptyDir.x / m), static_cast<scalar>(emptyDir.y / m),
                                             static_cast<scalar>(emptyDir.z / m)};
            for (int k = 0; k < 3; ++k) solD[static_cast<std::size_t>(k)] = ccmp(e, k) > 1e-6 ? -1 : 1;
        }
        const int nGeom = (solD[0] > 0) + (solD[1] > 0) + (solD[2] > 0);

        // Normal edges of the mesh as read.
        std::vector<std::pair<label, label>> normalEdges;
        {
            std::set<std::pair<label, label>> seen;
            for (label fi = 0; fi < mesh.nFaces(); ++fi)
                for (label i = 0, nf = mesh.faceSize(fi); i < nf; ++i) {
                    const label* f = mesh.face(fi);
                    label a = f[i], b = f[(i + 1) % nf];
                    if (!seen.insert({std::min(a, b), std::max(a, b)}).second) continue;
                    const Vec3& pa = mesh.points[static_cast<std::size_t>(a)];
                    const Vec3& pb = mesh.points[static_cast<std::size_t>(b)];
                    Vec3 v{pb.x - pa.x, pb.y - pa.y, pb.z - pa.z};
                    const double m = std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
                    v = m < 1e-300 ? Vec3{0, 0, 0}
                                   : Vec3{static_cast<scalar>(v.x / m), static_cast<scalar>(v.y / m),
                                          static_cast<scalar>(v.z / m)};
                    if (std::abs(v.x * pn.x + v.y * pn.y + v.z * pn.z) > tol) normalEdges.push_back({a, b});
                }
            if (pts.size() % 2 != 0)
                std::cout << "--> FOAM Warning : \n    the number of vertices in the geometry is odd - this "
                             "should not be the case for a 2-D case. Please check the geometry.\n";
            if (2 * normalEdges.size() != pts.size())
                io::refuse(tool, "the number of points is not twice the number of edges normal to the plane");
        }

        const double midV = ccmp(mid, dir), minV = ccmp(lo, dir), maxV = ccmp(hi, dir);
        for (Vec3& p : pts) cmp(p, dir) = cmp(p, dir) < midV ? minV : maxV;
        if (nGeom == 2) {
            Vec3 blo = mesh.points[0], bhi = mesh.points[0];
            for (const Vec3& p : mesh.points) {
                blo = {std::min(blo.x, p.x), std::min(blo.y, p.y), std::min(blo.z, p.z)};
                bhi = {std::max(bhi.x, p.x), std::max(bhi.y, p.y), std::max(bhi.z, p.z)};
            }
            for (const auto& [a, b] : normalEdges) {
                Vec3& ps = pts[static_cast<std::size_t>(a)];
                Vec3& pe = pts[static_cast<std::size_t>(b)];
                Vec3 A{static_cast<scalar>(0.5 * (ps.x + pe.x)), static_cast<scalar>(0.5 * (ps.y + pe.y)),
                       static_cast<scalar>(0.5 * (ps.z + pe.z))};
                for (int k = 0; k < 3; ++k)
                    if (solD[static_cast<std::size_t>(k)] == -1) cmp(A, k) = 0.5 * (ccmp(blo, k) + ccmp(bhi, k));
                for (Vec3* q : {&ps, &pe}) {
                    const double d = pn.x * (q->x - A.x) + pn.y * (q->y - A.y) + pn.z * (q->z - A.z);
                    *q = {static_cast<scalar>(A.x + pn.x * d), static_cast<scalar>(A.y + pn.y * d),
                          static_cast<scalar>(A.z + pn.z * d)};
                }
            }
        }
        std::vector<double> xyz;
        for (const Vec3& p : pts) xyz.insert(xyz.end(), {p.x, p.y, p.z});
        std::cout << "Writing points into directory \"" << fs::absolute(pmDir).lexically_normal().string() << "\"\n\n";
        std::string s = io::fileHeader("vectorField", (instance / "polyMesh").string(), "points", wo);
        io::appendScalarList(s, xyz.data(), pts.size(), 3, wo);
        s += io::fileFooter();
        io::writeFileContents((pmDir / "points").string(), s, wo.compress);
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela flattenMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities

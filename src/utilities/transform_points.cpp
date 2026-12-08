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

#include <array>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <optional>
#include <regex>
#include <set>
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

constexpr const char* kTool = "transformPoints";
constexpr double kPi = 3.14159265358979323846;

using V3 = std::array<double, 3>;
using T33 = std::array<double, 9>;  // row-major

// The numbers of an option value such as "(1 0 0)" or "((1 0 0) 45)";
// `counts` lists the accepted numbers of values.
std::vector<double> numbers(const std::string& opt, const std::string& text, std::initializer_list<std::size_t> counts) {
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

V3 unit(V3 a) {
    const double m = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
    if (m == 0) throw std::runtime_error("zero-length rotation vector");
    return {a[0] / m, a[1] / m, a[2] / m};
}

T33 mul(const T33& a, const T33& b) {
    T33 c{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) c[3 * i + j] += a[3 * i + k] * b[3 * k + j];
    return c;
}

T33 rotX(double deg) {
    const double c = std::cos(deg * kPi / 180), s = std::sin(deg * kPi / 180);
    return {1, 0, 0, 0, c, -s, 0, s, c};
}
T33 rotY(double deg) {
    const double c = std::cos(deg * kPi / 180), s = std::sin(deg * kPi / 180);
    return {c, 0, s, 0, 1, 0, -s, 0, c};
}
T33 rotZ(double deg) {
    const double c = std::cos(deg * kPi / 180), s = std::sin(deg * kPi / 180);
    return {c, -s, 0, s, c, 0, 0, 0, 1};
}

// Rotation of `deg` degrees about `axis`, through its quaternion.
T33 axisAngle(V3 axis, double deg) {
    const V3 n = unit(axis);
    const double h = 0.5 * deg * kPi / 180;
    const double w = std::cos(h), x = std::sin(h) * n[0], y = std::sin(h) * n[1], z = std::sin(h) * n[2];
    return {w * w + x * x - y * y - z * z, 2 * (x * y - w * z),         2 * (x * z + w * y),
            2 * (x * y + w * z),         w * w - x * x + y * y - z * z, 2 * (y * z - w * x),
            2 * (x * z - w * y),         2 * (y * z + w * x),         w * w - x * x - y * y + z * z};
}

// Rotation turning direction a onto direction b.
T33 rotationTensor(V3 a, V3 b) {
    a = unit(a);
    b = unit(b);
    const double c = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    if (c < -1 + 1e-12) {
        T33 r{1, 0, 0, 0, 1, 0, 0, 0, 1};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r[3 * i + j] -= 2 * a[i] * a[j];
        return r;
    }
    const V3 v{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    const T33 k{0, -v[2], v[1], v[2], 0, -v[0], -v[1], v[0], 0};
    const T33 k2 = mul(k, k);
    T33 r{1, 0, 0, 0, 1, 0, 0, 0, 1};
    for (int i = 0; i < 9; ++i) r[i] += k[i] + k2[i] / (1 + c);
    return r;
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

// Patch field types of OpenFOAM's finiteVolume and meshTools libraries,
// the ones transformPoints knows without the case's `libs`. Other types are
// read as generic patch fields and written back as they are, unless a
// library in the controlDict's `libs` brings their real class.
const std::set<std::string>& finiteVolumeTypes() {
    static const std::set<std::string> s = {"SRFFreestreamVelocity", "SRFVelocity", "activePressureForceBaffleVelocity", "advective", "calculated", "codedFixedValue", "codedMixed", "cyclic", "cyclicACMI", "cyclicAMI", "cyclicJump", "cyclicSlip", "cylindricalInletVelocity", "directionMixed", "empty", "exprFixedValue", "fan", "fanPressure", "fixedFluxExtrapolatedPressure", "fixedFluxPressure", "fixedGradient", "fixedInternalValue", "fixedJump", "fixedJumpAMI", "fixedMean", "fixedMeanOutletInlet", "fixedNormalInletOutletVelocity", "fixedNormalSlip", "fixedProfile", "fixedValue", "flowRateInletVelocity", "flowRateOutletVelocity", "fluxCorrectedVelocity", "freestream", "freestreamPressure", "freestreamVelocity", "inletOutlet", "interstitialInletVelocity", "mapped", "mappedField", "mappedFixedInternalValue", "mappedFixedPushedInternalValue", "mappedFixedValue", "mappedFlowRate", "mappedVelocityFlux", "matchedFlowRateOutletVelocity", "mixed", "movingWallVelocity", "noSlip", "nonuniformTransformCyclic", "outletInlet", "outletMappedUniformInlet", "outletPhaseMeanVelocity", "partialSlip", "plenumPressure", "pressureDirectedInletOutletVelocity", "pressureDirectedInletVelocity", "pressureInletOutletParSlipVelocity", "pressureInletOutletVelocity", "pressureInletUniformVelocity", "pressureInletVelocity", "pressureNormalInletOutletVelocity", "prghPressure", "prghTotalHydrostaticPressure", "prghTotalPressure", "prghUniformDensityHydrostaticPressure", "processor", "processorCyclic", "rotatingPressureInletOutletVelocity", "rotatingTotalPressure", "rotatingWallVelocity", "sliced", "slip", "supersonicFreestream", "surfaceNormalFixedValue", "swirlFlowRateInletVelocity", "symmetry", "symmetryPlane", "timeVaryingMappedFixedValue", "totalPressure", "totalTemperature", "transform", "translatingWallVelocity", "turbulentDFSEMInlet", "turbulentDigitalFilterInlet", "turbulentInlet", "turbulentIntensityKineticEnergyInlet", "uniformFixedGradient", "uniformFixedValue", "uniformInletOutlet", "uniformJump", "uniformJumpAMI", "uniformNormalFixedValue", "uniformTotalPressure", "variableHeightFlowRate", "variableHeightFlowRateInletVelocity", "waveSurfacePressure", "waveTransmissive", "wedge", "zeroGradient"};
    return s;
}

bool hasPoints(const fs::path& dir) {
    std::error_code ec;
    return fs::exists(dir / "points", ec) || fs::exists(dir / "points.gz", ec);
}

}  // namespace

int runTransformPoints(const std::vector<std::string>& argv) {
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
        if (rotate) {
            const auto v = numbers("-rotate", *rotate, {6});
            rot = rotationTensor({v[0], v[1], v[2]}, {v[3], v[4], v[5]});
        } else if (rotateAngle) {
            const auto v = numbers("-rotate-angle", *rotateAngle, {4});
            rot = axisAngle({v[0], v[1], v[2]}, v[3]);
        } else if (rpy) {
            const auto v = numbers("-rollPitchYaw", *rpy, {3});
            rot = mul(mul(rotX(v[0]), rotY(v[1])), rotZ(v[2]));
        } else if (ypr) {
            const auto v = numbers("-yawPitchRoll", *ypr, {3});
            rot = mul(mul(rotZ(v[0]), rotY(v[1])), rotX(v[2]));
        }
        if (scale) {
            const auto v = numbers("-scale", *scale, {1, 3});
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
            std::cout << "Translating points by (" << tr[0] << " " << tr[1] << " " << tr[2] << ")\n";
            apply([&](double* p) {
                for (int k = 0; k < 3; ++k) p[k] += tr[k];
            });
        }
        if (origin && (rot || scale))
            apply([&](double* p) {
                for (int k = 0; k < 3; ++k) p[k] -= org[k];
            });
        if (rot) {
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
        if (rot && rotateFields && fs::is_directory(tdir, ec)) {
            std::cout << "Create mesh for time = " << now.name << "\n\n";
            io::MeshExtras extras;
            const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir, region), &extras, false);
            std::vector<label> sizes;
            for (const Patch& p : mesh.patches) sizes.push_back(p.size);
            io::ParseOptions po;
            po.caseDir = caseDir;
            bool libs = false;
            try {
                io::ParseOptions cpo;
                cpo.caseDir = caseDir;
                const io::Dictionary cd = io::readDictionary((root / "system" / "controlDict").string(), cpo);
                if (const io::Entry* e = cd.findEntry("libs", false, false))
                    libs = !e->isStream() || e->stream().size() > 2 ||
                           (e->stream().size() == 1 && !e->stream()[0].isPunct('('));
            } catch (const io::UnsupportedError&) {
                throw;
            } catch (const std::exception&) {
                // A controlDict entry VelaCFD cannot expand: look for libs
                // in the text.
                static const std::regex re(R"((^|\n)\s*libs\s*\([^)]*[A-Za-z])");
                libs = std::regex_search(io::readFileContents((root / "system" / "controlDict").string()), re);
            }
            for (const auto& [name, cls] : fieldsIn(tdir, true)) {
                // OpenFOAM skips backup files when it lists a directory.
                bool backup = !name.empty() && name.back() == '~';
                for (const char* ext : {".bak", ".BAK", ".old", ".save"})
                    if (name.size() > std::strlen(ext) && name.compare(name.size() - std::strlen(ext), std::string::npos, ext) == 0)
                        backup = true;
                if (backup) continue;
                const FieldKind kind = kindOf(cls);
                if (kind != FieldKind::vol && kind != FieldKind::surface) continue;
                const std::string path = (tdir / name).string();
                if (cls.find("SphericalTensor") != std::string::npos)
                    io::refuse(kTool, path + ": " + cls + " fields are not supported yet");
                std::cout << "Reading " << cls << ": " << name << "\nTransforming " << name << "\n";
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
                rotateTuples(f.internal, nc, *rot);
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
                    if (libs && !finiteVolumeTypes().count(pd.type))
                        io::refuse(kTool, path + ": patch " + mp.name + ": " + pd.type +
                                              " with libraries loaded from the controlDict (their patch types "
                                              "are written in their own form)");
                    if (kind == FieldKind::surface) {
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
                    }
                    // Types OpenFOAM writes without a value; an empty
                    // patch's value is written "nonuniform 0()".
                    if (kind == FieldKind::vol && pd.type != "cyclicAMI" && noValuePatchTypes().count(pd.type))
                        pd.hasValue = false;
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
                        rotateTuples(pd.value, nc, *rot);
                        if (pd.valueInPlace) {
                            const char* lt = nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
                            std::vector<double> full = pd.value;
                            if (pd.valueUniform) {
                                full.clear();
                                for (label i = 0; i < mp.size; ++i)
                                    full.insert(full.end(), pd.value.begin(), pd.value.end());
                            }
                            pd.dict.setText("value",
                                            mp.size > 0 ? entryText(full, nc, lt, wo) : listText(full, nc, lt, wo));
                        }
                    }
                }
                // Only dimensions, internalField and boundaryField are
                // written back (entries from #include files go).
                f.extra = io::Dictionary();
                f.name = name;
                fields.emplace_back(tdir / name, std::move(f));
            }
        }
        const std::string location = region.empty() ? now.name : (fs::path(now.name) / regionPath).string();
        for (const auto& [path, f] : fields) io::writeField(path.string(), f, location, wo);

        const fs::path outInstance = instance == "constant" ? fs::path("constant") : fs::path(now.name);
        const fs::path outDir = root / outInstance / regionPath / "polyMesh";
        std::cout << "Writing points into directory \"" << outDir.string() << "\"\n\nEnd\n";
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

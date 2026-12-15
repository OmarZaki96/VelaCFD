// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela mapFieldsPar <source case> -consistent`: OpenFOAM v1912's
// mapFieldsPar (conservative mesh-to-mesh mapping), matched black-box and
// against its meshToMesh rules:
//  - source time: the source time nearest the target's start time (or
//    -sourceTime value|latestTime); target time: the target's start time.
//  - cells (cellVolumeWeight): each target cell from the source cells it
//    overlaps, weights = overlap volume over the cell's total overlap;
//    overlaps of at most 1e-6 of the SOURCE cell volume are dropped. An
//    existing target value is kept scaled by (1 - sum of weights) (round-off
//    of zero) and the weighted source values are added (-subtract:
//    subtracted). Target cells without overlap keep their value (new
//    fields: zero).
//  - patches (faceAreaWeightAMI): every non-processor source patch is paired
//    with the target patch of the same name. Each target face from the
//    source faces it overlaps, weights = overlap area over the face's total
//    overlap (overlaps of at most 1e-6 of the SOURCE face area dropped).
//    Every per-face entry of the patch field (value, gradient, refValue,
//    refGradient, valueFraction) is mapped with these weights; with
//    -subtract the value is minus the mapped source value.
//  - a field the target time lacks is created with the source's patch
//    types; surface and point fields of the target time are renamed
//    <name>.unmapped (first free of .unmapped, .unmapped01 ..).
#include "vela/utilities/map_fields_par.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <map>
#include <regex>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/mesh_to_mesh.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "mapFieldsPar";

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

// Compressed rows of (item, weight), one row per target cell or face.
struct Weights {
    std::vector<std::vector<std::pair<label, double>>> rows;
};

// Transposes overlaps whose rows are source items into rows per target
// item, drops overlaps of at most 1e-6 of the source item's size and
// normalises each row by its sum.
Weights targetWeights(const MeshOverlaps& o, label nTarget, const std::vector<double>& sourceSize) {
    Weights w;
    w.rows.assign(static_cast<std::size_t>(nTarget), {});
    const label nSource = static_cast<label>(o.offsets.size()) - 1;
    for (label s = 0; s < nSource; ++s) {
        for (label k = o.offsets[s]; k < o.offsets[s + 1]; ++k) {
            const double a = o.amounts[k];
            if (!(a / sourceSize[static_cast<std::size_t>(s)] > 1e-6)) continue;
            w.rows[static_cast<std::size_t>(o.items[k])].emplace_back(s, a);
        }
    }
    for (auto& r : w.rows) {
        double sum = 0;
        for (const auto& e : r) sum += e.second;
        for (auto& e : r) e.second /= sum;
    }
    return w;
}

// Weighted mapping of per-item tuples: out[i] = sum w * in[j].
std::vector<double> mapList(const Weights& w, const std::vector<double>& in, int nc) {
    std::vector<double> out(w.rows.size() * static_cast<std::size_t>(nc), 0.0);
    for (std::size_t i = 0; i < w.rows.size(); ++i)
        for (const auto& [j, wt] : w.rows[i])
            for (int k = 0; k < nc; ++k) out[i * nc + k] += wt * in[static_cast<std::size_t>(j) * nc + k];
    return out;
}

// Patch types mapped, with their per-face entries other than `value` (and
// whether they write a value).
struct TypeInfo {
    std::vector<std::string> fields;  // per-face entries besides value
    std::vector<int> components;      // 0: the field's own, else fixed
};

const std::map<std::string, TypeInfo>& mappedTypes() {
    static const std::map<std::string, TypeInfo> m = {
        {"calculated", {}},
        {"fixedValue", {}},
        {"movingWallVelocity", {}},
        {"kqRWallFunction", {}},
        {"epsilonWallFunction", {}},
        {"omegaWallFunction", {}},
        {"nutkWallFunction", {}},
        {"nutUWallFunction", {}},
        {"nutLowReWallFunction", {}},
        {"nutUSpaldingWallFunction", {}},
        {"v2WallFunction", {}},
        {"fWallFunction", {}},
        {"zeroGradient", {}},
        {"noSlip", {}},
        {"slip", {}},
        {"empty", {}},
        {"symmetry", {}},
        {"symmetryPlane", {}},
        {"wedge", {}},
        {"fixedGradient", {{"gradient"}, {0}}},
        {"mixed", {{"refValue", "refGradient", "valueFraction"}, {0, 0, 1}}},
        {"inletOutlet", {{"inletValue"}, {0}}},
        {"outletInlet", {{"outletValue"}, {0}}},
    };
    return m;
}

const char* elementType(const std::string& cls) {
    if (cls.find("SphericalTensor") != std::string::npos) return "sphericalTensor";
    if (cls.find("SymmTensor") != std::string::npos) return "symmTensor";
    if (cls.find("Tensor") != std::string::npos) return "tensor";
    if (cls.find("Vector") != std::string::npos) return "vector";
    return "scalar";
}

int typeRank(const std::string& cls) {
    static const std::vector<std::string> order = {"volScalarField", "volVectorField", "volSphericalTensorField",
                                                   "volSymmTensorField", "volTensorField"};
    const auto it = std::find(order.begin(), order.end(), cls);
    return it == order.end() ? -1 : static_cast<int>(it - order.begin());
}

// mvBak(path, ext): the first free of path.ext, path.ext01 .. path.ext99.
void moveToBackup(const fs::path& src, const std::string& ext) {
    for (int n = 0; n <= 99; ++n) {
        std::string dst = src.string() + "." + ext;
        if (n) {
            char idx[8];
            std::snprintf(idx, sizeof idx, "%02d", n);
            dst += idx;
        }
        if (!fs::exists(dst) || n == 99) {
            fs::rename(src, dst);
            return;
        }
    }
}

// The -fields selection: words, or quoted regular expressions.
struct Selection {
    std::vector<std::string> words;
    std::vector<std::regex> patterns;
    bool all = true;
    bool matches(const std::string& name) const {
        if (all) return true;
        if (std::find(words.begin(), words.end(), name) != words.end()) return true;
        for (const auto& re : patterns)
            if (std::regex_match(name, re)) return true;
        return false;
    }
};

Selection parseFields(const std::string& text) {
    Selection s;
    s.all = false;
    const io::TokenList toks = io::tokenize(text);
    for (const io::Token& t : toks) {
        if (t.isPunct('(') || t.isPunct(')')) continue;
        if (t.isString())
            s.patterns.emplace_back(t.text);
        else if (t.isWord())
            s.words.push_back(t.text);
        else
            throw std::runtime_error("-fields: cannot read " + text);
    }
    return s;
}

struct Args {
    std::string caseDir = ".", source, sourceTime, mapMethod = "cellVolumeWeight", patchMapMethod;
    bool consistent = false, subtract = false, noLagrangian = false;
    std::string fields;
    bool haveFields = false;
};

}  // namespace

int runMapFieldsPar(const std::vector<std::string>& argv) {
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
            else if (s == "-subtract")
                a.subtract = true;
            else if (s == "-noLagrangian")
                a.noLagrangian = true;
            else if (s == "-mapMethod")
                a.mapMethod = value();
            else if (s == "-patchMapMethod")
                a.patchMapMethod = value();
            else if (s == "-procMapMethod") {
                const std::string v = value();
                if (v != "AABB" && v != "LOD") throw std::runtime_error("Unknown procMapMethod " + v);
            } else if (s == "-sourceTime")
                a.sourceTime = value();
            else if (s == "-fields") {
                a.fields = value();
                a.haveFields = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela mapFieldsPar <source case> -consistent [-case <dir>]\n"
                             "              [-sourceTime <time|latestTime>] [-subtract] [-fields <list>]\n"
                             "              [-mapMethod cellVolumeWeight] [-patchMapMethod faceAreaWeightAMI]\n"
                             "              [-noLagrangian]\n"
                             "Map the volume fields of the source case's time conservatively (overlap\n"
                             "volumes and areas) onto the target case's start time.\n";
                return 0;
            } else if (s == "-sourceRegion" || s == "-targetRegion" || s == "-parallel" || s == "-region") {
                io::refuse(kTool, s + " is not supported yet");
            } else if (!s.empty() && s[0] == '-') {
                throw std::runtime_error("unknown option " + s + " (vela mapFieldsPar -help)");
            } else if (a.source.empty()) {
                a.source = s;
            } else {
                throw std::runtime_error("unexpected argument " + s);
            }
        }
        if (a.source.empty())
            throw std::runtime_error("vela mapFieldsPar: no source case given (vela mapFieldsPar -help)");
        static const std::vector<std::string> methods = {"direct", "mapNearest", "cellVolumeWeight",
                                                         "correctedCellVolumeWeight"};
        if (std::find(methods.begin(), methods.end(), a.mapMethod) == methods.end())
            throw std::runtime_error("Unknown interpolationMethod " + a.mapMethod +
                                     ". Valid options are: direct, mapNearest, cellVolumeWeight and "
                                     "correctedCellVolumeWeight");
        if (a.mapMethod != "cellVolumeWeight")
            io::refuse(kTool, "-mapMethod " + a.mapMethod + " (only cellVolumeWeight is supported)");
        if (!a.patchMapMethod.empty() && a.patchMapMethod != "faceAreaWeightAMI")
            io::refuse(kTool, "-patchMapMethod " + a.patchMapMethod + " (only faceAreaWeightAMI is supported)");
        if (!a.consistent)
            io::refuse(kTool,
                       "mapping without -consistent (system/mapFieldsDict patchMap and cuttingPatches) is not "
                       "supported yet; pass -consistent when the source and target have the same patches");
        const Selection select = a.haveFields ? parseFields(a.fields) : Selection{};

        // OpenFOAM takes the source case relative to the working directory.
        const fs::path src(a.source);
        const io::ControlDict tgtControl = io::readControlDict(a.caseDir);
        refuseControlDictLibs(a.caseDir, kTool, {});
        // The target's start time, whether or not its directory exists.
        const io::TimeDir tTime =
            tgtControl.startFrom == "startTime"
                ? io::TimeDir{tgtControl.startTime, io::timeName(tgtControl.startTime, tgtControl)}
                : io::startTimeDir(a.caseDir, tgtControl);
        (void)io::readControlDict(src.string());
        const auto sTimes = io::listTimes(src.string());
        if (sTimes.empty()) throw std::runtime_error("No result times in source " + src.string());
        std::size_t si = 0;
        if (a.sourceTime == "latestTime") {
            si = sTimes.size() - 1;
        } else {
            const double t = a.sourceTime.empty() ? tTime.value : std::stod(a.sourceTime);
            double best = 1e300;
            for (std::size_t i = 0; i < sTimes.size(); ++i) {
                const double d = std::abs(sTimes[i].value - t);
                if (d < best) {
                    best = d;
                    si = i;
                }
            }
        }
        const io::TimeDir sTime = sTimes[si];
        for (const auto& [dir, t] : {std::pair{src, sTime.name}, std::pair{fs::path(a.caseDir), tTime.name}})
            if (fs::exists(dir / t / "polyMesh"))
                io::refuse(kTool, (dir / t / "polyMesh").string() + ": a mesh in a time directory");

        std::cout << "Source: " << src.string() << "\nTarget: " << a.caseDir << "\n";
        if (a.subtract) std::cout << "Subtracting mapped source field from target\n";
        std::cout << "\nSource time: " << sTime.name << "\nTarget time: " << tTime.name << "\n\nCreate meshes\n\n";
        const MeshData S = readMesh(src.string());
        const MeshData T = readMesh(a.caseDir);
        std::cout << "Source mesh size: " << S.mesh.nCells << "\tTarget mesh size: " << T.mesh.nCells << "\n\n";
        std::cout << "\nConsistently creating and mapping fields for time " << sTime.name << "\n\n";

        auto refuseCoupled = [&](const Patch& p, const std::string& which) {
            if (p.type == "processor" || p.type == "processorCyclic")
                io::refuse(kTool, which + " case is decomposed (patch " + p.name + ")");
            if (p.type.rfind("cyclic", 0) == 0 || p.type == "nonConformalCyclic" || p.type == "mappedPatch" ||
                p.type == "mappedWall")
                io::refuse(kTool, which + " patch " + p.name + " of type " + p.type);
        };
        for (const Patch& p : S.mesh.patches) refuseCoupled(p, "source");
        for (const Patch& p : T.mesh.patches) refuseCoupled(p, "target");

        // Cells.
        std::cout << "Creating mesh-to-mesh addressing for region0 and region0 regions using cellVolumeWeight\n";
        const MeshOverlaps co = cellOverlapVolumes(S.mesh, S.geo, T.mesh, T.geo);
        std::vector<double> srcVol(S.geo.cellVolumes.begin(), S.geo.cellVolumes.end());
        const Weights cw = targetWeights(co, T.mesh.nCells, srcVol);
        {
            double total = 0;
            for (std::size_t s = 0; s + 1 < co.offsets.size(); ++s)
                for (label k = co.offsets[s]; k < co.offsets[s + 1]; ++k)
                    if (co.amounts[k] / srcVol[s] > 1e-6) total += co.amounts[k];
            std::cout << "    Overlap volume: " << total << "\n";
        }

        // Patches: source patch -> same-named target patch.
        std::vector<label> tgtOf(S.mesh.patches.size(), -1);
        std::vector<label> srcOf(T.mesh.patches.size(), -1);
        std::vector<Weights> pw(S.mesh.patches.size());
        for (std::size_t q = 0; q < S.mesh.patches.size(); ++q) {
            const Patch& sp = S.mesh.patches[q];
            label t = -1;
            for (std::size_t r = 0; r < T.mesh.patches.size(); ++r)
                if (T.mesh.patches[r].name == sp.name) t = static_cast<label>(r);
            if (t < 0) {
                std::string names;
                for (const Patch& p : T.mesh.patches) names += (names.empty() ? "" : " ") + p.name;
                throw std::runtime_error("Source patch " + sp.name +
                                         " not found in target mesh. Available target patches are " +
                                         std::to_string(T.mesh.patches.size()) + "(" + names + ")");
            }
            tgtOf[q] = t;
            srcOf[static_cast<std::size_t>(t)] = static_cast<label>(q);
            const Patch& tp = T.mesh.patches[static_cast<std::size_t>(t)];
            std::cout << "Creating AMI between source patch " << sp.name << " and target patch " << tp.name
                      << " using faceAreaWeightAMI\n";
            if (sp.type == "empty" || tp.type == "empty") continue;  // no values to map
            if (tp.size == 0) io::refuse(kTool, "target patch " + tp.name + " has no faces");
            const MeshOverlaps po = patchOverlapAreas(S.mesh, S.geo, sp, T.mesh, T.geo, tp);
            std::vector<double> area(static_cast<std::size_t>(sp.size));
            for (label i = 0; i < sp.size; ++i) area[i] = double(mag(S.geo.faceAreas[sp.start + i]));
            // OpenFOAM aborts or maps garbage where the patches do not
            // cover each other.
            std::vector<double> covS(static_cast<std::size_t>(sp.size), 0.0),
                covT(static_cast<std::size_t>(tp.size), 0.0);
            for (label i = 0; i < sp.size; ++i)
                for (label k = po.offsets[i]; k < po.offsets[i + 1]; ++k) {
                    covS[static_cast<std::size_t>(i)] += po.amounts[k];
                    covT[static_cast<std::size_t>(po.items[k])] += po.amounts[k];
                }
            for (label i = 0; i < sp.size; ++i)
                if (std::abs(covS[i] / area[i] - 1) > 1e-6)
                    io::refuse(kTool, "source patch " + sp.name + " is not covered by the target patch");
            for (label i = 0; i < tp.size; ++i)
                if (std::abs(covT[i] / double(mag(T.geo.faceAreas[tp.start + i])) - 1) > 1e-6)
                    io::refuse(kTool, "target patch " + tp.name + " is not covered by the source patch");
            pw[q] = targetWeights(po, tp.size, area);
        }
        for (std::size_t r = 0; r < T.mesh.patches.size(); ++r) {
            const Patch& tp = T.mesh.patches[r];
            if (srcOf[r] < 0 && tp.type != "empty" && tp.size > 0)
                io::refuse(kTool, "target patch " + tp.name +
                                      " is not a patch of the source (OpenFOAM v1912 writes uninitialised values)");
        }

        const io::WriteOptions wo = tgtControl.writeOptions();
        const fs::path sdir = src / sTime.name, tdir = fs::path(a.caseDir) / tTime.name;
        if (fs::exists(sdir / "lagrangian") && !a.noLagrangian)
            io::refuse(kTool, (sdir / "lagrangian").string() + ": mapping clouds (pass -noLagrangian)");

        // Fields by type (scalar, vector, sphericalTensor, symmTensor,
        // tensor), each by name.
        std::vector<std::pair<std::string, std::string>> todo;
        for (const auto& [name, cls] : fieldsIn(sdir, true))
            if (typeRank(cls) >= 0 && select.matches(name)) todo.emplace_back(name, cls);
        std::stable_sort(todo.begin(), todo.end(),
                         [](const auto& x, const auto& y) { return typeRank(x.second) < typeRank(y.second); });

        // v1912 -subtract maps the value of an empty patch (no values)
        // through its AMI and aborts.
        if (a.subtract && !todo.empty())
            for (const Patch& p : S.mesh.patches)
                if (p.type == "empty" && p.size > 0)
                    throw std::runtime_error(
                        "Supplied field size is not equal to source patch size\n    source patch   = " +
                        std::to_string(p.size) +
                        "\n    supplied field = 0\n(-subtract with the "
                        "empty patch " +
                        p.name + ", as OpenFOAM v1912)");
        std::error_code ec;
        fs::create_directories(tdir, ec);
        for (const auto& [name, cls] : todo) {
            const std::string spath = (sdir / name).string(), tpath = (tdir / name).string();
            if (cls == "volSphericalTensorField") io::refuse(kTool, spath + ": sphericalTensor fields");
            if (fs::exists(spath + ".gz") || fs::exists(tpath + ".gz"))
                io::refuse(kTool, name + ": compressed field files");
            io::FieldData sf = io::readField(spath, &S.extras.patches, &S.sizes, S.mesh.nCells);
            const int nc = sf.nComponents;
            const char* et = elementType(cls);
            const std::vector<double> sc = sf.internalValues(static_cast<std::size_t>(S.mesh.nCells));
            rewritePatchesAsRead(sf, sc, nc, S.mesh, wo, spath, kTool, name);
            for (const auto& pd : sf.patches)
                if (!mappedTypes().count(pd.type))
                    io::refuse(kTool, spath + ": patch " + pd.name + " type " + pd.type + " (not mapped yet)");

            const bool existing = fs::exists(tpath);
            io::FieldData tf;
            std::vector<double> cells;
            if (existing) {
                std::cout << "    interpolating onto existing field " << name << "\n";
                tf = io::readField(tpath, &T.extras.patches, &T.sizes, T.mesh.nCells);
                if (tf.className != sf.className)
                    throw std::runtime_error(tpath + ": class " + tf.className + ", source has " + sf.className);
                cells = tf.internalValues(static_cast<std::size_t>(T.mesh.nCells));
                rewritePatchesAsRead(tf, cells, nc, T.mesh, wo, tpath, kTool, name);
                for (std::size_t r = 0; r < tf.patches.size(); ++r) {
                    const label q = srcOf[r];
                    if (q < 0) continue;
                    if (tf.patches[r].type != sf.patches[static_cast<std::size_t>(q)].type)
                        io::refuse(kTool, tpath + ": patch " + tf.patches[r].name + " is " + tf.patches[r].type +
                                              " but " + sf.patches[static_cast<std::size_t>(q)].type +
                                              " in the source (mapping between types)");
                }
            } else {
                std::cout << "    creating new field " << name << "\n";
                tf.name = sf.name;
                tf.className = sf.className;
                tf.nComponents = nc;
                tf.dimensions = sf.dimensions;
                tf.extra = sf.extra;
                cells.assign(static_cast<std::size_t>(T.mesh.nCells) * nc, 0.0);
                for (std::size_t r = 0; r < T.mesh.patches.size(); ++r) {
                    io::PatchFieldData pd;
                    if (srcOf[r] >= 0) {
                        pd = sf.patches[static_cast<std::size_t>(srcOf[r])];
                    } else {
                        pd.type = "empty";
                        pd.dict.setText("type", "empty");
                    }
                    pd.name = T.mesh.patches[r].name;
                    tf.patches.push_back(std::move(pd));
                }
            }

            // Cells: old * (1 - sum w) +/- sum w * source.
            for (label c = 0; c < T.mesh.nCells; ++c) {
                const auto& row = cw.rows[static_cast<std::size_t>(c)];
                if (row.empty()) continue;
                double sw = 0;
                for (const auto& e : row) sw += e.second;
                for (int k = 0; k < nc; ++k) {
                    double& x = cells[static_cast<std::size_t>(c) * nc + k];
                    x *= (1.0 - sw);
                    for (const auto& [j, wt] : row) {
                        const double v = wt * sc[static_cast<std::size_t>(j) * nc + k];
                        x = a.subtract ? x - v : x + v;
                    }
                }
            }
            tf.internal = cells;
            tf.internalUniform = allSame(cells, nc);
            if (tf.internalUniform) tf.internal.resize(static_cast<std::size_t>(nc));

            // Patches.
            for (std::size_t r = 0; r < T.mesh.patches.size(); ++r) {
                const label q = srcOf[r];
                if (q < 0) continue;
                const Patch& sp = S.mesh.patches[static_cast<std::size_t>(q)];
                const Patch& tp = T.mesh.patches[r];
                if (sp.type == "empty" || tp.type == "empty") continue;
                const io::PatchFieldData& spd = sf.patches[static_cast<std::size_t>(q)];
                io::PatchFieldData& tpd = tf.patches[r];
                const Weights& w = pw[static_cast<std::size_t>(q)];
                const TypeInfo& ti = mappedTypes().at(spd.type);
                for (std::size_t e = 0; e < ti.fields.size(); ++e) {
                    const int n = ti.components[e] ? ti.components[e] : nc;
                    const char* type = ti.components[e] ? "scalar" : et;
                    const std::vector<double> in =
                        io::readPatchEntry(spd.dict, ti.fields[e], n, static_cast<std::size_t>(sp.size));
                    tpd.dict.setText(ti.fields[e], entryText(mapList(w, in, n), n, type, wo));
                }
                if (spd.hasValue) {
                    std::vector<double> in = spd.value;
                    if (in.size() != static_cast<std::size_t>(sp.size) * nc)
                        in = io::readPatchEntry(spd.dict, "value", nc, static_cast<std::size_t>(sp.size));
                    std::vector<double> v = mapList(w, in, nc);
                    if (a.subtract)
                        for (double& x : v) x = -x;
                    tpd.hasValue = true;
                    tpd.valueUniform = allSame(v, nc);
                    if (tpd.valueUniform) v.resize(static_cast<std::size_t>(nc));
                    tpd.value = std::move(v);
                }
            }
            io::writeField(tpath, tf, tTime.name, wo);
        }

        // Surface and point fields of the target time are not mapped.
        for (const auto& [name, cls] : fieldsIn(tdir, true)) {
            const FieldKind k = kindOf(cls);
            if (k == FieldKind::surface || k == FieldKind::point) moveToBackup(tdir / name, "unmapped");
        }
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela mapFieldsPar):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities

// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela temporalInterpolate`: OpenFOAM v1912's temporalInterpolate utility,
// matched black-box:
//  - for each pair of neighbouring selected times t0 < t1 and each field of
//    t0 (vol then surface fields, scalar .. tensor, names sorted, filtered
//    by -fields), `divisions` times t0 + (j+1)*(t1-t0)/(divisions+1) are
//    written. The time is named in the controlDict time format and the
//    weights use the value read back from that name.
//  - weights: linear (two neighbours) or spline (Catmull-Rom on up to four
//    neighbours, ends extrapolated), from one interpolator whose cached
//    interval carries over from field to field as in OpenFOAM.
//  - value = w0*f0, then += wi*fi, cell by cell and face by face. Patches
//    are written as calculated (constraint types keep their type; vol
//    constraint patches write no value). A patch's value is the one
//    OpenFOAM holds after reading the field: the file's value, the owner
//    cell values for zeroGradient, zero for noSlip.
#include "vela/utilities/temporal_interpolate.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <map>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "field_files.hpp"
#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;

constexpr const char* kTool = "temporalInterpolate";

// One -fields item: a word, or a quoted regular expression.
struct FieldPattern {
    std::string text;
    bool regex = false;
};

std::vector<FieldPattern> parseFields(const std::string& arg) {
    std::vector<FieldPattern> out;
    std::size_t i = 0;
    const std::size_t n = arg.size();
    auto skip = [&]() {
        while (i < n && std::isspace(static_cast<unsigned char>(arg[i]))) ++i;
    };
    skip();
    const bool list = i < n && arg[i] == '(';
    if (list) ++i;
    for (;;) {
        skip();
        if (i >= n) {
            if (list) throw std::runtime_error("-fields: missing ')'");
            break;
        }
        if (list && arg[i] == ')') {
            ++i;
            skip();
            if (i != n) throw std::runtime_error("-fields: text after ')'");
            break;
        }
        FieldPattern p;
        if (arg[i] == '"') {
            ++i;
            while (i < n && arg[i] != '"') {
                if (arg[i] == '\\' && i + 1 < n) ++i;
                p.text += arg[i++];
            }
            if (i >= n) throw std::runtime_error("-fields: missing closing quote");
            ++i;
            p.regex = true;
        } else {
            while (i < n && !std::isspace(static_cast<unsigned char>(arg[i])) && arg[i] != ')' && arg[i] != '(' &&
                   arg[i] != '"')
                p.text += arg[i++];
            if (p.text.empty()) throw std::runtime_error("-fields: cannot read '" + arg + "'");
        }
        out.push_back(p);
        if (!list) {
            skip();
            if (i != n) io::refuse(kTool, "-fields with several items outside a list");
            break;
        }
    }
    return out;
}

bool matches(const std::vector<FieldPattern>& pats, const std::string& name) {
    for (const FieldPattern& p : pats) {
        if (!p.regex) {
            if (p.text == name) return true;
        } else {
            for (char c : p.text)
                if (c == '\\' || c == '[' || c == '{')
                    io::refuse(kTool, "-fields pattern \"" + p.text + "\" (only . * + ? | ( ) are supported)");
            if (std::regex_match(name, std::regex(p.text, std::regex::extended))) return true;
        }
    }
    return false;
}

// Foam::findLower: the last index with samples[i] < t, -1 if none.
long findLower(const std::vector<double>& s, double t) {
    if (s.empty()) return -1;
    long low = 0, high = static_cast<long>(s.size()) - 1;
    while (high - low > 1) {
        const long mid = (low + high) / 2;
        if (s[static_cast<std::size_t>(mid)] < t)
            low = mid;
        else
            high = mid;
    }
    if (s[static_cast<std::size_t>(high)] < t) return high;
    if (s[static_cast<std::size_t>(low)] < t) return low;
    return -1;
}

// linearInterpolationWeights / splineInterpolationWeights::valueWeights,
// with the cached interval of OpenFOAM's interpolator object.
class Weights {
public:
    Weights(std::vector<double> samples, bool spline) : s_(std::move(samples)), spline_(spline) {}

    void valueWeights(double t, std::vector<long>& idx, std::vector<double>& w) {
        if (spline_ && s_.size() <= 2) {
            // A fresh linear interpolator each call.
            long i = findLower(s_, t);
            linear(i, t, idx, w);
            return;
        }
        const long n = static_cast<long>(s_.size());
        if (!(index_ >= 0 && index_ < n && s_[static_cast<std::size_t>(index_)] <= t &&
              (index_ == n - 1 || t <= s_[static_cast<std::size_t>(index_ + 1)])))
            index_ = findLower(s_, t);
        if (!spline_) {
            linear(index_, t, idx, w);
            return;
        }
        if (index_ == -1) {
            idx = {0};
            w = {1};
            return;
        }
        if (index_ == n - 1) {
            idx = {n - 1};
            w = {1};
            return;
        }
        const long lo = index_, hi = index_ + 1;
        const double mu = (t - s_[static_cast<std::size_t>(lo)]) /
                          (s_[static_cast<std::size_t>(hi)] - s_[static_cast<std::size_t>(lo)]);
        const double w0 = 0.5 * (mu * (-1 + mu * (2 - mu)));
        const double w1 = 0.5 * (2 + mu * (mu * (-5 + mu * (3))));
        const double w2 = 0.5 * (mu * (1 + mu * (4 + mu * (-3))));
        const double w3 = 0.5 * (mu * mu * (-1 + mu));
        if (lo > 0) {
            if (hi < n - 1) {
                idx = {lo - 1, lo, hi, hi + 1};
                w = {w0, w1, w2, w3};
            } else {
                idx = {lo - 1, lo, hi};
                w = {w0, w1 - w3, w2 + 2 * w3};
            }
        } else if (hi < n - 1) {
            idx = {lo, hi, hi + 1};
            w = {w1 + 2 * w0, w2 - w0, w3};
        } else {
            idx = {lo, hi};
            w = {w1 + 2 * w0 - w3, w2 - w0 + 2 * w3};
        }
    }

private:
    void linear(long i, double t, std::vector<long>& idx, std::vector<double>& w) const {
        const long n = static_cast<long>(s_.size());
        if (i == -1) {
            idx = {0};
            w = {1.0};
        } else if (i == n - 1) {
            idx = {n - 1};
            w = {1.0};
        } else {
            idx = {i, i + 1};
            const double t0 = s_[static_cast<std::size_t>(i)], t1 = s_[static_cast<std::size_t>(i + 1)];
            const double deltaT = t1 - t0;
            const double a = (t1 - t) / deltaT;
            w = {a, 1.0 - a};
        }
    }

    std::vector<double> s_;
    bool spline_;
    long index_ = -1;
};

std::string g6(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%g", v);
    return b;
}

bool isConstraint(const std::string& t) {
    return t == "empty" || t == "symmetryPlane" || t == "symmetry" || t == "wedge";
}

// A field as OpenFOAM holds it after reading: internal values and one value
// list per patch (empty for patches without values).
struct HeldField {
    io::FieldData data;
    std::vector<double> internal;
    std::vector<std::vector<double>> patches;
};

struct Ctx {
    std::string caseDir;
    fs::path root, regionPath;
    PolyMesh mesh;
    io::MeshExtras extras;
    std::vector<label> sizes;
    bool libs = false;
    io::WriteOptions wo;
};

HeldField readHeld(const Ctx& c, const std::string& timeName, const std::string& name, const std::string& cls) {
    const fs::path path = c.root / timeName / c.regionPath / name;
    std::error_code ec;
    if (!fs::exists(path, ec) && !fs::exists(path.string() + ".gz", ec))
        io::refuse(kTool, "field " + name + " is missing in time " + timeName + " (OpenFOAM stops there)");
    if (io::fieldComponents(cls) == 0 || cls.find("SphericalTensor") != std::string::npos)
        io::refuse(kTool, path.string() + ": " + cls + " fields are not supported yet");
    io::ParseOptions po;
    po.caseDir = c.caseDir;
    HeldField h;
    try {
        h.data = io::readField(path.string(), &c.extras.patches, &c.sizes, -1, po);
    } catch (const io::UnsupportedError&) {
        throw;
    } catch (const std::exception& e) {
        io::refuse(kTool, std::string("cannot read the field as OpenFOAM does: ") + e.what());
    }
    io::FieldData& f = h.data;
    if (f.className != cls) io::refuse(kTool, path.string() + ": class " + f.className + " differs from " + cls);
    const int nc = f.nComponents;
    const bool surface = kindOf(cls) == FieldKind::surface;
    const label nI = c.mesh.nInternalFaces();
    const std::size_t nValues = static_cast<std::size_t>(surface ? nI : c.mesh.nCells);
    h.internal = f.internalValues(nValues);
    h.patches.resize(f.patches.size());
    for (std::size_t q = 0; q < f.patches.size(); ++q) {
        const Patch& mp = c.mesh.patches[q];
        io::PatchFieldData& pd = f.patches[q];
        const std::string& t = pd.type;
        const std::string where = path.string() + ": patch " + mp.name;
        const auto size = static_cast<std::size_t>(mp.size);
        if (mp.type == "cyclic" || mp.type == "cyclicAMI" || mp.type == "cyclicACMI" || mp.type == "cyclicSlip" ||
            mp.type == "processor" || mp.type == "processorCyclic" || mp.type == "nonuniformTransformCyclic")
            io::refuse(kTool, where + ": coupled patch type " + mp.type);
        if (pd.dict.findEntry("patchType", false, false)) io::refuse(kTool, where + ": patchType entry");
        if (isConstraint(t) || isConstraint(mp.type)) {
            if (t != mp.type) io::refuse(kTool, where + ": patch field type " + t + " on a " + mp.type + " patch");
            if (surface && t != "empty") {
                if (!pd.hasValue) io::refuse(kTool, where + ": surface field patch without a value");
                h.patches[q] = f.patchValues(q, size);
            }
            continue;
        }
        if (surface) {
            if (t != "calculated" && t != "fixedValue") io::refuse(kTool, where + ": surface patch type " + t);
            if (!pd.hasValue) io::refuse(kTool, where + ": surface field patch without a value");
            h.patches[q] = f.patchValues(q, size);
            continue;
        }
        // temporalInterpolate links finiteVolume only (no generic patch
        // fields): other types stop OpenFOAM unless controlDict libs bring
        // them, and then their read value is not known here.
        if (!finiteVolumeTypes().count(t))
            io::refuse(kTool, where + ": patch type " + t + " (not a finiteVolume type; OpenFOAM stops on it" +
                                  (c.libs ? " unless a controlDict library defines it)" : ")"));
        std::vector<double> pi;
        pi.reserve(size * static_cast<std::size_t>(nc));
        for (label i = 0; i < mp.size; ++i) {
            const label cell = c.mesh.owner[static_cast<std::size_t>(mp.start + i)];
            for (int k = 0; k < nc; ++k) pi.push_back(h.internal[static_cast<std::size_t>(cell) * nc + k]);
        }
        auto zeroEntry = [&](const char* key) {
            const std::vector<double> g = io::readPatchEntry(pd.dict, key, nc, size);
            return std::all_of(g.begin(), g.end(), [](double x) { return x == 0; });
        };
        if (t == "zeroGradient") {
            h.patches[q] = pi;
        } else if (t == "noSlip") {
            h.patches[q].assign(size * static_cast<std::size_t>(nc), 0.0);
        } else if (t == "fixedGradient") {
            if (!zeroEntry("gradient")) io::refuse(kTool, where + ": fixedGradient with a non-zero gradient");
            h.patches[q] = pi;
        } else if (t == "slip") {
            if (nc != 1) io::refuse(kTool, where + ": slip on a non-scalar field");
            h.patches[q] = pi;
        } else if (t == "fixedFluxPressure" || t == "fixedFluxExtrapolatedPressure") {
            if (pd.hasValue && pd.dict.findEntry("gradient", false, false))
                h.patches[q] = f.patchValues(q, size);
            else
                h.patches[q] = pi;
        } else if (noValuePatchTypes().count(t)) {
            io::refuse(kTool, where + ": patch type " + t + " (value on read not decoded yet)");
        } else {
            // Value from the file, or as OpenFOAM constructs it.
            io::PatchFieldData copy = pd;
            writtenForm(copy, pi, nc, mp.size, true, c.wo, where, kTool, name);
            if (pd.hasValue) {
                h.patches[q] = f.patchValues(q, size);
            } else if (copy.hasValue && !copy.valueUniform &&
                       copy.value.size() == size * static_cast<std::size_t>(nc)) {
                h.patches[q] = copy.value;
            } else {
                io::refuse(kTool, where + ": " + t + " without a value");
            }
        }
    }
    return h;
}

}  // namespace

int runTemporalInterpolate(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region, fieldsArg, interpolationType = "linear";
    bool haveFields = false;
    long divisions = 1;
    TimeOptions topt;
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
            } else if (s == "-fields") {
                fieldsArg = value();
                haveFields = true;
            } else if (s == "-divisions") {
                const std::string v = value();
                char* end = nullptr;
                divisions = std::strtol(v.c_str(), &end, 10);
                if (v.empty() || *end != '\0' || divisions < 0 || divisions > 100000)
                    io::refuse(kTool, "-divisions " + v);
            } else if (s == "-interpolationType") {
                interpolationType = value();
                if (interpolationType != "linear" && interpolationType != "spline")
                    io::refuse(kTool, "interpolationType " + interpolationType + " (OpenFOAM knows linear and spline)");
            } else if (s == "-time") {
                topt.ranges = value();
                topt.time = true;
            } else if (s == "-latestTime") {
                topt.latest = true;
            } else if (s == "-noZero") {
                topt.noZero = true;
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela temporalInterpolate [-case <dir>] [-region <name>] [-fields <list>]\n"
                             "                       [-divisions <n>] [-interpolationType linear|spline]\n"
                             "                       [-time <ranges>] [-latestTime] [-noZero]\n"
                             "Write vol and surface fields at times between the selected time directories.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela temporalInterpolate -help)");
            }
        }
        std::vector<FieldPattern> pats;
        if (haveFields) pats = parseFields(fieldsArg);

        Ctx c;
        c.caseDir = caseDir;
        c.root = fs::path(caseDir);
        c.regionPath = region.empty() ? fs::path() : fs::path(region);
        const io::ControlDict control = io::readControlDict(caseDir);
        c.wo = control.writeOptions();
        c.libs = controlDictLibs(c.root, caseDir);

        // Check everything that would make OpenFOAM stop before writing.
        std::vector<io::TimeDir> times;
        {
            std::ostringstream sink;
            times = selectTimeDirs(caseDir, topt, &sink);
        }
        if (times.empty()) io::refuse(kTool, "no time directory selected (OpenFOAM falls back to constant/)");
        std::error_code ec;
        for (const io::TimeDir& t : times)
            if (fs::exists(c.root / t.name / c.regionPath / "polyMesh", ec))
                io::refuse(kTool, "a mesh in time directory " + t.name + " (moving meshes)");
        for (const char* d : {"fvSchemes", "fvSolution"})
            if (!fs::exists(c.root / "system" / c.regionPath / d, ec) &&
                !fs::exists(c.root / "system" / c.regionPath / (std::string(d) + ".gz"), ec))
                io::refuse(kTool, "system/" + (region.empty() ? std::string() : region + "/") + d +
                                      " is missing (OpenFOAM needs it to create the mesh)");
        const std::string pmDir = io::polyMeshDir(caseDir, region);
        c.mesh = io::readPolyMesh(pmDir, &c.extras);
        for (const Patch& p : c.mesh.patches) c.sizes.push_back(p.size);

        std::ostream& out = std::cout;
        out << "Create time\n\n";
        if (c.wo.binary && c.wo.compress) {
            warnBinaryCompression(caseDir, out);
            c.wo.compress = false;
        }
        if (pats.empty()) {
            out << "Interpolating all fields\n\n";
        } else {
            out << "Interpolating fields " << pats.size() << '(';
            for (std::size_t i = 0; i < pats.size(); ++i)
                out << (i ? " " : "") << (pats[i].regex ? "\"" + pats[i].text + "\"" : pats[i].text);
            out << ")\n\n";
        }
        out << "Using " << divisions << " per time interval\n\n";
        out << "Using interpolation " << interpolationType << "\n\n";
        times = selectTimeDirs(caseDir, topt, &out);

        std::vector<double> samples;
        for (const io::TimeDir& t : times) samples.push_back(t.value);
        const bool spline = interpolationType == "spline";
        if (spline && samples.size() > 2) {
            const double interval = samples[1] - samples[0];
            for (std::size_t i = 2; i < samples.size(); ++i) {
                const double d = samples[i] - samples[i - 1];
                if (std::fabs(d - interval) > 1e-15) {
                    out << "--> FOAM Warning : \n"
                           "    From function Foam::splineInterpolationWeights::splineInterpolationWeights(const "
                           "Foam::scalarField&, bool)\n"
                           "    in file interpolations/interpolationWeights/splineInterpolationWeights/"
                           "splineInterpolationWeights.C at line 68\n"
                           "    Spline interpolation only valid for constant intervals.\n"
                        << "Interval 0-1 : " << g6(interval) << "\nInterval " << i - 1 << '-' << i << " : " << g6(d)
                        << "\n";
                }
            }
        }
        Weights interp(samples, spline);
        out << "Create mesh " << (region.empty() ? std::string() : region + " ") << "for time = " << times[0].name
            << "\n\n";
        out << "Interpolating fields for times:\n";

        // OpenFOAM's order: scalar, vector, sphericalTensor, symmTensor, tensor.
        static const char* order[] = {
            "volScalarField",         "volVectorField",     "volSphericalTensorField", "volSymmTensorField",
            "volTensorField",         "surfaceScalarField", "surfaceVectorField",      "surfaceSphericalTensorField",
            "surfaceSymmTensorField", "surfaceTensorField"};

        // Two passes: the first reads and checks every field (refusals
        // leave the case untouched), the second writes.
        for (int pass = 0; pass < 2; ++pass) {
            const bool write = pass == 1;
            Weights w = interp;
            std::map<std::string, HeldField> cache;  // "<time>/<field>"
            std::ostringstream log;
            for (std::size_t ti = 0; ti + 1 < times.size(); ++ti) {
                const fs::path tdir = c.root / times[ti].name / c.regionPath;
                std::map<std::string, std::string> objects;
                for (const std::string& n : foamReadDirFiles(tdir.string())) {
                    const std::string cls = fieldClass((tdir / n).string());
                    if (!cls.empty()) objects[n] = cls;
                }
                for (const char* cls : order) {
                    std::vector<std::string> names;
                    for (const auto& [n, k] : objects)
                        if (k == cls && (pats.empty() || matches(pats, n))) names.push_back(n);
                    if (names.empty()) continue;
                    log << "    " << cls << 's';
                    for (const std::string& name : names) {
                        log << ' ' << name << '(';
                        const double t0 = times[ti].value, t1 = times[ti + 1].value;
                        const double deltaT = (t1 - t0) / static_cast<double>(divisions + 1);
                        for (long j = 0; j < divisions; ++j) {
                            const double tj = t0 + static_cast<double>(j + 1) * deltaT;
                            const std::string tname = io::timeName(tj, control);
                            log << tname;
                            if (j < divisions - 1) log << ' ';
                            const double tv = std::strtod(tname.c_str(), nullptr);
                            std::vector<long> idx;
                            std::vector<double> wts;
                            w.valueWeights(tv, idx, wts);
                            std::vector<const HeldField*> src;
                            for (long k : idx) {
                                const std::string& sn = times[static_cast<std::size_t>(k)].name;
                                const std::string key = sn + "/" + name;
                                auto it = cache.find(key);
                                if (it == cache.end()) it = cache.emplace(key, readHeld(c, sn, name, cls)).first;
                                src.push_back(&it->second);
                            }
                            // value = w0*f0, then += wi*fi
                            const HeldField& f0 = *src[0];
                            std::vector<double> in(f0.internal.size());
                            for (std::size_t e = 0; e < in.size(); ++e) in[e] = wts[0] * f0.internal[e];
                            std::vector<std::vector<double>> pv(f0.patches.size());
                            for (std::size_t q = 0; q < pv.size(); ++q) {
                                pv[q].resize(f0.patches[q].size());
                                for (std::size_t e = 0; e < pv[q].size(); ++e) pv[q][e] = wts[0] * f0.patches[q][e];
                            }
                            for (std::size_t s = 1; s < src.size(); ++s) {
                                const HeldField& fs_ = *src[s];
                                for (std::size_t e = 0; e < in.size(); ++e) in[e] = in[e] + wts[s] * fs_.internal[e];
                                for (std::size_t q = 0; q < pv.size(); ++q)
                                    for (std::size_t e = 0; e < pv[q].size(); ++e)
                                        pv[q][e] = pv[q][e] + wts[s] * fs_.patches[q][e];
                            }
                            if (!write) continue;
                            const int nc = f0.data.nComponents;
                            const char* ltype = nc == 1   ? "scalar"
                                                : nc == 3 ? "vector"
                                                : nc == 6 ? "symmTensor"
                                                          : "tensor";
                            const std::string loc = region.empty() ? tname : tname + "/" + region;
                            const std::string dims = f0.data.dimensions.toString();
                            std::string text = geometricFieldHeader(cls, loc, name, dims.c_str(), c.wo);
                            if (const io::Entry* e = f0.data.extra.findEntry("oriented", false, false)) {
                                const std::size_t at = text.find(";\n", text.rfind("dimensions      ")) + 2;
                                text.insert(at, "oriented        " + io::renderTokens(e->stream(), c.wo) + ";\n");
                            }
                            text +=
                                "internalField   " + geometricValueText(in, nc, ltype, c.wo) + "\nboundaryField\n{\n";
                            const bool surface = kindOf(cls) == FieldKind::surface;
                            for (std::size_t q = 0; q < pv.size(); ++q) {
                                const Patch& mp = c.mesh.patches[q];
                                const bool constraint = isConstraint(mp.type);
                                text += "    " + mp.name + "\n    {\n        type            " +
                                        (constraint ? mp.type : std::string("calculated")) + ";\n";
                                if (surface || !constraint)
                                    text += "        value           " + geometricValueText(pv[q], nc, ltype, c.wo);
                                text += "    }\n";
                            }
                            text += "}\n" + io::fileFooter();
                            const fs::path odir = c.root / tname / c.regionPath;
                            fs::create_directories(odir);
                            io::writeFileContents((odir / name).string(), text, c.wo.compress);
                        }
                        log << ')';
                    }
                    log << "\n";
                }
            }
            if (write) out << log.str();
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

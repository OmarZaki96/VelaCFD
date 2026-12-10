// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// foamFormatConvert as OpenFOAM v1912 runs it: for constant/ (unless
// -noConstant) and each selected time, the polyMesh files (owner, neighbour,
// faces, points, boundary, the processor addressing, and the zones when
// writing ASCII) and every vol/surface/point field file are read and written
// again in the controlDict format. Fields are rewritten as the dictionaries
// they are (OpenFOAM's fieldDictionary), in OpenFOAM's hash-table order of
// the time directory's files.

#include "vela/utilities/foam_format_convert.hpp"

#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/foam_dictionary.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "vela foamFormatConvert";

struct Format {
    bool binary = false;
    int precision = 6;
    bool compress = false;
};

std::string header(const std::string& cls, const std::string& note, const std::string& location,
                   const std::string& object, bool binary) {
    std::string h =
        "/*--------------------------------*- C++ -*----------------------------------*\\\n"
        "  VelaCFD (OpenFOAM-compatible case file)\n"
        "\\*---------------------------------------------------------------------------*/\n"
        "FoamFile\n{\n    version     2.0;\n";
    h += binary ? "    format      binary;\n" : "    format      ascii;\n";
    h += "    class       " + cls + ";\n";
    if (binary) h += "    arch        \"LSB;label=32;scalar=64\";\n";
    if (!note.empty()) h += "    note        \"" + note + "\";\n";
    if (!location.empty()) h += "    location    \"" + location + "\";\n";
    h += "    object      " + object + ";\n}\n";
    h += "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n";
    return h;
}

// The first pass only checks (so that a refusal changes no file), the
// second writes and logs.
bool gWrite = false;
std::ostream& out() {
    static std::ostream null(nullptr);
    return gWrite ? std::cout : null;
}

void writeObject(const std::string& path, const std::string& head, const std::string& body, bool compress) {
    if (!gWrite) return;
    io::writeFileContents(path, head + "\n" + body + "\n\n// " + std::string(73, '*') + " //\n", compress);
}

std::string num(double v, int precision) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.*g", precision, v);
    return buf;
}

// UList<label> output: binary block, "N(a b)" up to ten entries, else one
// entry per line.
std::string labelListText(const std::vector<std::int64_t>& l, bool binary) {
    const std::size_t n = l.size();
    if (binary) {
        std::string o = "\n" + std::to_string(n) + "\n";
        if (n == 0) return o;
        o += "(";
        for (std::int64_t v : l) {
            const std::int32_t x = static_cast<std::int32_t>(v);
            o.append(reinterpret_cast<const char*>(&x), sizeof x);
        }
        return o + ")";
    }
    bool uniform = n > 1;
    for (std::size_t i = 1; uniform && i < n; ++i) uniform = l[i] == l[0];
    if (uniform) return std::to_string(n) + "{" + std::to_string(l[0]) + "}";
    std::string o;
    if (n <= 10) {
        o = std::to_string(n) + "(";
        for (std::size_t i = 0; i < n; ++i) o += (i ? " " : "") + std::to_string(l[i]);
        return o + ")";
    }
    o = "\n" + std::to_string(n) + "\n(\n";
    for (std::int64_t v : l) o += std::to_string(v) + "\n";
    return o + ")\n";
}

std::string vectorListText(const std::vector<double>& xyz, bool binary, int precision) {
    const std::size_t n = xyz.size() / 3;
    if (binary) {
        std::string o = "\n" + std::to_string(n) + "\n";
        if (n == 0) return o;
        o += "(";
        o.append(reinterpret_cast<const char*>(xyz.data()), xyz.size() * sizeof(double));
        return o + ")";
    }
    auto v = [&](std::size_t i) {
        return "(" + num(xyz[3 * i], precision) + " " + num(xyz[3 * i + 1], precision) + " " +
               num(xyz[3 * i + 2], precision) + ")";
    };
    bool uniform = n > 1;
    for (std::size_t i = 1; uniform && i < n; ++i)
        uniform = xyz[3 * i] == xyz[0] && xyz[3 * i + 1] == xyz[1] && xyz[3 * i + 2] == xyz[2];
    if (uniform) return std::to_string(n) + "{" + v(0) + "}";
    std::string o;
    if (n <= 10) {
        o = std::to_string(n) + "(";
        for (std::size_t i = 0; i < n; ++i) o += (i ? " " : "") + v(i);
        return o + ")";
    }
    o = "\n" + std::to_string(n) + "\n(\n";
    for (std::size_t i = 0; i < n; ++i) o += v(i) + "\n";
    return o + ")\n";
}

io::Lexer openFile(const std::string& path, io::FileHeader& h) {
    std::string text = io::readFileContents(path);
    io::Lexer lx(std::move(text), path);
    if (!io::readHeader(lx, h)) throw std::runtime_error(path + ": no FoamFile header");
    return lx;
}

bool exists(const std::string& path) { return io::fileExists(path); }

// The FoamFile class of a file, or "" when it has no readable header.
std::string headerClass(const std::string& path, io::FileHeader* out = nullptr) {
    try {
        io::FileHeader h;
        openFile(path, h);
        if (out) *out = h;
        return h.className;
    } catch (const std::exception&) {
        return "";
    }
}

void logRW(const std::string& cls, const std::string& name) {
    out() << "        Reading " << cls << " : " << name << "\n        Writing " << name << "\n";
}

std::vector<std::pair<std::string, io::Dictionary>> readNamedDicts(io::Lexer& lx) {
    std::vector<std::pair<std::string, io::Dictionary>> out;
    io::Token t;
    if (!lx.next(t)) lx.error("unexpected end of file");
    if (t.isLabel() && !lx.next(t)) lx.error("unexpected end of file");
    if (!t.isPunct('(')) lx.error("expected '(' to start the list");
    for (;;) {
        if (!lx.next(t)) lx.error("unterminated list");
        if (t.isPunct(')')) break;
        if (!t.isStringOrWord()) lx.error("expected a name");
        const std::string name = t.text;
        io::Token open;
        if (!lx.next(open) || !open.isPunct('{')) lx.error("expected '{' after '" + name + "'");
        io::Dictionary d(name);
        io::ParseOptions po;
        po.keepVariables = true;
        io::parseDictionaryBody(lx, d, po, "", '}');
        out.emplace_back(name, std::move(d));
    }
    return out;
}

// A zone's label (or bool) list as dictionary::set(key, labelList(...))
// leaves it: written as text and read back as plain tokens, "N ( a b )", or
// "N { v }" for a uniform list longer than one.
void relist(io::Entry& e, const std::string& path) {
    io::TokenList& ts = e.stream();
    std::vector<std::int64_t> v;
    auto bad = [&] { io::refuse(kTool, path + ": the zone list " + e.keyword() + " is not a plain list"); };
    if (ts.size() == 1 && ts[0].isCompound() && ts[0].compound && ts[0].compound->isLabel) {
        v = ts[0].compound->labels;
    } else {
        std::size_t i = 0;
        long long n = -1;
        if (i < ts.size() && ts[i].isLabel()) n = ts[i++].labelValue;
        if (i < ts.size() && ts[i].isPunct('{') && n >= 0) {
            if (i + 2 >= ts.size() || !ts[i + 1].isLabel() || !ts[i + 2].isPunct('}')) bad();
            v.assign(static_cast<std::size_t>(n), ts[i + 1].labelValue);
            i += 3;
        } else if (i < ts.size() && ts[i].isPunct('(')) {
            for (++i; i < ts.size() && !ts[i].isPunct(')'); ++i) {
                if (!ts[i].isLabel()) bad();
                v.push_back(ts[i].labelValue);
            }
            if (i >= ts.size()) bad();
            ++i;
        } else if (n == 0) {
            // A binary empty list is its size alone.
        } else {
            bad();
        }
        if (i != ts.size() || (n >= 0 && static_cast<std::size_t>(n) != v.size())) bad();
    }
    const int line = ts.empty() ? 0 : ts[0].line;
    io::TokenList out;
    out.push_back(io::Token::makeLabel(static_cast<std::int64_t>(v.size()), line));
    bool uniform = v.size() > 1;
    for (std::size_t k = 1; uniform && k < v.size(); ++k) uniform = v[k] == v[0];
    if (uniform) {
        out.push_back(io::Token::makePunct('{', line));
        out.push_back(io::Token::makeLabel(v[0], line));
        out.push_back(io::Token::makePunct('}', line));
    } else {
        out.push_back(io::Token::makePunct('(', line));
        for (std::int64_t x : v) out.push_back(io::Token::makeLabel(x, line));
        out.push_back(io::Token::makePunct(')', line));
    }
    ts = std::move(out);
}

void refuseDirectives(const std::string& path, const io::FileHeader& h) {
    if (h.stream.binary) return;
    const io::TokenList toks = io::tokenize(io::readFileContents(path), path);
    for (const io::Token& t : toks)
        if (t.type == io::Token::Type::Directive)
            io::refuse(kTool, path + ": #" + t.text +
                                  " (OpenFOAM keeps directives unexpanded without -enableFunctionEntries)");
}

}  // namespace

int runFoamFormatConvert(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".", region;
        bool noConstant = false, enableEntries = false;
        TimeOptions timeOpts;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> const std::string& {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case") {
                caseDir = value();
            } else if (s == "-region") {
                region = value();
            } else if (s == "-noConstant") {
                noConstant = true;
            } else if (s == "-enableFunctionEntries") {
                enableEntries = true;
            } else if (s == "-time") {
                timeOpts.ranges = value();
                timeOpts.time = true;
            } else if (s == "-latestTime") {
                timeOpts.latest = true;
            } else if (s == "-noZero") {
                timeOpts.noZero = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamFormatConvert [-case <dir>] [-region <name>] [-noConstant]\n"
                             "                              [-time <ranges>] [-latestTime] [-noZero]\n"
                             "Rewrite the mesh and field files of a case in the controlDict writeFormat,\n"
                             "writePrecision and writeCompression, as OpenFOAM's foamFormatConvert does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                throw std::runtime_error("unexpected argument " + s);
            }
        }
        if (enableEntries) io::refuse(kTool, "-enableFunctionEntries");
        if (noConstant) std::cout << "Excluding the constant directory.\n\n";
        std::cout << "Create time\n\n";
        const io::ControlDict control = io::readControlDict(caseDir);
        Format fmt;
        fmt.binary = control.writeFormat == "binary";
        fmt.precision = control.writePrecision;
        fmt.compress = control.writeCompression;
        if (fmt.compress && fmt.binary) {
            // Time::readDict refuses to compress binary files.
            const std::string cdPath = (fs::path(caseDir) / "system" / "controlDict").string();
            const io::TokenList toks = io::tokenize(io::readFileContents(cdPath), cdPath);
            std::size_t first = 0;
            if (!toks.empty() && toks[0].isWord() && toks[0].text == "FoamFile") {
                int depth = 0;
                for (first = 1; first < toks.size(); ++first) {
                    if (toks[first].isPunct('{')) ++depth;
                    if (toks[first].isPunct('}') && --depth == 0) {
                        ++first;
                        break;
                    }
                }
            }
            const int from = first < toks.size() ? toks[first].line : 0;
            const int to = toks.empty() ? 0 : toks.back().line;
            std::cout << "--> FOAM Warning : \n    From function virtual void Foam::Time::readDict()\n    in file "
                         "db/Time/TimeIO.C at line 410\n    Reading \""
                      << fs::absolute(cdPath).lexically_normal().string() << "\" from line " << from << " to line "
                      << to << "\n    Disabled binary format compression (inefficient/ineffective)\n";
            fmt.compress = false;
        }
        if (!region.empty()) std::cout << "Using region " << region << "\n\n";
        const std::string regionPrefix = region;
        const std::string meshLocal = region.empty() ? "polyMesh" : region + "/polyMesh";

        std::vector<io::TimeDir> times = selectTimeDirs(caseDir, timeOpts, &std::cout);
        std::error_code ec;
        if (!noConstant && fs::is_directory(fs::path(caseDir) / "constant", ec))
            times.insert(times.begin(), io::TimeDir{0, "constant"});
        if (times.empty()) io::refuse(kTool, "no time selected (OpenFOAM falls back to 'constant')");

        for (const bool pass : {false, true}) {
            gWrite = pass;
            bool meshCreated = false;
            for (const io::TimeDir& t : times) {
                out() << "Time = " << t.name << "\n";
                const std::string dir =
                    regionPrefix.empty() ? caseDir + "/" + t.name : caseDir + "/" + t.name + "/" + regionPrefix;
                if (fs::is_directory(fs::path(dir) / "lagrangian", ec))
                    io::refuse(kTool, "Lagrangian clouds (" + dir + "/lagrangian)");
                const std::string meshDir = (fs::path(caseDir) / t.name / meshLocal).string();
                const std::string meshLocation = t.name + "/" + meshLocal;

                if (exists(meshDir + "/cells")) io::refuse(kTool, "a cells file in " + meshDir);
                auto labelObj = [&](const std::string& name) {
                    const std::string path = meshDir + "/" + name;
                    if (!exists(path)) return;
                    io::FileHeader h;
                    if (headerClass(path, &h) != "labelList") return;
                    logRW(h.className, name);
                    io::Lexer lx = openFile(path, h);
                    const std::vector<std::int64_t> l = lx.readLabelList();
                    writeObject(path, header("labelList", h.note, meshLocation, name, fmt.binary),
                                labelListText(l, fmt.binary), fmt.compress);
                };
                labelObj("owner");
                labelObj("neighbour");
                {
                    const std::string path = meshDir + "/faces";
                    io::FileHeader h;
                    if (exists(path) && !headerClass(path, &h).empty()) {
                        logRW(h.className, "faces");
                        io::Lexer lx = openFile(path, h);
                        std::vector<std::int64_t> offsets, verts;
                        if (h.className == "faceCompactList") {
                            offsets = lx.readLabelList();
                            verts = lx.readLabelList();
                        } else {
                            lx.readFaceList(offsets, verts);
                        }
                        std::string body;
                        if (fmt.binary) {
                            body = labelListText(offsets, true) + labelListText(verts, true);
                        } else {
                            const std::size_t n = offsets.empty() ? 0 : offsets.size() - 1;
                            auto face = [&](std::size_t f) {
                                std::string s = std::to_string(offsets[f + 1] - offsets[f]) + "(";
                                for (std::int64_t k = offsets[f]; k < offsets[f + 1]; ++k)
                                    s += (k > offsets[f] ? " " : "") +
                                         std::to_string(verts[static_cast<std::size_t>(k)]);
                                return s + ")";
                            };
                            // faces are not contiguous: one line only up to one face.
                            if (n <= 1) {
                                body = std::to_string(n) + "(";
                                for (std::size_t f = 0; f < n; ++f) body += (f ? " " : "") + face(f);
                                body += ")";
                            } else {
                                body = "\n" + std::to_string(n) + "\n(\n";
                                for (std::size_t f = 0; f < n; ++f) body += face(f) + "\n";
                                body += ")\n";
                            }
                        }
                        writeObject(path,
                                    header(fmt.binary ? "faceCompactList" : "faceList", h.note, meshLocation, "faces",
                                           fmt.binary),
                                    body, fmt.compress);
                    }
                }
                {
                    const std::string path = meshDir + "/points";
                    io::FileHeader h;
                    if (exists(path) && headerClass(path, &h) == "vectorField") {
                        logRW(h.className, "points");
                        io::Lexer lx = openFile(path, h);
                        const std::vector<double> xyz = lx.readScalarList(3);
                        writeObject(path, header("vectorField", h.note, meshLocation, "points", fmt.binary),
                                    vectorListText(xyz, fmt.binary, fmt.precision), fmt.compress);
                    }
                }
                // Boundary and zones are written in ASCII whatever the format.
                auto namedList = [&](const std::string& name) {
                    const std::string path = meshDir + "/" + name;
                    io::FileHeader h;
                    if (!exists(path) || headerClass(path, &h).empty()) return;
                    out() << "        Reading " << h.className << " : " << name << "\n";
                    io::Lexer lx = openFile(path, h);
                    auto dicts = readNamedDicts(lx);
                    out() << "        Writing " << name << "\n";
                    std::string body = "\n" + std::to_string(dicts.size()) + "\n(\n";
                    for (auto& [n, d] : dicts) {
                        if (name != "boundary")
                            for (const char* key : {"faceLabels", "flipMap", "cellLabels", "pointLabels"})
                                if (io::Entry* e = d.findEntry(key, false, false)) relist(*e, path);
                        body += openfoamNamedDictText(n, d, fmt.precision) + "\n";
                    }
                    body += ")";
                    writeObject(path, header(h.className, h.note, meshLocation, name, false), body + "\n",
                                fmt.compress);
                };
                namedList("boundary");
                labelObj("pointProcAddressing");
                labelObj("faceProcAddressing");
                labelObj("cellProcAddressing");
                labelObj("boundaryProcAddressing");
                if (exists((fs::path(caseDir) / t.name / regionPrefix / "internalDelaunayVertices").string()))
                    io::refuse(kTool, "internalDelaunayVertices");
                if (!fmt.binary)
                    for (const char* z : {"cellZones", "faceZones", "pointZones"}) namedList(z);

                // Fields, in the hash-table order of the directory's files.
                FoamHashOrder objects(128);
                for (const std::string& f : foamReadDirFiles(dir)) objects.insert(f);
                static const std::set<std::string> fieldClasses = {"volScalarField",
                                                                   "volVectorField",
                                                                   "volSphericalTensorField",
                                                                   "volSymmTensorField",
                                                                   "volTensorField",
                                                                   "surfaceScalarField",
                                                                   "surfaceVectorField",
                                                                   "surfaceSphericalTensorField",
                                                                   "surfaceSymmTensorField",
                                                                   "surfaceTensorField",
                                                                   "pointScalarField",
                                                                   "pointVectorField",
                                                                   "pointSphericalTensorField",
                                                                   "pointSymmTensorField",
                                                                   "pointTensorField",
                                                                   "volScalarField::Internal",
                                                                   "volVectorField::Internal",
                                                                   "volSphericalTensorField::Internal",
                                                                   "volSymmTensorField::Internal",
                                                                   "volTensorField::Internal"};
                for (const std::string& name : objects.keys()) {
                    const std::string path = dir + "/" + name;
                    io::FileHeader h;
                    const std::string cls = headerClass(path, &h);
                    if (!fieldClasses.count(cls)) continue;
                    out() << "        Reading " << cls << " : " << name << "\n";
                    refuseDirectives(path, h);
                    io::ParseOptions po;
                    po.keepVariables = true;
                    po.caseDir = caseDir;
                    io::FileHeader fh;
                    const io::Dictionary d = io::readDictionary(path, po, &fh);
                    out() << "        Writing " << name << "\n";
                    const std::string location = regionPrefix.empty() ? t.name : t.name + "/" + regionPrefix;
                    writeObject(path, header(cls, fh.note, location, name, fmt.binary),
                                openfoamDictionaryText(d, fmt.precision, fmt.binary), fmt.compress);
                }

                if (!meshCreated) {
                    // OpenFOAM creates the mesh to look for clouds.
                    out() << "        Create polyMesh for time = " << t.name << "\n";
                    meshCreated = true;
                }
                out() << "\n";
            }
        }
        std::cout << "End\n\n" << std::flush;
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities

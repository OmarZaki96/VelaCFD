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

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "vela/utilities/cloud_files.hpp"
#include "field_files.hpp"
#include "time_selector.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/foam_dictionary.hpp"
#include "vela/utilities/foam_hash.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/lagrangian/tracking.hpp"
#include "vela/mesh/geometry.hpp"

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
    const std::string arch = "    arch        \"LSB;label=32;scalar=64\";\n";
    const std::string noteLine = note.empty() ? std::string() : "    note        \"" + note + "\";\n";
    if (io::esiSince(2106)) {
        // (From v2106: arch whatever the format, then note, then class.)
        h += arch + noteLine + "    class       " + cls + ";\n";
    } else {
        h += "    class       " + cls + ";\n";
        if (binary) h += arch;
        h += noteLine;
    }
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

// OpenFOAM without -enableFunctionEntries keeps a '#' directive as an entry
// holding the directive and the rest of its line (functionEntry), written
// back character for character at the start of a line. Each directive line
// becomes a placeholder entry here; `raw` gets the text to write back.
std::string protectDirectives(const std::string& text, const std::string& path, std::vector<std::string>& raw) {
    if (text.find('#') == std::string::npos) return text;
    io::TokenList toks;
    {
        io::Lexer lx(text, path);
        io::FileHeader fh;
        io::readHeader(lx, fh);
        io::Token t;
        while (lx.next(t)) toks.push_back(std::move(t));
    }
    std::vector<std::string> lines;
    for (std::size_t a = 0;;) {
        const std::size_t b = text.find('\n', a);
        lines.push_back(text.substr(a, b == std::string::npos ? std::string::npos : b - a));
        if (b == std::string::npos) break;
        a = b + 1;
    }
    std::set<int> protectedLines;
    for (std::size_t i = 0; i < toks.size(); ++i) {
        const io::Token& t = toks[i];
        if (t.isVariable()) {
            // "$name;" in keyword position: not substituted, an entry named
            // "$name" with no value (written quoted).
            const bool keywordPos = i == 0 || toks[i - 1].isPunct(';') || toks[i - 1].isPunct('{') ||
                                    toks[i - 1].isPunct('}') || toks[i - 1].line != t.line;
            const bool prevOk = i == 0 || toks[i - 1].isPunct(';') || toks[i - 1].isPunct('{') ||
                                toks[i - 1].isPunct('}') || protectedLines.count(toks[i - 1].line);
            if (!keywordPos || !prevOk) continue;
            if (i + 1 >= toks.size() || !toks[i + 1].isPunct(';')) {
                if (i + 1 < toks.size() && toks[i + 1].isPunct('{'))
                    io::refuse(kTool, path + ": " + t.toString() + " { } (kept unexpanded by OpenFOAM)");
                continue;
            }
            // The variable becomes a placeholder keyword in place (the
            // writer puts each entry on its own line).
            std::string& line = lines[static_cast<std::size_t>(t.line - 1)];
            const std::string v = t.toString();
            const std::size_t at = line.find(v);
            if (at == std::string::npos || line.find(v, at + 1) != std::string::npos)
                io::refuse(kTool, path + ": " + v + "; (kept unexpanded by OpenFOAM) not found once on its line");
            line.replace(at, v.size(), "__velaDirective" + std::to_string(raw.size()));
            protectedLines.insert(t.line);
            raw.push_back(std::string("\x01") + t.toString());
            continue;
        }
        if (t.type != io::Token::Type::Directive) continue;
        auto refuse = [&](const std::string& why) { io::refuse(kTool, path + ": #" + t.text + " " + why); };
        if (i > 0 && toks[i - 1].line == t.line) refuse("after other text on its line");
        if (i + 1 >= toks.size() || toks[i + 1].line != t.line) refuse("with nothing after it on its line");
        if (t.line < 1 || static_cast<std::size_t>(t.line) > lines.size()) refuse("(line not found)");
        std::string& line = lines[static_cast<std::size_t>(t.line - 1)];
        const std::size_t at = line.find_first_not_of(" \t");
        if (at == std::string::npos || line.compare(at, t.text.size() + 1, "#" + t.text) != 0)
            refuse("(not at the start of its line)");
        std::string r = line.substr(at);
        if (!r.empty() && r.back() == '\r') r.pop_back();
        line = "__velaDirective" + std::to_string(raw.size()) + ";";
        protectedLines.insert(t.line);
        raw.push_back(r);
    }
    if (raw.empty()) return text;
    std::string out;
    for (std::size_t k = 0; k < lines.size(); ++k) {
        if (k) out += '\n';
        out += lines[k];
    }
    return out;
}

// The written dictionary with each placeholder line replaced by its
// directive's text.
std::string restoreDirectives(const std::string& written, const std::vector<std::string>& raw) {
    if (raw.empty()) return written;
    std::string out;
    std::size_t a = 0;
    std::size_t found = 0;
    while (a < written.size()) {
        std::size_t b = written.find('\n', a);
        const std::size_t e = b == std::string::npos ? written.size() : b;
        const std::string line = written.substr(a, e - a);
        const std::size_t at = line.find_first_not_of(" \t");
        bool replaced = false;
        if (at != std::string::npos && line.compare(at, 15, "__velaDirective") == 0) {
            std::size_t q = at + 15, n = 0;
            while (q < line.size() && std::isdigit(static_cast<unsigned char>(line[q])))
                n = n * 10 + static_cast<std::size_t>(line[q++] - '0');
            const std::size_t rest = line.find_first_not_of(" \t;", q);
            if (q > at + 15 && rest == std::string::npos && n < raw.size()) {
                if (!raw[n].empty() && raw[n][0] == '\x01') {
                    // writeKeyword: indented, quoted, padded to column 16.
                    const std::string kw = raw[n].substr(1);
                    const long pad = std::max(1L, 16L - static_cast<long>(kw.size()) - 2L);
                    out +=
                        line.substr(0, at) + "\"" + kw + "\"" + std::string(static_cast<std::size_t>(pad), ' ') + ";";
                } else {
                    out += raw[n];
                }
                replaced = true;
                ++found;
            }
        }
        if (!replaced) out += line;
        if (b == std::string::npos) break;
        out += '\n';
        a = b + 1;
    }
    if (found != raw.size()) throw std::runtime_error("internal: directive placeholders not written back");
    return out;
}

}  // namespace

int runFoamFormatConvert(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".", region;
        bool noConstant = false, enableEntries = false, parallelRun = false;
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
            } else if (s == "-parallel") {
                parallelRun = true;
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
        // -parallel (mpirun -np <n>): each process converts its processor
        // directory, written uncollated (filled first from collated
        // processors<n> directories, which OpenFOAM reads as well).
        const std::string controlCase = caseDir;
        int rank = 0;
        if (parallelRun) {
            int argc0 = 0;
            char** argv0 = nullptr;
            if (!parallel::init(argc0, argv0, true))
                throw std::runtime_error("-parallel: this VelaCFD was built without MPI (VELA_ENABLE_MPI)");
            if (io::fileHandler::settings().kind == io::fileHandler::Kind::collated)
                io::refuse(kTool, "-parallel -fileHandler collated (converts to uncollated processor directories only)");
            rank = parallel::myRank();
            const int n = parallel::nRanks();
            caseDir = io::fileHandler::processorDir(controlCase, rank);
            if (io::fileHandler::hasCollated(controlCase)) io::fileHandler::explode(controlCase, n, rank, caseDir);
            if (!fs::is_directory(caseDir)) throw std::runtime_error("no " + caseDir);
            if (rank != 0) {
                static std::ostream* null = new std::ostream(nullptr);
                std::cout.rdbuf(null->rdbuf());
            }
        }
        if (noConstant) std::cout << "Excluding the constant directory.\n\n";
        std::cout << "Create time\n\n";
        const io::ControlDict control = io::readControlDict(controlCase);
        printOptimisationSwitches(control, kTool);
        Format fmt;
        fmt.binary = control.writeFormat == "binary";
        fmt.precision = control.writePrecision;
        fmt.compress = control.writeCompression;
        if (fmt.compress && fmt.binary) {
            warnBinaryCompression(caseDir, std::cout);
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

        // The mesh's tets, for the clouds' positions (made when needed).
        std::unique_ptr<PolyMesh> trackMesh;
        std::unique_ptr<MeshGeometry> trackGeo;
        std::unique_ptr<lagrangian::TrackMesh> track;
        for (const bool pass : {false, true}) {
            gWrite = pass;
            bool meshCreated = false;
            for (const io::TimeDir& t : times) {
                out() << "Time = " << t.name << "\n";
                const std::string dir =
                    regionPrefix.empty() ? caseDir + "/" + t.name : caseDir + "/" + t.name + "/" + regionPrefix;
                // Clouds (Cloud<passiveParticle> read and written again):
                // coordinates and positions as read, origId -1 and
                // origProcId this process's rank (v1912 constructs the
                // passive particles afresh), the other IOFields rewritten.
                if (gWrite && fs::is_directory(fs::path(dir) / "lagrangian", ec)) {
                    io::WriteOptions wo;
                    wo.binary = fmt.binary;
                    wo.precision = fmt.precision;
                    wo.compress = fmt.compress;
                    for (const auto& e : fs::directory_iterator(fs::path(dir) / "lagrangian", ec)) {
                        if (!e.is_directory(ec)) continue;
                        const fs::path cdir = e.path();
                        const std::string loc = t.name + "/lagrangian/" + cdir.filename().string();
                        const std::string cpath = (cdir / "coordinates").string();
                        if (!exists(cpath)) continue;
                        const utilities::cloud::ListFile co = utilities::cloud::readList(cpath);
                        const std::size_t np = co.size();
                        utilities::cloud::writeList(cpath, co, loc, wo);
                        {
                            // positions (writeLagrangianPositions): the points of the
                            // coordinates on this mesh, with the cell.
                            if (!track) {
                                trackMesh = std::make_unique<PolyMesh>(io::readPolyMesh(io::polyMeshDir(caseDir)));
                                trackGeo = std::make_unique<MeshGeometry>(computeGeometry(*trackMesh));
                                track = std::make_unique<lagrangian::TrackMesh>(*trackMesh, *trackGeo);
                            }
                            const lagrangian::TrackMeshView view = track->hostView();
                            utilities::cloud::ListFile pos;
                            pos.kind = utilities::cloud::ListFile::Kind::positions;
                            pos.cls = co.cls;
                            pos.object = "positions";
                            pos.nScalar = 3;
                            pos.nLabel = 1;
                            for (std::size_t k = 0; k < np; ++k) {
                                lagrangian::TrackState st;
                                st.y = {static_cast<scalar>(co.s[4 * k]), static_cast<scalar>(co.s[4 * k + 1]),
                                        static_cast<scalar>(co.s[4 * k + 2]), static_cast<scalar>(co.s[4 * k + 3])};
                                st.cell = static_cast<label>(co.l[3 * k]);
                                st.tetFace = static_cast<label>(co.l[3 * k + 1]);
                                st.tetPt = static_cast<label>(co.l[3 * k + 2]);
                                const Vec3 x = lagrangian::position(view, st);
                                pos.s.insert(pos.s.end(), {x.x, x.y, x.z});
                                pos.l.push_back(st.cell);
                            }
                            utilities::cloud::writeList((cdir / "positions").string(), pos, loc, wo);
                        }
                        utilities::cloud::ListFile ids;
                        ids.cls = "labelField";
                        ids.nLabel = 1;
                        ids.object = "origId";
                        ids.l.assign(np, -1);
                        utilities::cloud::writeList((cdir / "origId").string(), ids, loc, wo);
                        ids.object = "origProcId";
                        ids.l.assign(np, rank);
                        utilities::cloud::writeList((cdir / "origProcId").string(), ids, loc, wo);
                        std::vector<fs::path> files;
                        for (const auto& fe : fs::directory_iterator(cdir, ec))
                            if (fe.is_regular_file(ec)) files.push_back(fe.path());
                        std::sort(files.begin(), files.end());
                        for (const fs::path& f : files) {
                            const std::string n = f.filename().string();
                            if (n == "coordinates" || n == "positions" || n == "origId" || n == "origProcId") continue;
                            io::FileHeader fh;
                            const std::string cls = headerClass(f.string(), &fh);
                            if (!utilities::cloud::supported(cls, n)) continue;
                            utilities::cloud::writeList(f.string(), utilities::cloud::readList(f.string()), loc, wo);
                        }
                    }
                }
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
                                if (offsets[f + 1] - offsets[f] > 10) {
                                    // (past the short length: one point per line)
                                    std::string s = "\n" + std::to_string(offsets[f + 1] - offsets[f]) + "\n(\n";
                                    for (std::int64_t k = offsets[f]; k < offsets[f + 1]; ++k)
                                        s += std::to_string(verts[static_cast<std::size_t>(k)]) + "\n";
                                    return s + ")\n";
                                }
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
                // The IOobjectList scan warns about files without a header.
                if (gWrite && fs::is_directory(dir, ec))
                    warnFilesWithoutHeader(kTool, dir, regionPrefix.empty() ? t.name : t.name + "/" + regionPrefix);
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
                    std::vector<std::string> raw;
                    const std::string text = protectDirectives(io::readFileContents(path), path, raw);
                    io::ParseOptions po;
                    po.keepVariables = true;
                    po.caseDir = caseDir;
                    io::FileHeader fh;
                    const io::Dictionary d = io::parseDictionary(text, path, po, &fh);
                    out() << "        Writing " << name << "\n";
                    const std::string location = regionPrefix.empty() ? t.name : t.name + "/" + regionPrefix;
                    writeObject(path, header(cls, fh.note, location, name, fmt.binary),
                                restoreDirectives(openfoamDictionaryText(d, fmt.precision, fmt.binary), raw),
                                fmt.compress);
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

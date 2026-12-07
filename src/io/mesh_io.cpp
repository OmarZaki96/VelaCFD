// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/io/mesh_io.hpp"

#include <algorithm>
#include <filesystem>
#include <limits>
#include <sstream>

#include "vela/io/lexer.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"

namespace fs = std::filesystem;

namespace vela::io {

namespace {

// Open a polyMesh list file and position the lexer after its header.
Lexer openListFile(const std::string& path, FileHeader& header) {
    std::string resolved;
    std::string text = readFileContents(path, &resolved);
    Lexer lx(std::move(text), resolved);
    if (!readHeader(lx, header)) lx.error("missing FoamFile header");
    return lx;
}

std::vector<label> toLabels(const std::vector<std::int64_t>& v, const Lexer& lx) {
    std::vector<label> out(v.size());
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (v[i] > std::numeric_limits<label>::max() || v[i] < std::numeric_limits<label>::min())
            lx.error("index " + std::to_string(v[i]) + " does not fit in a 32-bit label");
        out[i] = static_cast<label>(v[i]);
    }
    return out;
}

// Parse "N ( name { ... } name { ... } )", the layout of boundary and zone files.
std::vector<std::pair<std::string, Dictionary>> readNamedDictList(Lexer& lx) {
    std::vector<std::pair<std::string, Dictionary>> out;
    Token t;
    if (!lx.next(t)) lx.error("unexpected end of file");
    long long count = -1;
    if (t.isLabel()) {
        count = static_cast<long long>(t.labelValue);
        if (!lx.next(t)) lx.error("unexpected end of file");
    }
    if (!t.isPunct('(')) lx.error("expected '(' to start the list");
    const std::string dir = fs::path(lx.sourceName()).parent_path().string();
    for (;;) {
        if (!lx.next(t)) lx.error("unterminated list");
        if (t.isPunct(')')) break;
        if (!t.isStringOrWord()) lx.error("expected a name, found '" + t.toString() + "'");
        std::string name = t.text;
        Token open;
        if (!lx.next(open) || !open.isPunct('{')) lx.error("expected '{' after '" + name + "'");
        Dictionary d(name);
        d.setSourceName(lx.sourceName());
        parseDictionaryBody(lx, d, ParseOptions{}, dir, '}');
        out.emplace_back(std::move(name), std::move(d));
    }
    if (count >= 0 && static_cast<long long>(out.size()) != count)
        lx.error("list size mismatch: declared " + std::to_string(count) + ", found " + std::to_string(out.size()));
    return out;
}

std::vector<Zone> readZones(const std::string& path, const char* labelsKey) {
    std::vector<Zone> zones;
    if (!fileExists(path)) return zones;
    FileHeader h;
    Lexer lx = openListFile(path, h);
    for (auto& [name, d] : readNamedDictList(lx)) {
        Zone z;
        z.name = name;
        z.type = d.getOrDefault<std::string>("type", "");
        if (d.found(labelsKey)) {
            std::vector<std::int64_t> raw;
            raw = d.get<std::vector<std::int64_t>>(labelsKey);
            z.labels = toLabels(raw, lx);
        }
        if (d.found("flipMap")) {
            std::vector<std::int64_t> flips = d.get<std::vector<std::int64_t>>("flipMap");
            z.flipMap.assign(flips.begin(), flips.end());
        }
        zones.push_back(std::move(z));
    }
    return zones;
}

// cyclic / cyclicAMI settings of a boundary-file entry.
void readCoupling(const Dictionary& d, PatchCoupling& c) {
    d.readIfPresent("neighbourPatch", c.neighbourPatch);
    d.readIfPresent("transform", c.transform);
    if (d.readIfPresent("separationVector", c.separation)) c.hasSeparation = true;
    d.readIfPresent("rotationAxis", c.rotationAxis);
    d.readIfPresent("rotationCentre", c.rotationCentre);
    if (d.readIfPresent("rotationAngle", c.rotationAngle)) c.hasRotationAngle = true;
    d.readIfPresent("lowWeightCorrection", c.lowWeightCorrection);
    d.readIfPresent("requireMatch", c.AMIRequireMatch);
    d.readIfPresent("nonOverlapPatch", c.nonOverlapPatch);
    d.readIfPresent("periodicPatch", c.periodicPatch);
    d.readIfPresent("matchTolerance", c.matchTolerance);
    label v = 0;
    if (d.readIfPresent("nTransforms", v)) c.nTransforms = static_cast<int>(v);
    if (d.readIfPresent("nSectors", v)) c.nSectors = static_cast<int>(v);
    if (d.readIfPresent("maxIter", v)) c.maxIter = static_cast<int>(v);
}

// mappedPatchBase::readOffsetMode: an explicit offsetMode, else the entry
// that is present (offsets, distance, offset).
void readMapping(const Dictionary& d, label nFaces, PatchMapping& m) {
    d.readIfPresent("sampleMode", m.sampleMode);
    d.readIfPresent("sampleRegion", m.sampleRegion);
    d.readIfPresent("samplePatch", m.samplePatch);
    d.readIfPresent("offset", m.offset);
    d.readIfPresent("distance", m.distance);
    // offsets: a plain list, or a field value ("uniform (x y z)",
    // "nonuniform List<vector> N(...)", as decomposePar writes it).
    if (d.found("offsets")) {
        TokenStream ts(d.lookupStream("offsets"), d.sourceName() + ": " + d.path() + "/offsets");
        if (ts.peek().isWord("uniform") || ts.peek().isWord("nonuniform")) {
            bool uniform = true;
            std::vector<double> v;
            readFieldValue(ts, 3, uniform, v);
            ts.expectEnd();
            const std::size_t n = uniform ? static_cast<std::size_t>(nFaces) : v.size() / 3;
            m.offsets.resize(n);
            for (std::size_t i = 0; i < n; ++i) {
                const std::size_t k = uniform ? 0 : 3 * i;
                m.offsets[i] =
                    Vec3{static_cast<scalar>(v[k]), static_cast<scalar>(v[k + 1]), static_cast<scalar>(v[k + 2])};
            }
        } else {
            m.offsets = d.get<std::vector<Vec3>>("offsets");
        }
    }
    if (!d.readIfPresent("offsetMode", m.offsetMode)) {
        m.offsetMode = d.found("offsets") ? "nonuniform" : d.found("distance") ? "normal" : "uniform";
    }
}

}  // namespace

std::vector<label> readSetLabels(const std::string& path) {
    FileHeader h;
    Lexer lx = openListFile(path, h);
    return toLabels(lx.readLabelList(), lx);
}

bool isConstraintPatchType(const std::string& t) {
    static const char* types[] = {"empty",
                                  "cyclic",
                                  "cyclicAMI",
                                  "cyclicACMI",
                                  "cyclicPeriodicAMI",
                                  "cyclicSlip",
                                  "cyclicRepeatAMI",
                                  "nonuniformTransformCyclic",
                                  "nonConformalCyclic",
                                  "nonConformalError",
                                  "processor",
                                  "processorCyclic",
                                  "symmetryPlane",
                                  "symmetry",
                                  "wedge",
                                  "overset",
                                  "internal"};
    for (const char* s : types)
        if (t == s) return true;
    return false;
}

std::string polyMeshDir(const std::string& caseDir, const std::string& region) {
    fs::path p = fs::path(caseDir) / "constant";
    if (!region.empty()) p /= region;
    return (p / "polyMesh").string();
}

std::vector<PatchInfo> readBoundary(const std::string& dir, std::vector<Patch>* patches) {
    FileHeader h;
    Lexer lx = openListFile((fs::path(dir) / "boundary").string(), h);
    std::vector<PatchInfo> infos;
    if (patches) patches->clear();
    for (auto& [name, d] : readNamedDictList(lx)) {
        PatchInfo info;
        info.name = name;
        info.type = d.get<std::string>("type");
        if (d.found("inGroups")) info.groups = d.get<std::vector<std::string>>("inGroups");
        if (isConstraintPatchType(info.type) &&
            std::find(info.groups.begin(), info.groups.end(), info.type) == info.groups.end())
            info.groups.push_back(info.type);
        if (patches) {
            Patch p;
            p.name = name;
            // cyclicSlip differs from cyclic only for point motion (slip
            // of the points); its fields are cyclic (cyclicSlipFvPatch).
            p.type = info.type == "cyclicSlip" ? "cyclic" : info.type;
            p.size = d.get<label>("nFaces");
            p.start = d.get<label>("startFace");
            if (p.type == "cyclic" || info.type == "cyclicAMI" || info.type == "cyclicACMI" ||
                info.type == "cyclicPeriodicAMI")
                readCoupling(d, p.coupling);
            if (info.type == "mappedPatch" || info.type == "mappedWall") readMapping(d, p.size, p.mapping);
            patches->push_back(std::move(p));
        }
        info.dict = std::move(d);
        infos.push_back(std::move(info));
    }
    return infos;
}

std::vector<Vec3> readPoints(const std::string& path, bool* binary) {
    FileHeader h;
    Lexer lx = openListFile(path, h);
    const std::vector<double> xyz = lx.readScalarList(3);
    const std::size_t n = xyz.size() / 3;
    std::vector<Vec3> points(n);
    for (std::size_t i = 0; i < n; ++i)
        points[i] = Vec3(static_cast<scalar>(xyz[3 * i]), static_cast<scalar>(xyz[3 * i + 1]),
                         static_cast<scalar>(xyz[3 * i + 2]));
    if (binary) *binary = h.stream.binary;
    return points;
}

PolyMesh readPolyMesh(const std::string& dir, MeshExtras* extras, bool validate) {
    const fs::path base(dir);
    PolyMesh mesh;

    // points
    {
        bool binary = false;
        mesh.points = readPoints((base / "points").string(), &binary);
        if (extras) extras->binary = binary;
    }

    // faces
    {
        FileHeader h;
        Lexer lx = openListFile((base / "faces").string(), h);
        std::vector<std::int64_t> offsets, verts;
        if (h.className == "faceCompactList") {
            offsets = lx.readLabelList();
            verts = lx.readLabelList();
        } else if (h.className == "faceList") {
            lx.readFaceList(offsets, verts);
        } else {
            lx.error("unsupported faces class '" + h.className + "'");
        }
        if (offsets.empty()) offsets.push_back(0);
        if (offsets.back() != static_cast<std::int64_t>(verts.size()))
            lx.error("face offsets do not match the vertex list");
        mesh.faceOffsets = toLabels(offsets, lx);
        mesh.faceVertices = toLabels(verts, lx);
    }

    // owner / neighbour
    {
        FileHeader h;
        Lexer lx = openListFile((base / "owner").string(), h);
        mesh.owner = toLabels(lx.readLabelList(), lx);
    }
    {
        FileHeader h;
        Lexer lx = openListFile((base / "neighbour").string(), h);
        mesh.neighbour = toLabels(lx.readLabelList(), lx);
    }

    // boundary
    std::vector<PatchInfo> infos = readBoundary(dir, &mesh.patches);

    // Old-format neighbour lists have one entry per face with -1 on the
    // boundary; keep only the internal part.
    label nInternal = static_cast<label>(mesh.neighbour.size());
    for (const auto& p : mesh.patches)
        if (p.size > 0) nInternal = std::min(nInternal, p.start);
    if (static_cast<std::size_t>(nInternal) < mesh.neighbour.size()) {
        for (std::size_t f = static_cast<std::size_t>(nInternal); f < mesh.neighbour.size(); ++f)
            if (mesh.neighbour[f] >= 0)
                throw ParseError(dir + "/neighbour: boundary face " + std::to_string(f) + " has a neighbour");
        mesh.neighbour.resize(static_cast<std::size_t>(nInternal));
    }

    label maxCell = -1;
    for (label c : mesh.owner) maxCell = std::max(maxCell, c);
    for (label c : mesh.neighbour) maxCell = std::max(maxCell, c);
    mesh.nCells = maxCell + 1;

    if (mesh.faceOffsets.size() != mesh.owner.size() + 1) {
        throw ParseError(dir + ": faces (" + std::to_string(mesh.faceOffsets.size() - 1) + ") and owner (" +
                         std::to_string(mesh.owner.size()) + ") sizes differ");
    }

    if (extras) {
        extras->patches = std::move(infos);
        extras->cellZones = readZones((base / "cellZones").string(), "cellLabels");
        extras->faceZones = readZones((base / "faceZones").string(), "faceLabels");
        extras->pointZones = readZones((base / "pointZones").string(), "pointLabels");
    }

    if (validate) {
        try {
            mesh.validate();
        } catch (const std::exception& e) {
            throw ParseError(dir + ": invalid mesh: " + e.what());
        }
    }
    return mesh;
}

// ---- writing ----------------------------------------------------------------------------

namespace {

std::string meshNote(const PolyMesh& m) {
    return "nPoints:" + std::to_string(m.nPoints()) + "  nCells:" + std::to_string(m.nCells) +
           "  nFaces:" + std::to_string(m.nFaces()) + "  nInternalFaces:" + std::to_string(m.nInternalFaces());
}


}  // namespace

void writePoints(const std::vector<Vec3>& points, const std::string& dir, const std::string& location,
                 const WriteOptions& opts) {
    std::error_code ec;
    fs::create_directories(fs::path(dir), ec);
    std::vector<double> xyz(points.size() * 3);
    for (std::size_t i = 0; i < points.size(); ++i) {
        xyz[3 * i] = points[i].x;
        xyz[3 * i + 1] = points[i].y;
        xyz[3 * i + 2] = points[i].z;
    }
    // OpenFOAM writes points with at least 10 significant digits.
    WriteOptions popts = opts;
    if (popts.precision > 0 && popts.precision < 10) popts.precision = 10;
    std::string s = fileHeader("vectorField", location, "points", popts);
    appendScalarList(s, xyz.data(), points.size(), 3, popts);
    s += fileFooter();
    writeFileContents((fs::path(dir) / "points").string(), s, opts.compress);
}

void writePolyMesh(const PolyMesh& mesh, const std::string& dir, const WriteOptions& opts, const MeshExtras* extras) {
    const fs::path base(dir);
    std::error_code ec;
    fs::create_directories(base, ec);
    const std::string loc = "constant/polyMesh";
    const std::string note = meshNote(mesh);

    writePoints(mesh.points, dir, loc, opts);
    if (opts.binary) {
        std::string s = fileHeader("faceCompactList", loc, "faces", opts);
        appendLabelList(s, mesh.faceOffsets.data(), mesh.faceOffsets.size(), opts);
        s += "\n";
        appendLabelList(s, mesh.faceVertices.data(), mesh.faceVertices.size(), opts);
        s += fileFooter();
        writeFileContents((base / "faces").string(), s, opts.compress);
    } else {
        // ASCII meshes use faceList, as OpenFOAM writes them; some readers
        // (e.g. ParaView's built-in one) only accept faceCompactList in binary.
        std::string s = fileHeader("faceList", loc, "faces", opts);
        s.reserve(s.size() + mesh.faceVertices.size() * 8 + mesh.owner.size() * 4);
        s += std::to_string(mesh.nFaces()) + "\n(\n";
        for (label f = 0; f < mesh.nFaces(); ++f) {
            const label n = mesh.faceSize(f);
            const label* v = mesh.face(f);
            s += std::to_string(n);
            s += '(';
            for (label k = 0; k < n; ++k) {
                if (k) s += ' ';
                s += std::to_string(v[k]);
            }
            s += ")\n";
        }
        s += ")\n";
        s += fileFooter();
        writeFileContents((base / "faces").string(), s, opts.compress);
    }
    {
        std::string s = fileHeader("labelList", loc, "owner", opts, note);
        appendLabelList(s, mesh.owner.data(), mesh.owner.size(), opts);
        s += fileFooter();
        writeFileContents((base / "owner").string(), s, opts.compress);
    }
    {
        std::string s = fileHeader("labelList", loc, "neighbour", opts, note);
        appendLabelList(s, mesh.neighbour.data(), mesh.neighbour.size(), opts);
        s += fileFooter();
        writeFileContents((base / "neighbour").string(), s, opts.compress);
    }
    {
        WriteOptions ascii = opts;
        ascii.binary = false;  // OpenFOAM writes boundary as ASCII
        std::string s = fileHeader("polyBoundaryMesh", loc, "boundary", ascii);
        s += std::to_string(mesh.patches.size()) + "\n(\n";
        for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
            const Patch& p = mesh.patches[i];
            Dictionary d;
            const PatchInfo* info = nullptr;
            if (extras && i < extras->patches.size() && extras->patches[i].name == p.name) info = &extras->patches[i];
            // OpenFOAM's order: type, physicalType, inGroups, nFaces,
            // startFace, then the patch type's own entries. Scalars are
            // written the way an OpenFOAM stream does (6 significant digits).
            d.setText("type", p.type);
            auto copy = [&](const Entry* e) {
                if (e->isDict()) {
                    d.set(e->keyword(), e->dict());
                    return;
                }
                TokenList toks = e->stream();
                for (Token& t : toks) {
                    if (t.type != Token::Type::Scalar) continue;
                    std::ostringstream os;
                    os << t.scalarValue;
                    t = Token::makeWord(os.str(), t.line);
                }
                d.set(e->keyword(), std::move(toks));
            };
            if (info) {
                for (const char* k : {"physicalType", "inGroups"})
                    if (const Entry* e = info->dict.findEntry(k)) copy(e);
            } else if (p.type == "wall" || isConstraintPatchType(p.type)) {
                d.setText("inGroups", "List<word> 1(" + p.type + ")");
            }
            d.setText("nFaces", std::to_string(p.size));
            d.setText("startFace", std::to_string(p.start));
            if (info) {
                for (const Entry* e : info->dict.entries()) {
                    const std::string& k = e->keyword();
                    if (k == "type" || k == "nFaces" || k == "startFace" || k == "physicalType" || k == "inGroups")
                        continue;
                    copy(e);
                }
            }
            s += "    " + p.name + "\n    {\n";
            std::string body = d.toString();
            // indent body by 8
            std::size_t pos = 0;
            while (pos < body.size()) {
                const std::size_t nl = body.find('\n', pos);
                const std::size_t end = nl == std::string::npos ? body.size() : nl;
                s += "        " + body.substr(pos, end - pos) + "\n";
                pos = end + 1;
            }
            s += "    }\n";
        }
        s += ")\n";
        s += fileFooter();
        writeFileContents((base / "boundary").string(), s, false);
    }
    if (extras) {
        if (!extras->cellZones.empty())
            writeZones(extras->cellZones, (base / "cellZones").string(), "regIOobject", "cellLabels", opts);
        if (!extras->faceZones.empty())
            writeZones(extras->faceZones, (base / "faceZones").string(), "regIOobject", "faceLabels", opts);
        if (!extras->pointZones.empty())
            writeZones(extras->pointZones, (base / "pointZones").string(), "regIOobject", "pointLabels", opts);
    }
}

void writeZones(const std::vector<Zone>& zones, const std::string& path, const char* className, const char* labelsKey,
                const WriteOptions& opts) {
    std::string s = fileHeader(className, "constant/polyMesh", fs::path(path).filename().string(), opts);
    s += std::to_string(zones.size()) + "\n(\n";
    for (const auto& z : zones) {
        s += z.name + "\n{\n    type " + z.type + ";\n    " + labelsKey + " List<label> ";
        std::string list;
        appendLabelList(list, z.labels.data(), z.labels.size(), opts);
        if (!list.empty() && list.back() == '\n') list.pop_back();
        s += list + ";\n";
        if (!z.flipMap.empty()) {
            s += "    flipMap List<bool> " + std::to_string(z.flipMap.size());
            if (opts.binary) {
                s += "\n(";
                for (bool b : z.flipMap) s += static_cast<char>(b ? 1 : 0);
                s += ")";
            } else {
                s += "(";
                for (std::size_t i = 0; i < z.flipMap.size(); ++i) {
                    if (i) s += ' ';
                    s += z.flipMap[i] ? '1' : '0';
                }
                s += ")";
            }
            s += ";\n";
        }
        s += "}\n";
    }
    s += ")\n";
    s += fileFooter();
    writeFileContents(path, s, opts.compress);
}

}  // namespace vela::io

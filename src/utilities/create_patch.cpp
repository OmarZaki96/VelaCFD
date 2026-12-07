// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createPatch`: OpenFOAM v1912's createPatch utility (system/
// createPatchDict), matched black-box:
//  - each entry of `patches` names a patch, its patchInfo and where its
//    faces come from (constructFrom patches: the faces of a list of
//    patches, names or quoted regular expressions; constructFrom set: the
//    faces of a faceSet, which must all be boundary faces);
//  - a patch that does not exist yet is appended, in dictionary order; an
//    existing one only receives the faces and keeps its type;
//  - the boundary faces are regrouped in patch order, each patch keeping
//    the original order of its faces, and the faces of the neighbour half
//    of a cyclic (the half with the higher patch index) are reordered and
//    rotated to match the owner half face by face;
//  - patches left without faces are removed;
//  - the mesh is written to the next time (start time + deltaT), or over
//    constant/polyMesh with -overwrite (which also deletes the now invalid
//    polyMesh/sets); fields are not changed.
// The boundary entries of new patches are written as OpenFOAM's patch
// classes write them: the entries a known type does not use are dropped,
// while types that createPatch does not load (overset, ...) keep every
// patchInfo entry.
#include "vela/utilities/create_patch.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <regex>
#include <set>
#include <stdexcept>
#include <unordered_map>

#include "vela/core/tensor.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

struct NameMatcher {
    bool regex = false;
    std::regex re;
    std::string literal;
    bool matches(const std::string& s) const { return regex ? std::regex_match(s, re) : s == literal; }
};

std::vector<NameMatcher> readNames(const io::Dictionary& dict, const std::string& key) {
    const io::TokenList& toks = dict.lookupStream(key);
    std::vector<NameMatcher> out;
    auto add = [&](const io::Token& t) {
        NameMatcher m;
        if (t.type == io::Token::Type::String) {
            m.regex = true;
            m.re = std::regex(t.text);
        } else if (t.isWord()) {
            m.literal = t.text;
        } else {
            throw std::runtime_error(dict.path() + "/" + key + ": expected a name, found '" + t.toString() + "'");
        }
        out.push_back(std::move(m));
    };
    std::size_t i = 0;
    if (i < toks.size() && toks[i].isLabel()) ++i;
    if (i < toks.size() && toks[i].isPunct('(')) {
        for (++i; i < toks.size() && !toks[i].isPunct(')'); ++i) add(toks[i]);
    } else {
        for (; i < toks.size(); ++i) add(toks[i]);
    }
    return out;
}

// The entries of a list of dictionaries ("( { ... } { ... } )").
std::vector<io::Dictionary> readDictList(const io::Dictionary& dict, const std::string& key, const std::string& where) {
    const io::TokenList& toks = dict.lookupStream(key);
    std::vector<io::Dictionary> out;
    std::size_t i = 0;
    if (i < toks.size() && toks[i].isLabel()) ++i;
    if (i >= toks.size() || !toks[i].isPunct('('))
        throw std::runtime_error(where + ": " + key + " must be a list of dictionaries");
    for (++i; i < toks.size() && !toks[i].isPunct(')');) {
        if (!toks[i].isPunct('{')) throw std::runtime_error(where + ": " + key + ": expected '{'");
        std::string body;
        int depth = 0;
        for (; i < toks.size(); ++i) {
            if (toks[i].isPunct('{') && depth++ == 0) continue;
            if (toks[i].isPunct('}') && --depth == 0) break;
            body += toks[i].toString() + " ";
        }
        ++i;
        out.push_back(io::parseDictionary(body, where + "/" + key));
    }
    return out;
}

// Patch types createPatch constructs as their own classes; anything else
// is a generic patch that writes back every entry it was given.
bool knownType(const std::string& t) {
    static const std::set<std::string> known = {"patch",
                                                "wall",
                                                "empty",
                                                "symmetry",
                                                "symmetryPlane",
                                                "wedge",
                                                "cyclic",
                                                "cyclicSlip",
                                                "cyclicAMI",
                                                "cyclicACMI",
                                                "cyclicPeriodicAMI",
                                                "mappedPatch",
                                                "mappedWall",
                                                "processor",
                                                "processorCyclic",
                                                "nonuniformTransformCyclic"};
    return known.count(t) > 0;
}
bool cyclicType(const std::string& t) { return t == "cyclic" || t == "cyclicSlip" || t == "nonuniformTransformCyclic"; }
bool amiType(const std::string& t) { return t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicPeriodicAMI"; }

std::vector<std::string> readWords(const io::Dictionary& d, const std::string& key) {
    std::vector<std::string> out;
    if (!d.found(key)) return out;
    for (const io::Token& t : d.lookupStream(key))
        if (t.isWord() || t.type == io::Token::Type::String) out.push_back(t.text);
    return out;
}

// The boundary entry of a new patch from its patchInfo (everything except
// type, nFaces and startFace, in the order OpenFOAM writes it).
io::PatchInfo newPatchInfo(const std::string& name, const io::Dictionary& info) {
    io::PatchInfo p;
    p.name = name;
    p.type = info.get<std::string>("type");
    const std::string& t = p.type;
    auto copy = [&](const char* k) {
        if (const io::Entry* e = info.findEntry(k)) p.dict.set(k, e->stream());
    };
    if (!knownType(t)) {
        for (const io::Entry* e : info.entries()) {
            const std::string& k = e->keyword();
            if (k == "type" || k == "nFaces" || k == "startFace") continue;
            if (e->isDict())
                p.dict.set(k, e->dict());
            else
                p.dict.set(k, e->stream());
        }
        return p;
    }
    copy("physicalType");
    std::vector<std::string> groups = readWords(info, "inGroups");
    std::vector<std::string> extra;
    if (t == "wall")
        extra = {"wall"};
    else if (t == "mappedPatch")
        extra = {"mappedPatch"};
    else if (t == "mappedWall")
        extra = {"wall", "mappedPatch"};
    else if (t != "patch")
        extra = {t};
    for (const std::string& g : extra)
        if (std::find(groups.begin(), groups.end(), g) == groups.end()) groups.push_back(g);
    if (!groups.empty()) {
        std::string s = std::to_string(groups.size()) + "(";
        for (std::size_t i = 0; i < groups.size(); ++i) s += (i ? " " : "") + groups[i];
        p.dict.setText("inGroups", s + ")");
    }
    if (cyclicType(t) || amiType(t)) {
        if (info.found("matchTolerance"))
            copy("matchTolerance");
        else
            p.dict.setText("matchTolerance", "0.0001");
        if (info.found("transform"))
            copy("transform");
        else
            p.dict.setText("transform", "unknown");
        copy("neighbourPatch");
        const std::string tr = info.getOrDefault<std::string>("transform", "unknown");
        if (tr == "rotational") {
            copy("rotationAxis");
            copy("rotationCentre");
            if (info.found("rotationAngle")) {
                if (amiType(t))
                    io::refuse("createPatch", "patch " + name + ": rotationAngle on a " + t +
                                                  " patch is not supported yet (OpenFOAM v1912 does not "
                                                  "write it back consistently)");
                copy("rotationAngle");
            }
        } else if (tr == "translational") {
            copy("separationVector");
        }
        if (amiType(t)) {
            copy("periodicPatch");
            copy("nonOverlapPatch");
            copy("method");
            copy("lowWeightCorrection");
        }
    } else if (t == "mappedPatch" || t == "mappedWall") {
        copy("sampleMode");
        if (info.found("sampleRegion"))
            copy("sampleRegion");
        else
            p.dict.setText("sampleRegion", "region0");
        copy("samplePatch");
        copy("offsetMode");
        copy("offset");
        copy("offsets");
        copy("distance");
    }
    return p;
}

Vec3 readVec(const io::Dictionary& d, const char* key) { return d.get<Vec3>(std::string_view(key)); }

// Solve the 3x3 system A x = b (Cramer's rule).
Vec3 solve3(const Tensor& A, const Vec3& b) {
    const scalar det =
        A.xx * (A.yy * A.zz - A.yz * A.zy) - A.xy * (A.yx * A.zz - A.yz * A.zx) + A.xz * (A.yx * A.zy - A.yy * A.zx);
    auto col = [&](int c) {
        Tensor M = A;
        scalar* m = &M.xx;
        const scalar* bb = &b.x;
        for (int r = 0; r < 3; ++r) m[3 * r + c] = bb[r];
        return M.xx * (M.yy * M.zz - M.yz * M.zy) - M.xy * (M.yx * M.zz - M.yz * M.zx) +
               M.xz * (M.yx * M.zy - M.yy * M.zx);
    };
    return {col(0) / det, col(1) / det, col(2) / det};
}

// The mapping of the owner half of a cyclic onto its neighbour half:
// x -> R (x - c) + c + t.
struct HalfTransform {
    Tensor R{1, 0, 0, 0, 1, 0, 0, 0, 1};
    Vec3 c{};
    Vec3 t{};
    Vec3 apply(const Vec3& x) const { return dot(R, x - c) + c + t; }
};

struct PatchGeometry {
    Vec3 centre{};  // area-weighted
    Vec3 normal{};  // unit, area-weighted
};

}  // namespace

int runCreatePatch(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath, region;
    bool overwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela createPatch [-case <dir>] [-dict <file>] [-region <name>] [-overwrite]\n"
                             "Create patches from the faces of other patches or of face sets\n"
                             "(system/createPatchDict), as OpenFOAM's createPatch does.\n";
                return 0;
            } else if (s == "-parallel") {
                io::refuse("createPatch", "-parallel is not supported yet (run it before decomposePar)");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela createPatch -help)");
            }
        }
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        if (dictPath.empty())
            dictPath = (fs::path(caseDir) / "system" / regionPath / "createPatchDict").string();
        else if (fs::path(dictPath).is_relative())
            dictPath = (fs::path(caseDir) / dictPath).string();
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        if (!io::listTimes(caseDir).empty()) start = io::startTimeDir(caseDir, control);

        std::cout << "Create time\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        // Not validated: meshes from extrudeMesh may not be upper-triangular
        // yet (the topology change below orders them).
        PolyMesh mesh = io::readPolyMesh(pmDir, &extras, false);
        std::cout << "Create polyMesh for time = " << start.name << "\n\n";
        std::cout << "Reading \"" << (fs::path("system") / regionPath / "createPatchDict").string() << "\"\n\n";
        const io::Dictionary dict = io::readDictionary(dictPath);
        const bool pointSync = dict.get<bool>("pointSync");
        const std::vector<io::Dictionary> entries = readDictList(dict, "patches", dictPath);

        const label nInternal = mesh.nInternalFaces();
        const label nBoundary = mesh.nBoundaryFaces();
        if (extras.patches.size() != mesh.patches.size()) {
            extras.patches.resize(mesh.patches.size());
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                extras.patches[p].name = mesh.patches[p].name;
                extras.patches[p].type = mesh.patches[p].type;
            }
        }
        // Patch of every boundary face.
        std::vector<label> patchOf(static_cast<std::size_t>(nBoundary));
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            for (label k = 0; k < mesh.patches[p].size; ++k)
                patchOf[static_cast<std::size_t>(mesh.patches[p].start - nInternal + k)] = static_cast<label>(p);

        std::vector<Patch> patches = mesh.patches;
        std::vector<io::PatchInfo> infos = extras.patches;
        auto findPatch = [&](const std::string& n) -> label {
            for (std::size_t p = 0; p < patches.size(); ++p)
                if (patches[p].name == n) return static_cast<label>(p);
            return -1;
        };
        // Add the new patches.
        for (const io::Dictionary& e : entries) {
            const std::string name = e.get<std::string>("name");
            if (findPatch(name) >= 0) {
                std::cout << "Patch '" << name
                          << "' already exists.  Only moving patch faces - type will remain the same\n";
                continue;
            }
            const io::Dictionary& info = e.subDict("patchInfo");
            Patch np;
            np.name = name;
            np.type = info.get<std::string>("type");
            np.start = mesh.nFaces();
            infos.push_back(newPatchInfo(name, info));
            std::cout << "Adding new patch " << name << " as patch " << patches.size() << " from \n"
                      << "{\n";
            std::string body = info.toString();
            for (std::size_t pos = 0; pos < body.size();) {
                const std::size_t nl = body.find('\n', pos);
                const std::size_t end = nl == std::string::npos ? body.size() : nl;
                if (end > pos) std::cout << "    " << body.substr(pos, end - pos) << "\n";
                pos = end + 1;
            }
            std::cout << "}\n\n";
            patches.push_back(np);
        }
        std::cout << "\n";
        // Move the faces.
        for (const io::Dictionary& e : entries) {
            const std::string name = e.get<std::string>("name");
            const label dest = findPatch(name);
            const std::string from = e.get<std::string>("constructFrom");
            if (from == "patches") {
                const std::vector<NameMatcher> names = readNames(e, "patches");
                for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                    const std::string& pn = mesh.patches[p].name;
                    if (std::none_of(names.begin(), names.end(), [&](const NameMatcher& m) { return m.matches(pn); }))
                        continue;
                    std::cout << "Moving faces from patch " << pn << " to patch " << dest << "\n";
                    for (label k = 0; k < mesh.patches[p].size; ++k)
                        patchOf[static_cast<std::size_t>(mesh.patches[p].start - nInternal + k)] = dest;
                }
            } else if (from == "set") {
                const std::string setName = e.get<std::string>("set");
                const std::vector<label> labels = io::readSetLabels((fs::path(pmDir) / "sets" / setName).string());
                std::cout << "Read " << labels.size() << " faces from faceSet " << setName << "\n";
                for (label f : labels) {
                    if (f < nInternal || f >= mesh.nFaces())
                        throw std::runtime_error("Face " + std::to_string(f) + " in faceSet " + setName +
                                                 " is not an external face of the mesh.\n"
                                                 "This application can only repatch existing boundary faces.");
                    patchOf[static_cast<std::size_t>(f - nInternal)] = dest;
                }
            } else {
                throw std::runtime_error(dictPath + ": patch " + name + ": constructFrom must be patches or set, not " +
                                         from);
            }
        }

        // Group the boundary faces by patch, each keeping its original order.
        std::vector<std::vector<label>> faces(patches.size());  // per patch: old face labels
        for (label b = 0; b < nBoundary; ++b)
            faces[static_cast<std::size_t>(patchOf[static_cast<std::size_t>(b)])].push_back(b + nInternal);
        std::vector<label> rotateBy(static_cast<std::size_t>(mesh.nFaces()), 0);

        std::cout << "\nDoing topology modification to order faces.\n\n";
        // Order the neighbour half of each cyclic whose faces changed.
        const MeshGeometry geo = computeGeometry(mesh);
        auto patchGeometry = [&](const std::vector<label>& fl) {
            PatchGeometry g;
            Vec3 sumA{};
            scalar sumMag = 0;
            for (label f : fl) {
                const Vec3& Sf = geo.faceAreas[static_cast<std::size_t>(f)];
                const scalar m = mag(Sf);
                g.centre += m * geo.faceCentres[static_cast<std::size_t>(f)];
                sumMag += m;
                sumA += Sf;
            }
            if (sumMag > 0) g.centre /= sumMag;
            const scalar ma = mag(sumA);
            if (ma > 0) g.normal = sumA / ma;
            return g;
        };
        std::vector<char> touched(patches.size(), 0);
        for (const io::Dictionary& e : entries)
            touched[static_cast<std::size_t>(findPatch(e.get<std::string>("name")))] = 1;
        for (std::size_t p = 0; p < patches.size(); ++p) {
            if (!cyclicType(patches[p].type) || faces[p].empty()) continue;
            const io::Dictionary& pd = infos[p].dict;
            const std::string nbrName = pd.getOrDefault<std::string>("neighbourPatch", "");
            const label q = findPatch(nbrName);
            if (q < 0)
                throw std::runtime_error("cyclic patch " + patches[p].name + ": neighbourPatch '" + nbrName +
                                         "' not found");
            if (static_cast<std::size_t>(q) < p) continue;  // p is the neighbour half
            if (!touched[p] && !touched[static_cast<std::size_t>(q)]) continue;
            std::vector<label>& own = faces[p];
            std::vector<label>& nbr = faces[static_cast<std::size_t>(q)];
            if (own.size() != nbr.size())
                throw std::runtime_error("cyclic patches " + patches[p].name + " and " + nbrName + " have " +
                                         std::to_string(own.size()) + " and " + std::to_string(nbr.size()) +
                                         " faces; they must match face by face");
            const PatchGeometry g0 = patchGeometry(own), g1 = patchGeometry(nbr);
            const std::string tr = pd.getOrDefault<std::string>("transform", "unknown");
            std::vector<HalfTransform> candidates;
            if (tr == "translational") {
                const Vec3 s = readVec(pd, "separationVector");
                HalfTransform a, b;
                a.t = s;
                b.t = -1.0 * s;
                candidates = {a, b};
            } else if (tr == "rotational") {
                const Vec3 axis = readVec(pd, "rotationAxis") / mag(readVec(pd, "rotationAxis"));
                const Vec3 c = readVec(pd, "rotationCentre");
                auto proj = [&](const Vec3& v) { return v - dot(v, axis) * axis; };
                const Vec3 a0 = proj(g0.normal), a1 = proj(-1.0 * g1.normal);
                const scalar ang = std::atan2(dot(cross(a0, a1), axis), dot(a0, a1));
                for (scalar sgn : {1.0, -1.0}) {
                    HalfTransform h;
                    h.R = rotationAbout(axis, sgn * ang);
                    h.c = c;
                    candidates.push_back(h);
                }
            } else {
                HalfTransform h;
                if (dot(g0.normal, g1.normal) < -1 + 1e-6 || mag(cross(g0.normal, g1.normal)) < 1e-6) {
                    h.t = g1.centre - g0.centre;
                } else {
                    h.R = rotationOnto(g0.normal, -1.0 * g1.normal);
                    // Rotation centre: (I - R) c = C1 - R C0, fixed along the axis.
                    Vec3 axis = cross(g0.normal, -1.0 * g1.normal);
                    axis = axis / mag(axis);
                    const Tensor I{1, 0, 0, 0, 1, 0, 0, 0, 1};
                    Tensor A = I;
                    A -= h.R;
                    const Vec3 rhs = g1.centre - dot(h.R, g0.centre);
                    Tensor M{};
                    for (int r = 0; r < 3; ++r)
                        for (int col = 0; col < 3; ++col) {
                            scalar s = 0;
                            for (int k = 0; k < 3; ++k) s += (&A.xx)[3 * k + r] * (&A.xx)[3 * k + col];
                            (&M.xx)[3 * r + col] = s + (&axis.x)[r] * (&axis.x)[col];
                        }
                    Vec3 b{};
                    for (int r = 0; r < 3; ++r) {
                        scalar s = 0;
                        for (int k = 0; k < 3; ++k) s += (&A.xx)[3 * k + r] * (&rhs.x)[k];
                        (&b.x)[r] = s + (&axis.x)[r] * dot(axis, g0.centre);
                    }
                    h.c = solve3(M, b);
                }
                candidates = {h};
            }
            const scalar tol = pd.getOrDefault<scalar>("matchTolerance", scalar(1e-4));
            // Match every owner face to a neighbour face by face centre.
            std::vector<label> order;
            bool matched = false;
            for (const HalfTransform& h : candidates) {
                order.assign(own.size(), -1);
                std::vector<char> used(nbr.size(), 0);
                // Spatial hash of the neighbour face centres.
                scalar cellSize = 0;
                for (label f : nbr) cellSize += std::sqrt(mag(geo.faceAreas[static_cast<std::size_t>(f)]));
                cellSize = std::max(cellSize / static_cast<scalar>(nbr.size()), scalar(1e-30));
                auto key = [&](const Vec3& x) {
                    const auto ix = static_cast<long long>(std::floor(x.x / cellSize));
                    const auto iy = static_cast<long long>(std::floor(x.y / cellSize));
                    const auto iz = static_cast<long long>(std::floor(x.z / cellSize));
                    return std::array<long long, 3>{ix, iy, iz};
                };
                std::map<std::array<long long, 3>, std::vector<std::size_t>> grid;
                for (std::size_t j = 0; j < nbr.size(); ++j)
                    grid[key(geo.faceCentres[static_cast<std::size_t>(nbr[j])])].push_back(j);
                bool ok = true;
                for (std::size_t i = 0; i < own.size() && ok; ++i) {
                    const label f = own[i];
                    const Vec3 x = h.apply(geo.faceCentres[static_cast<std::size_t>(f)]);
                    scalar maxEdge = 0;
                    const label n = mesh.faceSize(f);
                    for (label k = 0; k < n; ++k)
                        maxEdge =
                            std::max(maxEdge, mag(mesh.points[static_cast<std::size_t>(mesh.face(f)[k])] -
                                                  mesh.points[static_cast<std::size_t>(mesh.face(f)[(k + 1) % n])]));
                    const auto k0 = key(x);
                    scalar best = std::numeric_limits<scalar>::max();
                    long long bestJ = -1;
                    const long long reach = 1 + static_cast<long long>(maxEdge * tol / cellSize);
                    for (long long dx = -reach; dx <= reach; ++dx)
                        for (long long dy = -reach; dy <= reach; ++dy)
                            for (long long dz = -reach; dz <= reach; ++dz) {
                                auto it = grid.find({k0[0] + dx, k0[1] + dy, k0[2] + dz});
                                if (it == grid.end()) continue;
                                for (std::size_t j : it->second) {
                                    if (used[j]) continue;
                                    const scalar d = mag(geo.faceCentres[static_cast<std::size_t>(nbr[j])] - x);
                                    if (d < best) {
                                        best = d;
                                        bestJ = static_cast<long long>(j);
                                    }
                                }
                            }
                    if (bestJ < 0 || best > tol * maxEdge) {
                        ok = false;
                        break;
                    }
                    used[static_cast<std::size_t>(bestJ)] = 1;
                    order[i] = nbr[static_cast<std::size_t>(bestJ)];
                    // Rotate the neighbour face so that its first vertex is
                    // the image of the owner face's first vertex.
                    const label g = order[i];
                    const Vec3 v0 = h.apply(mesh.points[static_cast<std::size_t>(mesh.face(f)[0])]);
                    label bestK = 0;
                    scalar bd = std::numeric_limits<scalar>::max();
                    for (label k = 0; k < mesh.faceSize(g); ++k) {
                        const scalar d = mag(mesh.points[static_cast<std::size_t>(mesh.face(g)[k])] - v0);
                        if (d < bd) {
                            bd = d;
                            bestK = k;
                        }
                    }
                    rotateBy[static_cast<std::size_t>(g)] = bestK;
                }
                if (ok) {
                    matched = true;
                    break;
                }
            }
            if (!matched)
                throw std::runtime_error("cyclic patches " + patches[p].name + " and " + nbrName +
                                         ": the faces do not match within matchTolerance " + std::to_string(tol) +
                                         " (check transform and the patch geometry)");
            nbr = order;
        }
        std::cout << (pointSync ? "Synchronising points.\n\n" : "Not synchronising points.\n\n");

        // Remove the patches without faces.
        std::cout << "Removing patches with no faces in them.\n\n";
        std::vector<Patch> outPatches;
        std::vector<io::PatchInfo> outInfos;
        std::vector<std::vector<label>> outFaces;
        for (std::size_t p = 0; p < patches.size(); ++p) {
            if (faces[p].empty()) {
                std::cout << "Removing zero-sized patch " << patches[p].name << " type " << patches[p].type
                          << " at position " << p << "\n";
                continue;
            }
            outPatches.push_back(patches[p]);
            outInfos.push_back(infos[p]);
            outFaces.push_back(faces[p]);
        }
        std::cout << "Removing patches.\n";

        // Renumber the boundary faces.
        PolyMesh out;
        out.points = mesh.points;
        out.nCells = mesh.nCells;

        std::vector<label> newIndex(static_cast<std::size_t>(mesh.nFaces()), -1);
        std::vector<label> oldOf;
        oldOf.reserve(static_cast<std::size_t>(mesh.nFaces()));
        // Internal faces in upper-triangular order (by owner, then neighbour).
        for (label f = 0; f < nInternal; ++f) oldOf.push_back(f);
        std::stable_sort(oldOf.begin(), oldOf.end(), [&](label a, label b) {
            const auto ua = static_cast<std::size_t>(a), ub = static_cast<std::size_t>(b);
            if (mesh.owner[ua] != mesh.owner[ub]) return mesh.owner[ua] < mesh.owner[ub];
            return mesh.neighbour[ua] < mesh.neighbour[ub];
        });
        for (std::size_t p = 0; p < outPatches.size(); ++p) {
            outPatches[p].start = static_cast<label>(oldOf.size());
            outPatches[p].size = static_cast<label>(outFaces[p].size());
            for (label f : outFaces[p]) oldOf.push_back(f);
        }
        out.faceOffsets.push_back(0);
        out.owner.reserve(oldOf.size());
        for (std::size_t nf = 0; nf < oldOf.size(); ++nf) {
            const label f = oldOf[nf];
            newIndex[static_cast<std::size_t>(f)] = static_cast<label>(nf);
            const label n = mesh.faceSize(f);
            const label r = rotateBy[static_cast<std::size_t>(f)];
            for (label k = 0; k < n; ++k) out.faceVertices.push_back(mesh.face(f)[(k + r) % n]);
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            out.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
            if (f < nInternal) out.neighbour.push_back(mesh.neighbour[static_cast<std::size_t>(f)]);
        }
        out.patches = outPatches;
        extras.patches = outInfos;
        for (io::Zone& z : extras.faceZones)
            for (label& f : z.labels) f = newIndex[static_cast<std::size_t>(f)];

        // Write.
        fs::path outDir;
        std::string location;
        std::string timeName;
        if (overwrite) {
            outDir = pmDir;
            timeName = start.name;
            location = (fs::path("constant") / regionPath / "polyMesh").string();
        } else {
            timeName = io::timeName(start.value + control.deltaT, control);
            outDir = fs::path(caseDir) / timeName / regionPath / "polyMesh";
            location = (fs::path(timeName) / regionPath / "polyMesh").string();
        }
        std::cout << "Writing repatched mesh to " << timeName << "\n";
        io::writePolyMesh(out, outDir.string(), wo, &extras, location);
        if (extras.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (extras.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        if (extras.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        if (overwrite) {
            std::error_code ec;
            fs::remove_all(fs::path(pmDir) / "sets", ec);
        }
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createPatch):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities

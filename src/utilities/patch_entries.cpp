// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/utilities/patch_entries.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "vela/core/tensor.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/coupling.hpp"

namespace vela::utilities {

namespace {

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
    // (OpenFOAM 13's internal patch type, group "internal".)
    static const std::set<std::string> known13 = {"internal", "mapped", "mappedWall", "mappedInternal",
                                                  "mappedExtrudedWall"};
    return known.count(t) > 0 || (io::foundationDialect() && known13.count(t) > 0);
}

std::vector<std::string> readWords(const io::Dictionary& d, const std::string& key);

// OpenFOAM 13's mapped patches (mappedPatchBaseBase/mappedPatchBase/
// mappedInternalPatchBase/mappedExtrudedPatchBase::write).
io::PatchInfo mappedEntry13(const std::string& name, const io::Dictionary& info, const char* utility,
                            const std::string& meshName) {
    io::PatchInfo p;
    p.name = name;
    p.type = info.get<std::string>("type");
    const std::string& t = p.type;
    auto copy = [&](const char* k) {
        if (const io::Entry* e = info.findEntry(k)) p.dict.set(k, e->stream());
    };
    auto either = [&](const char* a, const char* b) -> const io::Entry* {
        if (const io::Entry* e = info.findEntry(a)) return e;
        return info.findEntry(b);
    };
    std::vector<std::string> groups = readWords(info, "inGroups");
    auto addGroup = [&](const std::string& g) {
        if (std::find(groups.begin(), groups.end(), g) == groups.end()) groups.push_back(g);
    };
    if (t == "mappedInternal") {
        addGroup("mappedInternal");
    } else {
        if (t != "mapped") addGroup("wall");
        addGroup("mapped");
    }
    std::string g = "List<word> " + std::to_string(groups.size()) + "(";
    for (std::size_t i = 0; i < groups.size(); ++i) g += (i ? " " : "") + groups[i];
    p.dict.setText("inGroups", g + ")");
    if (t == "mappedInternal") {
        if (const io::Entry* e = either("neighbourRegion", "sampleRegion")) {
            const std::string r = e->stream().empty() ? std::string() : e->stream().front().text;
            if (r != meshName) p.dict.set("neighbourRegion", e->stream());
        }
        std::string mode;
        if (info.found("offsetMode"))
            mode = info.get<std::string>("offsetMode");
        else if (info.found("distance") != info.found("offset"))
            mode = info.found("distance") ? "normal" : "direction";
        else
            io::refuse(utility, "patch " + name + ": mappedInternal needs offsetMode (or one of distance/offset)");
        p.dict.setText("offsetMode", mode);
        if (mode == "normal")
            copy("distance");
        else if (mode == "direction")
            copy("offset");
        return p;
    }
    if (info.found("coupleGroup") || info.found("samePatch") || info.found("reMapAfterMove") ||
        info.found("sampleMode"))
        io::refuse(utility, "patch " + name +
                                ": coupleGroup/samePatch/reMapAfterMove/sampleMode entries of OpenFOAM 13 " + t +
                                " patches are not supported yet");
    if (const io::Entry* e = either("neighbourRegion", "sampleRegion"))
        p.dict.set("neighbourRegion", e->stream());
    else
        p.dict.setText("neighbourRegion", meshName);
    if (const io::Entry* e = either("neighbourPatch", "samplePatch")) p.dict.set("neighbourPatch", e->stream());
    const std::string tt = info.getOrDefault<std::string>(
        "transformType", info.getOrDefault<std::string>("transform", t == "mapped" ? "" : "none"));
    if (!tt.empty()) {
        if (tt != "none")
            io::refuse(utility, "patch " + name + ": transformed OpenFOAM 13 mapped patches are not supported yet");
        p.dict.setText("transformType", "none");
    }
    // mappedPatchBaseBase: moveUpdate when not "always"; mappedPatchBase:
    // the patchToPatch method when given.
    if (info.found("moveUpdate")) {
        const std::string mu = info.get<std::string>("moveUpdate");
        if (mu != "always" && mu != "detect" && mu != "never")
            throw std::runtime_error("patch " + name + ": unknown moveUpdate " + mu);
        if (mu != "always") p.dict.setText("moveUpdate", mu);
    }
    if (info.found("method")) {
        const std::string m = info.get<std::string>("method");
        if (m != "intersection" && m != "inverseDistance" && m != "matching" && m != "nearby" && m != "nearest" &&
            m != "rays")
            throw std::runtime_error("patch " + name + ": unknown patchToPatch method " + m);
        p.dict.setText("method", m);
    }
    if (info.found("matchTolerance") && info.get<double>("matchTolerance") != 1e-4) copy("matchTolerance");
    if (t == "mappedExtrudedWall")
        p.dict.setText("isExtrudedRegion", info.get<bool>("isExtrudedRegion") ? "true" : "false");
    return p;
}
bool cyclicType(const std::string& t) { return t == "cyclic" || t == "cyclicSlip" || t == "nonuniformTransformCyclic"; }
bool amiType(const std::string& t) { return t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicPeriodicAMI"; }

std::vector<std::string> readWords(const io::Dictionary& d, const std::string& key) {
    std::vector<std::string> out;
    if (!d.found(key)) return out;
    for (const io::Token& t : d.lookupStream(key))
        if (t.isWord() || t.type == io::Token::Type::String) {
            // OpenFOAM 13 writes a type before the list: List<word> 1(wall)
            if (t.isWord() && t.text.rfind("List<", 0) == 0) continue;
            out.push_back(t.text);
        }
    return out;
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

// The boundary entry of a new patch from its patchInfo (everything except
// type, nFaces and startFace, in the order OpenFOAM writes it).
io::PatchInfo patchEntry(const std::string& name, const io::Dictionary& info, const char* utility, bool overset,
                         const std::string& meshName) {
    if (io::foundationDialect()) {
        const std::string t = info.get<std::string>("type");
        if (t == "mapped" || t == "mappedWall" || t == "mappedInternal" || t == "mappedExtrudedWall")
            return mappedEntry13(name, info, utility, meshName);
    }
    io::PatchInfo p;
    p.name = name;
    p.type = info.get<std::string>("type");
    const std::string& t = p.type;
    auto copy = [&](const char* k) {
        if (const io::Entry* e = info.findEntry(k)) p.dict.set(k, e->stream());
    };
    if (!knownType(t) && !(overset && t == "overset")) {
        // A generic patch writes its entries back token by token.
        for (const io::Entry* e : info.entries()) {
            const std::string& k = e->keyword();
            if (k == "type" || k == "nFaces" || k == "startFace") continue;
            if (e->isDict()) {
                p.dict.set(k, e->dict());
                continue;
            }
            std::string text;
            for (const io::Token& tok : e->stream()) {
                if (!text.empty()) text += ' ';
                if (tok.isScalar()) {
                    std::ostringstream os;
                    os << tok.scalarValue;
                    text += os.str();
                } else {
                    text += tok.toString();
                }
            }
            io::TokenList one;
            one.push_back(io::Token::makeWord(text, 0));
            p.dict.set(k, std::move(one));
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
    else if (t != "patch" && t != "cyclicPeriodicAMI")  // OpenFOAM adds no group for cyclicPeriodicAMI
        extra = {t};
    for (const std::string& g : extra)
        if (std::find(groups.begin(), groups.end(), g) == groups.end()) groups.push_back(g);
    if (!groups.empty()) {
        // (OpenFOAM 13 writes the word list with its type.)
        std::string s = (io::foundationDialect() ? "List<word> " : "") + std::to_string(groups.size()) + "(";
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
                    io::refuse(utility, "patch " + name + ": rotationAngle on a " + t +
                                            " patch is not supported yet (OpenFOAM v1912 does not "
                                            "write it back consistently)");
                copy("rotationAngle");
            }
        } else if (tr == "translational") {
            copy("separationVector");
        }
        const bool periodicAmi = t == "cyclicPeriodicAMI";
        if ((t == "cyclicAMI" || t == "cyclicACMI" || periodicAmi) && !io::foundationDialect() &&
            io::esiSince(2006)) {
            // cyclicAMIPolyPatch::write (v2006 on): the AMI's entries
            // (AMIInterpolation, advancingFrontAMI, faceAreaWeightAMI).
            // Before v2112 it writes no periodicPatch and no fraction.
            if (!io::esiSince(2112) &&
                (info.found("periodicPatch") || info.getOrDefault<double>("fraction", 0) != 0))
                io::refuse(utility, "patch " + name + ": cyclicAMI periodicPatch or fraction (their " +
                                        "pre-v2112 written form)");
            const std::string method = info.getOrDefault<std::string>(
                "AMIMethod", info.getOrDefault<std::string>("method", "faceAreaWeightAMI"));
            if (method != "faceAreaWeightAMI")
                io::refuse(utility, "patch " + name + ": AMIMethod " + method + " (its v2412 written form)");
            if (!periodicAmi && info.found("periodicPatch"))
                io::refuse(utility, "patch " + name + ": cyclicAMI periodicPatch (its v2412 written form)");
            for (const char* k : {"maxDistance2", "minCosAngle", "triMode", "areaNormalisationMode", "surface",
                                  "createAMIFaces", "scale"})
                if (info.found(k) && !(t == "cyclicACMI" && std::string(k) == "scale"))
                    io::refuse(utility, "patch " + name + ": cyclicAMI " + k + " (its v2412 written form)");
            // (A coupleGroup is written after the neighbour patch.)
            if (info.found("coupleGroup") && !info.found("neighbourPatch"))
                io::refuse(utility, "patch " + name +
                                        ": coupleGroup without neighbourPatch (v2412 finds the "
                                        "neighbour in the group)");
            copy("coupleGroup");
            copy("periodicPatch");
            p.dict.setText("AMIMethod", method);
            // (cyclicACMI and cyclicPeriodicAMI never require a match.)
            if (t == "cyclicACMI" || periodicAmi || !info.getOrDefault<bool>("requireMatch", true))
                p.dict.setText("requireMatch", "0");
            if (info.getOrDefault<bool>("reverseTarget", false)) p.dict.setText("reverseTarget", "1");
            if (info.getOrDefault<double>("lowWeightCorrection", -1) > 0) copy("lowWeightCorrection");
            if (info.getOrDefault<bool>("restartUncoveredSourceFace", true))
                p.dict.setText("restartUncoveredSourceFace", "1");
            // (cyclicAMIPolyPatch writes a non-zero fraction last.)
            if (info.getOrDefault<double>("fraction", 0) != 0) copy("fraction");
            if (t == "cyclicACMI") copy("nonOverlapPatch");
            if (t == "cyclicACMI" && info.found("scale")) {
                // cyclicACMIPolyPatch::write: the scale Function1 (an inline
                // table: "scale table;" and its values in scaleCoeffs, the
                // list one entry per line).
                const io::Entry* e = info.findEntry("scale");
                const io::TokenList toks = e->isStream() ? e->stream() : io::TokenList{};
                if (toks.empty() || !toks[0].isWord() || toks[0].text != "table")
                    io::refuse(utility, "patch " + name +
                                            ": cyclicACMI scale other than an inline table (its "
                                            "v2412 written form)");
                std::vector<double> nums;
                for (std::size_t k = 1; k < toks.size(); ++k) {
                    if (toks[k].isNumber())
                        nums.push_back(toks[k].number());
                    else if (!toks[k].isPunct('(') && !toks[k].isPunct(')'))
                        io::refuse(utility, "patch " + name +
                                                ": cyclicACMI scale table entries (its v2412 "
                                                "written form)");
                }
                if (nums.size() % 2 != 0 || nums.empty())
                    throw std::runtime_error("patch " + name + ": scale table needs (x value) pairs");
                const auto g6 = [](double v) {
                    std::ostringstream os;
                    os.precision(6);
                    os << v;
                    return os.str();
                };
                // (Lines marked \x01 are written unindented.)
                std::string list = "\n\x01" + std::to_string(nums.size() / 2) + "\n\x01(\n";
                for (std::size_t k = 0; k < nums.size(); k += 2)
                    list += "\x01(" + g6(nums[k]) + " " + g6(nums[k + 1]) + ")\n";
                list += "\x01)\n\x01";
                p.dict.setText("scale", "table");
                p.dict.subDictOrAdd("scaleCoeffs").set("values", io::TokenList{io::Token::makeWord(list)});
            }
            if (periodicAmi) {
                // cyclicPeriodicAMIPolyPatch::write: entries off their defaults.
                if (info.getOrDefault<label>("nTransforms", 0) != 0) copy("nTransforms");
                if (info.getOrDefault<label>("nSectors", 0) != 0) copy("nSectors");
                if (info.getOrDefault<label>("maxIter", 36) != 36) copy("maxIter");
            }
        } else if (amiType(t)) {
            if (!io::foundationDialect() && io::esiSince(2006))
                io::refuse(utility, "patch " + name + ": " + t + " (its v2006+ written form)");
            copy("periodicPatch");
            copy("nonOverlapPatch");
            copy("method");
            copy("lowWeightCorrection");
        }
    } else if (t == "mappedPatch" || t == "mappedWall") {
        copy("sampleMode");
        // mappedPatchBase: without a coupleGroup an unset sampleRegion is
        // the mesh's own region; with one, only the entries given.
        const bool group = info.found("coupleGroup");
        // (mappedPatchBase::write in its v2112 to v2412 form.)
        const bool esi24 = !io::foundationDialect() && io::esiSince(2112);
        if (!io::foundationDialect() && io::esiSince(2012) && !esi24 &&
            (!info.getOrDefault<std::string>("sampleWorld", "").empty() ||
             info.getOrDefault<bool>("sampleDatabase", false)))
            io::refuse(utility, "patch " + name + ": sampleWorld or sampleDatabase (their v2012-v2106 written form)");
        // (v2112 on: sampleWorld when not empty.)
        if (esi24 && !info.getOrDefault<std::string>("sampleWorld", "").empty()) copy("sampleWorld");
        if (info.found("sampleRegion"))
            copy("sampleRegion");
        else if (!group)
            p.dict.setText("sampleRegion", "region0");
        copy("samplePatch");
        if (esi24 && info.getOrDefault<bool>("sampleDatabase", false)) {
            if (info.found("sampleDatabasePath"))
                io::refuse(utility, "patch " + name + ": sampleDatabasePath (its v2412 written form)");
            p.dict.setText("sampleDatabase", "true");
        }
        copy("coupleGroup");
        // mappedPatchBase::write: offsetMode and its one entry, unless
        // collocated (uniform zero offset with a nearestPatchFace mode).
        std::string mode;
        if (info.found("offsetMode"))
            mode = info.get<std::string>("offsetMode");
        else if (info.found("offset"))
            mode = "uniform";
        else if (info.found("offsets"))
            mode = "nonuniform";
        const std::string sm = info.getOrDefault<std::string>("sampleMode", "");
        bool zeroOffset = true;
        if (info.found("offset")) {
            const Vec3 o = info.get<Vec3>("offset");
            zeroOffset = o.x == 0 && o.y == 0 && o.z == 0;
        }
        const bool collocated = (mode.empty() || mode == "uniform") && zeroOffset &&
                                (sm == "nearestPatchFace" || sm == "nearestPatchFaceAMI");
        if (!collocated) {
            p.dict.setText("offsetMode", mode.empty() ? std::string("uniform") : mode);
            if (mode == "nonuniform")
                copy("offsets");
            else if (mode == "normal")
                copy("distance");
            else if (info.found("offset"))
                copy("offset");
            else
                p.dict.setText("offset", "(0 0 0)");
        }
        // v2412: the AMI mappedPatchBase makes for nearestPatchFaceAMI
        // writes itself (AMIInterpolation, advancingFrontAMI,
        // faceAreaWeightAMI::write).
        if (esi24 && sm == "nearestPatchFaceAMI") {
            const std::string method = info.getOrDefault<std::string>("AMIMethod", "faceAreaWeightAMI");
            if (method != "faceAreaWeightAMI")
                io::refuse(utility, "patch " + name + ": AMIMethod " + method + " (its v2412 written form)");
            if (info.found("triMode") || info.found("areaNormalisationMode"))
                io::refuse(utility, "patch " + name + ": triMode/areaNormalisationMode (its v2412 written form)");
            const auto num = [](double v) {
                std::string t;
                io::appendScalar(t, v, 6);
                return t;
            };
            p.dict.setText("AMIMethod", method);
            if (!info.getOrDefault<bool>("requireMatch", true)) p.dict.setText("requireMatch", "0");
            if (info.getOrDefault<bool>("flipNormals", false)) p.dict.setText("reverseTarget", "1");
            const double lwc = info.getOrDefault<double>("lowWeightCorrection", -1);
            if (lwc > 0) p.dict.setText("lowWeightCorrection", num(lwc));
            const double md2 = info.getOrDefault<double>("maxDistance2", -1);
            if (md2 != -1) p.dict.setText("maxDistance2", num(md2));
            const double mca = info.getOrDefault<double>("minCosAngle", -1);
            if (mca != -1) p.dict.setText("minCosAngle", num(mca));
            if (info.getOrDefault<bool>("restartUncoveredSourceFace", true))
                p.dict.setText("restartUncoveredSourceFace", "1");
        }
    }
    return p;
}

void orderCyclicHalves(const PolyMesh& mesh, const MeshGeometry& geo, const std::vector<Patch>& patches,
                       const std::vector<io::PatchInfo>& infos, std::vector<std::vector<label>>& faces,
                       std::vector<label>& rotateBy, const std::vector<char>& touched) {
    auto findPatch = [&](const std::string& n) -> label {
        for (std::size_t p = 0; p < patches.size(); ++p)
            if (patches[p].name == n) return static_cast<label>(p);
        return -1;
    };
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
                const scalar ax[3] = {axis.x, axis.y, axis.z};
                const scalar rh[3] = {rhs.x, rhs.y, rhs.z};
                for (int r = 0; r < 3; ++r)
                    for (int col = 0; col < 3; ++col) {
                        scalar s = 0;
                        for (int k = 0; k < 3; ++k) s += A[3 * k + r] * A[3 * k + col];
                        M[3 * r + col] = s + ax[r] * ax[col];
                    }
                scalar bb[3];
                for (int r = 0; r < 3; ++r) {
                    scalar s = 0;
                    for (int k = 0; k < 3; ++k) s += A[3 * k + r] * rh[k];
                    bb[r] = s + ax[r] * dot(axis, g0.centre);
                }
                const Vec3 b{bb[0], bb[1], bb[2]};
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
                    maxEdge = std::max(maxEdge, mag(mesh.points[static_cast<std::size_t>(mesh.face(f)[k])] -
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
}

bool isOrderedCyclicType(const std::string& type) { return cyclicType(type); }

}  // namespace vela::utilities

namespace vela::utilities {

bool oversetLoaded(const io::Dictionary& controlDict) {
    if (!controlDict.found("libs")) return false;
    for (const io::Token& t : controlDict.lookupStream("libs"))
        if (t.isStringOrWord() && t.text.find("overset") != std::string::npos) return true;
    return false;
}

}  // namespace vela::utilities

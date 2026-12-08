// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createBaffles`: OpenFOAM v1912's createBaffles (system/
// createBafflesDict), matched black-box:
//  - each baffle selects internal faces with an orientation (a faceZone and
//    its flipMap, or the faces whose cell-to-cell segment crosses a plate);
//  - every selected face becomes two boundary faces: the master one, on
//    the side the orientation points away from, keeps the face, the slave
//    one is the reversed face (first vertex kept) owned by the other cell;
//  - patchPairs makes the patches <baffle>_master and <baffle>_slave
//    (coupled types get each other as neighbourPatch); `patches` names
//    them. New patches are appended, in the group of the baffle; an
//    existing patch only receives faces;
//  - boundary faces are regrouped by patch, in original face order (a
//    baffle face counts as its internal face);
//  - the selected faces leave every face zone; each baffle gets a face
//    zone of its name with its master (flip 0) and slave (flip 1) faces;
//  - fields: new patches take the baffle's patchFields entry for the field,
//    else their constraint type, else calculated 0; faces added to an
//    existing patch get 0 in its per-face entries.
#include "vela/utilities/create_baffles.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/patch_entries.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "createBaffles";

struct NewPatch {
    std::string name;
    io::Dictionary info;         // patch dictionary (without patchFields)
    io::Dictionary patchFields;  // field name -> patch field dictionary
    std::string baffle;
    bool pair = false;  // from patchPairs: in the baffle's coupleGroup
};

// The patch dictionary and patchFields of a patchPairs / master / slave entry.
void splitPatchDict(const io::Dictionary& d, io::Dictionary& info, io::Dictionary& fields) {
    for (const io::Entry* e : d.entries()) {
        if (e->keyword() == "patchFields" && e->isDict()) {
            fields = e->dict();
        } else if (e->keyword() == "name") {
            continue;
        } else if (e->isDict()) {
            info.set(e->keyword(), e->dict());
        } else {
            info.set(e->keyword(), e->stream());
        }
    }
}

double comp(const Vec3& v, int k) { return k == 0 ? v.x : k == 1 ? v.y : v.z; }

bool coupledType(const std::string& t) {
    return t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicSlip";
}

std::vector<double> constantOf(const io::TokenList& t, int nc) {
    std::size_t i = t.size() > 0 && (t[0].isWord("constant") || t[0].isWord("uniform")) ? 1 : 0;
    std::vector<double> c;
    if (i < t.size() && t[i].isPunct('(')) {
        for (++i; i < t.size() && !t[i].isPunct(')'); ++i)
            if (t[i].isNumber()) c.push_back(t[i].number());
    } else if (i < t.size() && t[i].isNumber()) {
        c.push_back(t[i].number());
    }
    if (static_cast<int>(c.size()) != nc || i + (nc == 1 ? 1 : static_cast<std::size_t>(nc) + 2) != t.size()) c.clear();
    return c;
}

// A patch field as OpenFOAM's createBaffles writes it back (probed type by
// type). `pi`: the cell values next to the patch faces; `size` faces.
void writtenForm(io::PatchFieldData& pd, const std::vector<double>& pi, int nc, label size, bool cyclicOwner,
                 const io::WriteOptions& wo, const std::string& where) {
    io::Dictionary& d = pd.dict;
    const char* ltype = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
    auto has = [&](const char* k) { return d.findEntry(k, false, false) != nullptr; };
    auto setValue = [&](std::vector<double> v) {
        pd.hasValue = true;
        pd.valueUniform = false;
        pd.value = std::move(v);
        d.setText("value", size > 0 ? entryText(pd.value, nc, ltype, wo) : listText(pd.value, nc, ltype, wo));
    };
    auto fill = [&](const std::vector<double>& c) {
        std::vector<double> v;
        for (label i = 0; i < size; ++i) v.insert(v.end(), c.begin(), c.end());
        return v;
    };
    auto entryValues = [&](const char* k) {
        const io::TokenList& t = d.lookupStream(k);
        std::vector<double> c = constantOf(t, nc);
        if (!c.empty()) return fill(c);
        return io::readPatchEntry(d, k, nc, static_cast<std::size_t>(size));
    };
    auto reorder = [&](const std::vector<std::string>& first, const std::vector<std::string>& last,
                       const std::vector<std::string>& drop) {
        io::Dictionary out;
        auto put = [&](const std::string& k) {
            if (const io::Entry* e = d.findEntry(k, false, false)) {
                if (e->isDict())
                    out.set(k, e->dict());
                else
                    out.set(k, e->stream());
            }
        };
        for (const std::string& k : first) put(k);
        for (const io::Entry* e : d.entries()) {
            const std::string& k = e->keyword();
            if (std::find(first.begin(), first.end(), k) != first.end() ||
                std::find(last.begin(), last.end(), k) != last.end() ||
                std::find(drop.begin(), drop.end(), k) != drop.end())
                continue;
            put(k);
        }
        for (const std::string& k : last) put(k);
        d = std::move(out);
    };
    const std::string& t = pd.type;
    if (t == "totalPressure" || t == "uniformTotalPressure" || t == "fanPressure") {
        for (const char* k : {"U", "phi"})
            if (const io::Entry* e = d.findEntry(k, false, false))
                if (e->isStream() && e->stream().size() == 1 && e->stream()[0].isWord(k)) d.remove(k);
        if (!has("rho")) d.setText("rho", "rho");
        if (!has("psi")) d.setText("psi", "none");
        if (!has("gamma")) d.setText("gamma", "1");
        if (!has("value")) setValue(entryValues("p0"));
        std::vector<std::string> last;
        if (t == "fanPressure") {
            last = {"file", "outOfBounds", "direction"};
            pd.valueInPlace = true;
        }
        reorder({"type", "U", "phi", "rho", "psi", "gamma", "p0", "value"}, last, {"readerType", "hasHeaderLine"});
    } else if (t == "prghPressure" || t == "prghTotalPressure") {
        if (!has("value")) setValue(entryValues(t == "prghPressure" ? "p" : "p0"));
    } else if (t == "fixedFluxPressure" || t == "fixedFluxExtrapolatedPressure") {
        d.setText("gradient",
                  size > 0 ? entryText(std::vector<double>(static_cast<std::size_t>(size * nc), 0.0), nc, ltype, wo)
                           : listText({}, nc, ltype, wo));
        setValue(pi);
        reorder({"type", "gradient", "value"}, {}, {});
    } else if (t == "variableHeightFlowRate") {
        if (!has("value")) setValue(pi);
    } else if (t == "mixed") {
        if (!has("value")) {
            const auto ref = entryValues("refValue"), grad = entryValues("refGradient");
            const auto f = io::readPatchEntry(d, "valueFraction", 1, static_cast<std::size_t>(size));
            if (std::any_of(grad.begin(), grad.end(), [](double g) { return g != 0; }))
                io::refuse(kTool, where + ": mixed without a value and with a refGradient");
            std::vector<double> v(pi.size());
            for (std::size_t i = 0; i < v.size(); ++i) {
                const double w = f[i / static_cast<std::size_t>(nc)];
                v[i] = w * ref[i] + (1 - w) * pi[i];
            }
            setValue(v);
        }
    } else if (t == "inletOutlet" || t == "outletInlet") {
        if (!has("value")) setValue(entryValues(t == "inletOutlet" ? "inletValue" : "outletValue"));
    } else if (t == "uniformFixedValue") {
        const std::vector<double> c = constantOf(d.lookupStream("uniformValue"), nc);
        if (c.empty()) io::refuse(kTool, where + ": uniformValue other than a constant");
        setValue(fill(c));
        reorder({"type", "uniformValue", "value"}, {}, {});
    } else if (t == "fixedMean") {
        const io::TokenList& mv = d.lookupStream("meanValue");
        if (mv.size() == 1 && mv[0].isNumber())
            d.set("meanValue", io::TokenList{io::Token::makeWord("constant"), mv[0]});
    } else if (t == "fan") {
        // The owner half writes the jump; the neighbour half only its value.
        pd.valueInPlace = true;
        if (cyclicOwner)
            reorder({"type", "patchType", "jump", "value", "jumpTable"}, {}, {});
        else
            reorder({"type", "patchType", "value"}, {}, {"jump", "jumpTable"});
    }
}

}  // namespace

int runCreateBaffles(const std::vector<std::string>& argv) {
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
                std::cout << "Usage: vela createBaffles [-case <dir>] [-dict <file>] [-region <name>] [-overwrite]\n"
                             "Turn internal faces into boundary faces on two patches (system/createBafflesDict),\n"
                             "as OpenFOAM's createBaffles does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela createBaffles -help)");
            }
        }
        const fs::path root(caseDir);
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        if (dictPath.empty())
            dictPath = (root / "system" / regionPath / "createBafflesDict").string();
        else if (fs::path(dictPath).is_relative())
            dictPath = (root / dictPath).string();
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;  // createBaffles writes points at writePrecision
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        if (!io::listTimes(caseDir).empty()) start = io::startTimeDir(caseDir, control);
        std::cout << "Create time\n\nCreate mesh for time = " << start.name << "\n\n";

        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const label nInternal = mesh.nInternalFaces();
        const bool overset = oversetLoaded(io::readDictionary((root / "system" / "controlDict").string()));

        std::cout << "Reading baffle criteria from createBafflesDict\n\n";
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary(dictPath, po);
        const bool internalOnly = dict.getOrDefault<bool>("internalFacesOnly", false);
        if (internalOnly) std::cout << "Not converting faces on non-coupled patches.\n\n";
        const MeshGeometry geo = computeGeometry(mesh);

        // Patches: the existing ones, then the new ones in creation order.
        std::vector<std::string> patchNames;
        for (const Patch& p : mesh.patches) patchNames.push_back(p.name);
        std::vector<NewPatch> newPatches;
        auto patchIndex = [&](const std::string& n) -> label {
            for (std::size_t p = 0; p < patchNames.size(); ++p)
                if (patchNames[p] == n) return static_cast<label>(p);
            return -1;
        };
        auto addPatch = [&](const std::string& name, const io::Dictionary& info, const io::Dictionary& fields,
                            const std::string& baffle, bool pair) -> label {
            const label existing = patchIndex(name);
            if (existing >= 0) {
                std::cout << "Patch '" << name
                          << "' already exists.  Only moving patch faces - type will remain the same\n";
                return existing;
            }
            patchNames.push_back(name);
            newPatches.push_back({name, info, fields, baffle, pair});
            return static_cast<label>(patchNames.size()) - 1;
        };

        // Selected faces: face -> (master patch, slave patch, flip, baffle).
        struct Baffle {
            std::vector<std::pair<label, label>> pairs;  // (master, slave) patches
            bool flip;
            std::size_t baffle;
        };
        std::map<label, Baffle> baffled;
        std::vector<std::string> baffleNames;
        const io::Dictionary& baffles = dict.subDict("baffles");
        for (const io::Entry* be : baffles.entries()) {
            if (!be->isDict()) continue;
            const std::string& bname = be->keyword();
            const io::Dictionary& bd = be->dict();
            const std::string type = bd.get<std::string>("type");
            std::vector<std::pair<label, bool>> sel;  // face, flip
            if (type == "faceZone") {
                const std::string zn = bd.get<std::string>("zoneName");
                const io::Zone* zone = nullptr;
                for (const io::Zone& z : extras.faceZones)
                    if (z.name == zn) zone = &z;
                // A missing zone selects no faces, as in OpenFOAM.
                for (std::size_t i = 0; zone && i < zone->labels.size(); ++i) {
                    const label f = zone->labels[i];
                    if (f >= nInternal && internalOnly) continue;
                    sel.emplace_back(f, i < zone->flipMap.size() && zone->flipMap[i]);
                }
            } else if (type == "searchableSurface" && bd.get<std::string>("surface") == "plate") {
                // The faces whose owner-to-neighbour centre segment crosses
                // the plate; the master side is the one the plate normal
                // (+ along its zero span) points away from.
                const Vec3 o = bd.get<Vec3>("origin"), span = bd.get<Vec3>("span");
                int ax = -1;
                for (int k = 0; k < 3; ++k)
                    if (comp(span, k) == 0) ax = k;
                if (ax < 0) throw std::runtime_error(dictPath + ": baffle " + bname + ": plate span has no zero");
                for (label f = 0; f < nInternal; ++f) {
                    const Vec3& a = geo.cellCentres[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    const Vec3& b =
                        geo.cellCentres[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
                    const double da = comp(a, ax) - comp(o, ax), db = comp(b, ax) - comp(o, ax);
                    if ((da < 0) == (db < 0) || da == db) continue;
                    const double t = da / (da - db);
                    bool inside = true;
                    for (int k = 0; k < 3; ++k) {
                        if (k == ax) continue;
                        const double x = comp(a, k) + t * (comp(b, k) - comp(a, k));
                        const double lo = std::min(comp(o, k), comp(o, k) + comp(span, k)),
                                     hi = std::max(comp(o, k), comp(o, k) + comp(span, k));
                        if (x < lo || x > hi) inside = false;
                    }
                    if (inside) sel.emplace_back(f, db < da);
                }
            } else {
                io::refuse(kTool, "baffle " + bname + ": selection type " + type +
                                      (type == "searchableSurface" ? " " + bd.get<std::string>("surface") : ""));
            }
            std::sort(sel.begin(), sel.end());
            std::vector<std::pair<label, label>> pairs;
            if (bd.isDict("patchPairs")) {
                io::Dictionary info, fields;
                splitPatchDict(bd.subDict("patchPairs"), info, fields);
                io::Dictionary mi = info, si = info;
                if (coupledType(info.get<std::string>("type"))) {
                    mi.setText("neighbourPatch", bname + "_slave");
                    si.setText("neighbourPatch", bname + "_master");
                }
                if (info.get<std::string>("type") == "mappedWall" || info.get<std::string>("type") == "mappedPatch") {
                    if (!info.findEntry("samplePatch", false, false)) {
                        mi.setText("samplePatch", bname + "_slave");
                        si.setText("samplePatch", bname + "_master");
                    }
                }
                const label m = addPatch(bname + "_master", mi, fields, bname, true);
                pairs.emplace_back(m, addPatch(bname + "_slave", si, fields, bname, true));
            } else {
                // master/slave, then master2/slave2, ...
                const io::Dictionary& pd = bd.subDict("patches");
                for (int k = 1;; ++k) {
                    const std::string suffix = k == 1 ? "" : std::to_string(k);
                    if (!pd.isDict("master" + suffix)) break;
                    const io::Dictionary& md = pd.subDict("master" + suffix);
                    const io::Dictionary& sd = pd.subDict("slave" + suffix);
                    io::Dictionary mi, mf, si, sf;
                    splitPatchDict(md, mi, mf);
                    splitPatchDict(sd, si, sf);
                    const label m = addPatch(md.get<std::string>("name"), mi, mf, bname, false);
                    pairs.emplace_back(m, addPatch(sd.get<std::string>("name"), si, sf, bname, false));
                }
            }
            for (const auto& [f, flip] : sel) {
                if (baffled.count(f)) io::refuse(kTool, "a face in more than one baffle");
                if (f < nInternal && pairs.size() > 1)
                    io::refuse(kTool, "baffle " + bname + ": internal faces with more than one master/slave pair");
                baffled[f] = {pairs, flip, baffleNames.size()};
            }
            std::cout << "Created zone " << bname << " at index " << extras.faceZones.size() + baffleNames.size()
                      << " with " << sel.size() << " faces\n";
            baffleNames.push_back(bname);
        }

        // New boundary faces: per patch, (sort key, face, owner, flipped).
        struct BFace {
            label key;     // order within the patch
            label orig;    // original face
            bool reverse;  // reversed (slave side)
            label owner;
            int baffle;  // baffle index, -1 for an original boundary face
            bool slave;
        };
        std::vector<std::vector<BFace>> byPatch(patchNames.size());
        // A master face keeps its face's place; slave faces and the extra
        // copies of a boundary face (master2, ...) are new faces, after all
        // the others, in face order.
        label added = mesh.nFaces();
        bool movedBoundary = false;
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            for (label k = 0; k < mesh.patches[p].size; ++k) {
                const label f = mesh.patches[p].start + k;
                if (baffled.count(f)) continue;
                byPatch[p].push_back({f, f, false, mesh.owner[static_cast<std::size_t>(f)], -1, false});
            }
        for (const auto& [f, b] : baffled) {
            const label o = mesh.owner[static_cast<std::size_t>(f)];
            const int bi = static_cast<int>(b.baffle);
            if (f >= nInternal) {
                // A boundary face goes to every master patch.
                movedBoundary = true;
                for (std::size_t k = 0; k < b.pairs.size(); ++k)
                    byPatch[static_cast<std::size_t>(b.pairs[k].first)].push_back(
                        {k == 0 ? f : added++, f, false, o, bi, false});
                continue;
            }
            const label n = mesh.neighbour[static_cast<std::size_t>(f)];
            byPatch[static_cast<std::size_t>(b.pairs[0].first)].push_back({f, f, b.flip, b.flip ? n : o, bi, false});
            byPatch[static_cast<std::size_t>(b.pairs[0].second)].push_back(
                {added++, f, !b.flip, b.flip ? o : n, bi, true});
        }
        for (auto& v : byPatch)
            std::stable_sort(v.begin(), v.end(), [](const BFace& a, const BFace& b) { return a.key < b.key; });
        std::cout << "Converted " << baffled.size() << " faces into boundary faces\n";

        PolyMesh out;
        out.points = mesh.points;
        out.nCells = mesh.nCells;
        out.faceOffsets.push_back(0);
        std::vector<label> newInternal(static_cast<std::size_t>(nInternal), -1);
        auto pushFace = [&](label f, bool reverse) {
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            out.faceVertices.push_back(v[0]);
            for (label k = 1; k < n; ++k) out.faceVertices.push_back(v[reverse ? n - k : k]);
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
        };
        for (label f = 0; f < nInternal; ++f) {
            if (baffled.count(f)) continue;
            newInternal[static_cast<std::size_t>(f)] = static_cast<label>(out.owner.size());
            pushFace(f, false);
            out.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
            out.neighbour.push_back(mesh.neighbour[static_cast<std::size_t>(f)]);
        }
        std::vector<io::PatchInfo> infos = extras.patches;
        std::vector<std::vector<std::pair<label, bool>>> baffleZone(baffleNames.size());  // new face, slave
        std::vector<label> newBoundary(static_cast<std::size_t>(mesh.nFaces()), -1);
        for (std::size_t p = 0; p < patchNames.size(); ++p) {
            Patch np;
            np.name = patchNames[p];
            if (p < mesh.patches.size()) {
                np = mesh.patches[p];
            } else {
                const NewPatch& nw = newPatches[p - mesh.patches.size()];
                np.type = nw.info.get<std::string>("type");
                io::PatchInfo info = patchEntry(nw.name, nw.info, kTool, overset);
                // Groups: the type's, then the baffle's.
                std::vector<std::string> groups;
                if (const io::Entry* g = info.dict.findEntry("inGroups", false, false))
                    for (const io::Token& t : g->stream())
                        if (t.isWord()) groups.push_back(t.text);
                if (std::find(groups.begin(), groups.end(), nw.baffle) == groups.end()) groups.push_back(nw.baffle);
                std::string g = std::to_string(groups.size()) + "(";
                for (std::size_t k = 0; k < groups.size(); ++k) g += (k ? " " : "") + groups[k];
                info.dict.setText("inGroups", g + ")");
                info.groups = groups;
                // patchPairs patches are in the baffle's coupleGroup, which
                // coupled patches write.
                if (nw.pair && coupledType(np.type)) info.dict.setText("coupleGroup", nw.baffle);
                infos.push_back(info);
            }
            np.start = static_cast<label>(out.owner.size());
            for (const BFace& bf : byPatch[p]) {
                if (bf.baffle >= 0)
                    baffleZone[static_cast<std::size_t>(bf.baffle)].emplace_back(static_cast<label>(out.owner.size()),
                                                                                 bf.slave);
                else
                    newBoundary[static_cast<std::size_t>(bf.orig)] = static_cast<label>(out.owner.size());
                pushFace(bf.orig, bf.reverse);
                out.owner.push_back(bf.owner);
            }
            np.size = static_cast<label>(out.owner.size()) - np.start;
            out.patches.push_back(np);
        }
        io::MeshExtras ox = extras;
        ox.patches = infos;
        for (io::Zone& z : ox.faceZones) {
            io::Zone nz{z.name, z.type, {}, {}};
            for (std::size_t i = 0; i < z.labels.size(); ++i) {
                const label f = z.labels[i];
                const label nf =
                    f < nInternal ? newInternal[static_cast<std::size_t>(f)] : newBoundary[static_cast<std::size_t>(f)];
                if (nf < 0) continue;
                nz.labels.push_back(nf);
                nz.flipMap.push_back(i < z.flipMap.size() && z.flipMap[i]);
            }
            z = nz;
        }
        for (std::size_t b = 0; b < baffleNames.size(); ++b) {
            auto& v = baffleZone[b];
            std::sort(v.begin(), v.end());
            io::Zone z{baffleNames[b], "faceZone", {}, {}};
            for (const auto& [f, s] : v) {
                z.labels.push_back(f);
                z.flipMap.push_back(s);
            }
            // A zone of the baffle's name is replaced in place.
            auto it = std::find_if(ox.faceZones.begin(), ox.faceZones.end(),
                                   [&](const io::Zone& zz) { return zz.name == z.name; });
            if (it != ox.faceZones.end())
                *it = z;
            else
                ox.faceZones.push_back(z);
        }

        // Fields of the start time.
        const fs::path tdir = root / start.name / regionPath;
        std::vector<std::pair<std::string, io::FieldData>> fields;
        std::vector<label> sizes;
        for (const auto& patch : mesh.patches) sizes.push_back(patch.size);
        std::error_code ec;
        if (fs::is_directory(tdir, ec)) {
            for (const auto& [name, cls] : fieldsIn(tdir)) {
                if (kindOf(cls) != FieldKind::vol)
                    io::refuse(kTool, (tdir / name).string() + ": " + cls + " (only volume fields yet)");
                std::cout << "Reading " << cls << ": " << name << "\n";
                const std::string path = (tdir / name).string();
                const io::FieldData f = io::readField(path, &extras.patches, &sizes, mesh.nCells);
                const int nc = f.nComponents;
                const char* ltype = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
                const std::vector<double> internal = f.internalValues(static_cast<std::size_t>(mesh.nCells));
                io::FieldData o = f;
                o.patches.clear();
                for (std::size_t p = 0; p < patchNames.size(); ++p) {
                    const Patch& np = out.patches[p];
                    // Cell values next to the faces, and whether a cyclic
                    // patch is the owner half.
                    std::vector<double> pi;
                    for (label i = 0; i < np.size; ++i) {
                        const label c = out.owner[static_cast<std::size_t>(np.start + i)];
                        for (int k = 0; k < nc; ++k) pi.push_back(internal[static_cast<std::size_t>(c * nc + k)]);
                    }
                    io::PatchFieldData pd;
                    pd.name = np.name;
                    if (p < mesh.patches.size()) {
                        pd = f.patches[p];
                        // As OpenFOAM reads it (values it constructs on the
                        // original faces), before faces come or go.
                        {
                            std::vector<double> piOrig;
                            for (label i = 0; i < mesh.patches[p].size; ++i) {
                                const label c = mesh.owner[static_cast<std::size_t>(mesh.patches[p].start + i)];
                                for (int k = 0; k < nc; ++k)
                                    piOrig.push_back(internal[static_cast<std::size_t>(c * nc + k)]);
                            }
                            writtenForm(pd, piOrig, nc, mesh.patches[p].size, true, wo, path + ": patch " + np.name);
                        }
                        const io::Dictionary srcDict = pd.dict;
                        const bool grew = static_cast<label>(byPatch[p].size()) != mesh.patches[p].size ||
                                          std::any_of(byPatch[p].begin(), byPatch[p].end(),
                                                      [](const BFace& bf) { return bf.baffle >= 0; });
                        if (grew) {
                            // Faces added to an existing patch take their
                            // cell's value; other uniform entries stay as
                            // they are.
                            const bool added = std::any_of(byPatch[p].begin(), byPatch[p].end(),
                                                           [](const BFace& bf) { return bf.baffle >= 0; });
                            for (const io::Entry* e : srcDict.entries()) {
                                if (e->isDict()) continue;
                                const io::TokenList& t = e->stream();
                                const bool isValue = e->keyword() == "value";
                                if (t.empty() || !(t[0].isWord("nonuniform") || (isValue && t[0].isWord("uniform"))))
                                    continue;
                                int enc = nc;
                                if (t[0].isWord("nonuniform") && t.size() > 1) enc = listComponents(t[1]);
                                if (enc == 0 || (!isValue && added))
                                    io::refuse(kTool, path + ": patch " + np.name + ": nonuniform " + e->keyword() +
                                                          " on a patch that receives baffle faces");
                                const std::vector<double> full = io::readPatchEntry(
                                    srcDict, e->keyword(), enc, static_cast<std::size_t>(mesh.patches[p].size));
                                std::vector<double> v;
                                for (std::size_t i = 0; i < byPatch[p].size(); ++i) {
                                    const BFace& bf = byPatch[p][i];
                                    const label li = bf.baffle >= 0 ? -1 : bf.orig - mesh.patches[p].start;
                                    for (int k = 0; k < enc; ++k)
                                        v.push_back(
                                            li < 0 ? pi[i * static_cast<std::size_t>(nc) + static_cast<std::size_t>(k)]
                                                   : full[static_cast<std::size_t>(li * enc + k)]);
                                }
                                const char* et = enc == 1   ? "scalar"
                                                 : enc == 3 ? "vector"
                                                 : enc == 6 ? "symmTensor"
                                                            : "tensor";
                                pd.dict.setText(e->keyword(),
                                                v.empty() ? listText(v, enc, et, wo) : entryText(v, enc, et, wo));
                                if (isValue) {
                                    pd.value = v;
                                    pd.valueUniform = false;
                                }
                            }
                        }
                    } else {
                        const NewPatch& nw = newPatches[p - mesh.patches.size()];
                        if (nw.patchFields.isDict(name)) {
                            pd.dict = nw.patchFields.subDict(name);
                            pd.type = pd.dict.get<std::string>("type");
                            if (nw.pair && pd.type.size() > 12 &&
                                pd.type.compare(pd.type.size() - 12, 12, "WallFunction") == 0 &&
                                !pd.dict.findEntry("coupleGroup", false, false)) {
                                // Wall functions write the coupleGroup createBaffles gives them.
                                io::Dictionary dd;
                                for (const io::Entry* e : pd.dict.entries()) {
                                    if (e->keyword() == "value") dd.setText("coupleGroup", nw.baffle);
                                    if (e->isDict())
                                        dd.set(e->keyword(), e->dict());
                                    else
                                        dd.set(e->keyword(), e->stream());
                                }
                                if (!dd.findEntry("coupleGroup", false, false)) dd.setText("coupleGroup", nw.baffle);
                                pd.dict = std::move(dd);
                            }
                            pd.hasValue = pd.dict.findEntry("value", false, false) != nullptr;
                            if (pd.hasValue) {
                                pd.value = io::readPatchEntry(pd.dict, "value", nc, static_cast<std::size_t>(np.size));
                                pd.valueUniform = false;
                            }
                        } else if (io::isConstraintPatchType(np.type)) {
                            pd.type = np.type;
                            pd.dict.setText("type", np.type);
                        } else {
                            pd.type = "calculated";
                            pd.dict.setText("type", "calculated");
                            pd.hasValue = true;
                            pd.valueUniform = false;
                            pd.value.assign(static_cast<std::size_t>(np.size * nc), 0.0);
                            pd.dict.setText("value", np.size > 0 ? entryText(pd.value, nc, ltype, wo)
                                                                 : listText(pd.value, nc, ltype, wo));
                        }
                    }
                    bool owner = true;
                    if (const io::Entry* e = infos[p].dict.findEntry("neighbourPatch", false, false))
                        if (e->isStream() && !e->stream().empty())
                            for (std::size_t q = 0; q < patchNames.size(); ++q)
                                if (patchNames[q] == e->stream()[0].text) owner = p < q;
                    writtenForm(pd, pi, nc, np.size, owner, wo, path + ": patch " + np.name);
                    o.patches.push_back(std::move(pd));
                }
                fields.emplace_back(name, std::move(o));
            }
        }

        // After converting boundary faces, patches left without faces go.
        if (movedBoundary) {
            std::cout << "\nRemoving zero-sized patches:\n";
            std::vector<char> keep;
            for (const Patch& p : out.patches) keep.push_back(p.size > 0);
            auto filter = [&](auto& v) {
                std::size_t j = 0;
                for (std::size_t i = 0; i < v.size(); ++i)
                    if (keep[i]) {
                        if (i != j) v[j] = std::move(v[i]);
                        ++j;
                    }
                v.resize(j);
            };
            for (std::size_t i = 0; i < out.patches.size(); ++i)
                if (!keep[i])
                    std::cout << "    " << out.patches[i].name << " type " << out.patches[i].type << " at position "
                              << i << "\n";
            filter(out.patches);
            filter(ox.patches);
            for (auto& [name, f] : fields) filter(f.patches);
        }

        // Write.
        fs::path outDir;
        std::string location, timeName;
        if (overwrite) {
            outDir = pmDir;
            timeName = start.name;
            location = (fs::path("constant") / regionPath / "polyMesh").string();
        } else {
            timeName = io::timeName(start.value + control.deltaT, control);
            outDir = root / timeName / regionPath / "polyMesh";
            location = (fs::path(timeName) / regionPath / "polyMesh").string();
        }
        std::cout << "Writing mesh to " << timeName << "\n";
        io::writePolyMesh(out, outDir.string(), wo, &ox, location);
        if (ox.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (ox.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        if (ox.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        if (overwrite) fs::remove_all(fs::path(pmDir) / "sets", ec);
        const fs::path fdir = root / timeName / regionPath;
        fs::create_directories(fdir, ec);
        for (const auto& [name, f] : fields)
            io::writeField((fdir / name).string(), f, (fs::path(timeName) / regionPath).string(), wo);
        std::cout << "End\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createBaffles):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities

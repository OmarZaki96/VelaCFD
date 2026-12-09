// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Adaptive mesh refinement of the incompressible transient solvers
// (pimpleFoam and interFoam with a dynamicRefineFvMesh), following
// OpenFOAM v1912:
//
//  - at the start of every refineInterval-th time step (after the time
//    increment) the refinement field selects cells to split into 8 and
//    split cells to merge back (vela/mesh/dynamic_refinement.hpp);
//  - the fields are mapped to the new mesh as v1912's mapPolyMesh does:
//    new cells copy their parent, merged cells take the volume-weighted
//    mean of their children; a face split by a refinement copies its
//    parent face's value (the whole flux, no flip), a merged face takes the
//    mean of its parts, and a new face inside a refined cell takes the mean
//    over the other faces of its two cells (fluxes: of the flux velocities
//    phi Sf/|Sf|^2, dotted with its own Sf);
//  - the solver is rebuilt on the new mesh from the mapped fields (served
//    through an io::CaseOverlay) and continues the time step: with
//    correctPhi (the default), phi becomes the flux of the mapped Uf, made
//    divergence free by CorrectPhi.
//  Between changes the mesh is static, but as a dynamic mesh the pressure
//  equation's flux correction uses Uf's old time level.
#include <unistd.h>

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <optional>
#include <ostream>
#include <random>
#include <sstream>
#include <type_traits>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/dynamic_refinement.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/refined_base_mesh.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/incompressible.hpp"

namespace fs = std::filesystem;

namespace vela::solvers {

struct MeshRefinement {
    std::unique_ptr<io::Dictionary> dict;
    DynamicRefinementControls controls;
    std::unique_ptr<DynamicRefinement> engine;
    std::string snapshotDir;   // the rebuilt solvers' fields
    bool meshWritten = false;  // the current mesh is written
    // Values OpenFOAM computes once on the starting mesh (interfaceProperties'
    // deltaN), kept for the rebuilt solvers.
    std::map<std::string, scalar> startValues;
    MeshRefinement() = default;
    MeshRefinement(const MeshRefinement&) = delete;
    MeshRefinement& operator=(const MeshRefinement&) = delete;
    ~MeshRefinement() {
        if (snapshotDir.empty()) return;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(snapshotDir, ec)) fs::remove(e.path(), ec);
        fs::remove(snapshotDir, ec);
    }
};

namespace {

// The refinement a solver built from an overlay continues with.
std::shared_ptr<MeshRefinement>& carriedRefinement() {
    static std::shared_ptr<MeshRefinement> r;
    return r;
}

// ---- field mapping ----------------------------------------------------------------

// Number of components of a "List<type>" token.
int listComponents(const std::string& t) {
    if (t.find("List<scalar>") != std::string::npos) return 1;
    if (t.find("List<vector>") != std::string::npos) return 3;
    if (t.find("List<symmTensor>") != std::string::npos) return 6;
    if (t.find("List<sphericalTensor>") != std::string::npos) return 1;
    if (t.find("List<tensor>") != std::string::npos) return 9;
    return 0;
}

std::string listText(const std::vector<double>& v, int n) {
    const char* type = n == 1 ? "scalar" : n == 3 ? "vector" : n == 6 ? "symmTensor" : "tensor";
    std::ostringstream os;
    os.precision(17);
    os << "nonuniform List<" << type << "> " << v.size() / static_cast<std::size_t>(n) << " (";
    for (std::size_t i = 0; i < v.size(); i += static_cast<std::size_t>(n)) {
        if (n == 1) {
            os << v[i] << " ";
        } else {
            os << "(";
            for (int c = 0; c < n; ++c) os << (c ? " " : "") << v[i + static_cast<std::size_t>(c)];
            os << ") ";
        }
    }
    os << ")";
    return os.str();
}

// One topology change: the meshes before and after and the map.
struct MeshChange {
    const PolyMesh* oldMesh;
    const PolyMesh* newMesh;
    const HexRefinementMap* map;
};

// Per new boundary face of patch `pi`, the old boundary faces (patch-local
// indices of the same patch) whose mean it takes (one for a copy).
std::vector<std::vector<label>> patchSources(const MeshChange& ch, std::size_t pi) {
    const Patch& np = ch.newMesh->patches[pi];
    const Patch& op = ch.oldMesh->patches[pi];
    std::vector<std::vector<label>> out(static_cast<std::size_t>(np.size));
    for (label k = 0; k < np.size; ++k) {
        const label f = np.start + k;
        if (ch.map->faceKind[f] == HexRefinementMap::FaceKind::merged) {
            for (label g : ch.map->faceSources[f]) out[k].push_back(g - op.start);
        } else {
            out[k].push_back(ch.map->faceMap[f] - op.start);
        }
    }
    return out;
}

std::vector<double> meanOf(const std::vector<double>& old, const std::vector<std::vector<label>>& src, int n) {
    std::vector<double> out(src.size() * static_cast<std::size_t>(n), 0.0);
    for (std::size_t i = 0; i < src.size(); ++i) {
        for (int c = 0; c < n; ++c) {
            double s = 0;
            for (label j : src[i]) s += old[static_cast<std::size_t>(j) * n + c];
            out[i * n + c] = s / static_cast<double>(src[i].size());
        }
    }
    return out;
}

// Maps the non-uniform entries of a patch dictionary (refValue, gradient, ...).
void mapPatchDict(io::Dictionary& d, const std::vector<std::vector<label>>& src, std::size_t oldSize) {
    for (const io::Entry* e : d.entries()) {
        if (!e->isStream() || e->keyword() == "value") continue;
        const io::TokenList& t = e->stream();
        if (t.empty() || !t[0].isWord("nonuniform") || t.size() < 2) continue;
        const int n =
            t[1].compound ? (t[1].compound->isLabel ? 0 : t[1].compound->nComponents) : listComponents(t[1].text);
        if (n == 0) continue;
        const std::vector<double> old = io::readPatchEntry(d, e->keyword(), n, oldSize);
        d.setText(e->keyword(), listText(meanOf(old, src, n), n));
    }
}

template <class T>
void fillBoundaryValues(const fv::VolField<T>& field, io::FieldData& d) {
    if (d.className.rfind("vol", 0) != 0) return;
    const std::vector<T> b = field.boundaryToHost();
    for (label i = 0; i < field.nPatches() && static_cast<std::size_t>(i) < d.patches.size(); ++i) {
        io::PatchFieldData& pd = d.patches[static_cast<std::size_t>(i)];
        const fv::PatchField<T>& pf = field.patchField(i);
        if (pd.hasValue || pf.isEmpty() || pf.coupled()) continue;
        pd.hasValue = true;
        pd.valueUniform = false;
        pd.value.clear();
        for (label k = 0; k < pf.size(); ++k) {
            if constexpr (std::is_same_v<T, scalar>) {
                pd.value.push_back(static_cast<double>(b[pf.boundaryStart() + k]));
            } else {
                const Vec3& v = b[pf.boundaryStart() + k];
                pd.value.insert(pd.value.end(), {double(v.x), double(v.y), double(v.z)});
            }
        }
    }
}

void mapField(io::FieldData& f, const MeshChange& ch, const std::vector<scalar>& oldVolumes,
              const MeshGeometry* newGeometry) {
    const int n = f.nComponents;
    const PolyMesh& om = *ch.oldMesh;
    const PolyMesh& nm = *ch.newMesh;
    const HexRefinementMap& map = *ch.map;
    const bool vol = f.className.rfind("vol", 0) == 0;
    const bool surface = f.className.rfind("surface", 0) == 0;
    if (!vol && !surface) throw std::runtime_error("adaptive refinement: cannot map field " + f.name);
    std::vector<std::vector<std::vector<label>>> bsrc(nm.patches.size());
    for (std::size_t pi = 0; pi < nm.patches.size(); ++pi) bsrc[pi] = patchSources(ch, pi);

    if (vol) {
        if (!f.internalUniform) {
            std::vector<double> out(map.cellMap.size() * static_cast<std::size_t>(n));
            for (std::size_t c = 0; c < map.cellMap.size(); ++c) {
                for (int k = 0; k < n; ++k) {
                    if (map.cellMap[c] >= 0) {
                        out[c * n + k] = f.internal[static_cast<std::size_t>(map.cellMap[c]) * n + k];
                    } else {
                        double s = 0, v = 0;
                        for (label o : map.cellSources[c]) {
                            s += oldVolumes[o] * f.internal[static_cast<std::size_t>(o) * n + k];
                            v += oldVolumes[o];
                        }
                        out[c * n + k] = s / v;
                    }
                }
            }
            f.internal = std::move(out);
        }
    } else {
        // All face values of the old mesh: internal, then the patches.
        const label nOldF = om.nFaces(), nOldI = om.nInternalFaces();
        std::vector<double> oldAll(static_cast<std::size_t>(nOldF) * n, 0.0);
        const std::vector<double> oi = f.internalValues(static_cast<std::size_t>(nOldI));
        std::copy(oi.begin(), oi.end(), oldAll.begin());
        for (std::size_t pi = 0; pi < om.patches.size() && pi < f.patches.size(); ++pi) {
            const Patch& p = om.patches[pi];
            const std::vector<double> pv = f.patchValues(pi, static_cast<std::size_t>(p.size));
            if (pv.empty()) continue;
            std::copy(pv.begin(), pv.end(), oldAll.begin() + static_cast<std::ptrdiff_t>(p.start) * n);
        }
        const label nF = nm.nFaces(), nI = nm.nInternalFaces();
        std::vector<double> all(static_cast<std::size_t>(nF) * n, 0.0);
        for (label fi = 0; fi < nF; ++fi) {
            const auto kind = map.faceKind[fi];
            for (int k = 0; k < n; ++k) {
                if (kind == HexRefinementMap::FaceKind::copy) {
                    all[fi * n + k] = oldAll[static_cast<std::size_t>(map.faceMap[fi]) * n + k];
                } else if (kind == HexRefinementMap::FaceKind::merged) {
                    double s = 0;
                    for (label g : map.faceSources[fi]) s += oldAll[static_cast<std::size_t>(g) * n + k];
                    all[fi * n + k] = s / static_cast<double>(map.faceSources[fi].size());
                }
            }
        }
        for (label fi = 0; fi < nF; ++fi) {
            if (map.faceKind[fi] != HexRefinementMap::FaceKind::newInternal) continue;
            const auto& src = map.faceSources[fi];
            if (n == 1) {
                // A flux: of the mean flux velocity of the source faces.
                Vec3 u{};
                for (label g : src) {
                    const Vec3& Sg = newGeometry->faceAreas[g];
                    u += (static_cast<scalar>(all[g]) / dot(Sg, Sg)) * Sg;
                }
                u /= static_cast<scalar>(src.size());
                all[fi] = dot(newGeometry->faceAreas[fi], u);
            } else {
                for (int k = 0; k < n; ++k) {
                    double s = 0;
                    for (label g : src) s += all[static_cast<std::size_t>(g) * n + k];
                    all[fi * n + k] = s / static_cast<double>(src.size());
                }
            }
        }
        if (!f.internalUniform) f.internal.assign(all.begin(), all.begin() + static_cast<std::ptrdiff_t>(nI) * n);
        for (std::size_t pi = 0; pi < nm.patches.size() && pi < f.patches.size(); ++pi) {
            io::PatchFieldData& pd = f.patches[pi];
            if (!pd.hasValue || pd.valueUniform) continue;
            const Patch& p = nm.patches[pi];
            pd.value.assign(all.begin() + static_cast<std::ptrdiff_t>(p.start) * n,
                            all.begin() + static_cast<std::ptrdiff_t>(p.start + p.size) * n);
        }
        // Other patch entries map like volume fields' (below).
    }
    for (std::size_t pi = 0; pi < nm.patches.size() && pi < f.patches.size(); ++pi) {
        io::PatchFieldData& pd = f.patches[pi];
        const std::size_t oldSize = static_cast<std::size_t>(om.patches[pi].size);
        if (vol && pd.hasValue && !pd.valueUniform) pd.value = meanOf(pd.value, bsrc[pi], n);
        (void)oldSize;
        mapPatchDict(pd.dict, bsrc[pi], oldSize);
    }
}

}  // namespace

// ---- set-up -------------------------------------------------------------------------

void IncompressibleSolver::createRefinement() {
    if (io::caseOverlay()) {
        refinement_ = carriedRefinement();
        return;
    }
    const std::string file = case_.dir() + "/constant/dynamicMeshDict";
    if (!io::fileExists(file)) return;
    io::ParseOptions po;
    po.caseDir = case_.dir();
    auto dict = std::make_unique<io::Dictionary>(io::readDictionary(file, po));
    std::string type = "staticFvMesh";
    if (const io::Entry* e = dict->findEntry("dynamicFvMesh"); e && e->isStream() && e->stream().size() == 1)
        type = e->stream()[0].text;
    if (type != "dynamicRefineFvMesh") return;
    io::notices().watch(*dict, "constant/dynamicMeshDict");
    dict->findEntry("dynamicFvMesh");
    auto r = std::make_shared<MeshRefinement>();
    const io::Dictionary* sub = dict->findDict("dynamicRefineFvMeshCoeffs");
    const io::Dictionary& d = sub ? *sub : *dict;
    DynamicRefinementControls& c = r->controls;
    c.refineInterval = d.get<label>("refineInterval");
    c.field = d.get<std::string>("field");
    c.lowerRefineLevel = d.get<scalar>("lowerRefineLevel");
    c.upperRefineLevel = d.get<scalar>("upperRefineLevel");
    c.unrefineLevel = d.getOrDefault<scalar>("unrefineLevel", std::numeric_limits<scalar>::max());
    c.nBufferLayers = d.get<label>("nBufferLayers");
    c.maxRefinement = d.get<label>("maxRefinement");
    c.maxCells = d.get<label>("maxCells");
    c.dumpLevel = d.getOrDefault<bool>("dumpLevel", false);
    if (const io::Entry* e = d.findEntry("correctFluxes")) {
        // ((phi none) (nHatf none) ...)
        const io::TokenList& t = e->stream();
        std::vector<std::string> words;
        for (const auto& tok : t) {
            if (tok.isStringOrWord()) words.push_back(tok.text);
        }
        for (std::size_t i = 0; i + 1 < words.size(); i += 2) c.correctFluxes.emplace_back(words[i], words[i + 1]);
        for (const auto& [phiName, UName] : c.correctFluxes) {
            // OpenFOAM v1912 writes NaN into such a flux at the first
            // refinement (and stops there with FOAM_SIGFPE), so there is no
            // reference to follow.
            if (UName != "none")
                io::refuse("dynamicMesh", "dynamicRefineFvMesh correctFluxes (" + phiName + " " + UName +
                                              "): only 'none' is supported (OpenFOAM v1912 maps NaN into the "
                                              "flux otherwise)");
        }
    }
    if (c.maxRefinement <= 0) throw std::runtime_error("dynamicRefineFvMesh: maxRefinement must be positive");
    if (parallel::active()) io::refuse("dynamicMesh", "dynamicRefineFvMesh in a decomposed run is not supported yet");
    for (const Patch& p : polyMesh_->patches) {
        // A 2-D (empty) or axisymmetric (wedge) mesh is refined in 3-D, as
        // OpenFOAM v1912 does: the empty and wedge patches stay planar, with
        // more faces and cell layers (the prisms on a wedge axis are
        // protected).
        // OpenFOAM v1912 stops with a floating-point exception when it
        // maps the fluxes of a refined cyclicACMI patch, so there is no
        // reference to follow.
        if (p.type == "cyclicACMI")
            io::refuse("dynamicMesh", "dynamicRefineFvMesh with cyclicACMI patches is not supported "
                                      "(OpenFOAM v1912 fails mapping their fluxes)");
        if (p.type == "processor" || p.type == "processorCyclic")
            io::refuse("dynamicMesh", "dynamicRefineFvMesh with " + p.type + " patches is not supported yet");
    }
    const std::string timeMesh = case_.dataDir() + "/" + startTimeName_ + "/polyMesh";
    const bool restart = io::fileExists(timeMesh + "/faces");
    if (restart && !io::fileExists(timeMesh + "/pointLevel"))
        io::refuse("dynamicMesh", "restarting dynamicRefineFvMesh from " + startTimeName_ +
                                      "/polyMesh without its pointLevel is not supported");
    // A refined constant/polyMesh (refineHexMesh, or a refined mesh copied
    // there): OpenFOAM reads its levels and refinementHistory and can undo
    // that refinement too. The engine starts from the level-0 mesh rebuilt
    // from them and replays the refinement onto constant/polyMesh.
    const std::string constMesh = case_.dir() + "/constant/polyMesh";
    std::optional<PolyMesh> baseMesh;
    std::vector<label> constPointLevel;
    if (io::fileExists(constMesh + "/cellLevel")) {
        if (!io::fileExists(constMesh + "/pointLevel") || !io::fileExists(constMesh + "/refinementHistory"))
            io::refuse("dynamicMesh", "dynamicRefineFvMesh starting from a refined constant/polyMesh needs its "
                                      "pointLevel and refinementHistory");
        for (const Patch& p : polyMesh_->patches)
            if (p.type.rfind("cyclic", 0) == 0)
                io::refuse("dynamicMesh", "dynamicRefineFvMesh starting from a refined constant/polyMesh with "
                                          "coupled patches is not supported yet");
        try {
            const PolyMesh constant = restart ? io::readPolyMesh(constMesh) : PolyMesh{};
            const PolyMesh& refined = restart ? constant : *polyMesh_;
            constPointLevel = io::readSetLabels(constMesh + "/pointLevel");
            std::vector<label> splitParent, visibleCells;
            readRefinementHistory(constMesh + "/refinementHistory", splitParent, visibleCells);
            baseMesh = refinedBaseMesh(refined, constPointLevel, splitParent, visibleCells);
        } catch (const std::runtime_error& e) {
            io::refuse("dynamicMesh", std::string("dynamicRefineFvMesh: refined constant/polyMesh: ") + e.what());
        }
    }
    try {
        r->engine = std::make_unique<DynamicRefinement>(baseMesh ? *baseMesh : *polyMesh_, c);
        if (baseMesh && !restart) r->engine->hex().restore(*polyMesh_, constPointLevel);
    } catch (const std::runtime_error& e) {
        io::refuse("dynamicMesh", std::string("dynamicRefineFvMesh: ") + e.what());
    }
    if (const label np = r->engine->hex().nProtected(); np > 0) {
        // As OpenFOAM: the cells that are not hexahedra are never refined,
        // listed in constant/polyMesh/sets/protectedCells.
        log_ << "Detected " << np
             << " cells that are protected from refinement. Writing these to cellSet protectedCells.\n";
        if (parallel::master()) {
            const std::string dir = case_.dir() + "/constant/polyMesh/sets";
            fs::create_directories(dir);
            std::ofstream os(dir + "/protectedCells");
            io::WriteOptions ascii = case_.control().writeOptions();
            ascii.binary = false;
            os << io::fileHeader("cellSet", "constant/polyMesh/sets", "protectedCells", ascii);
            os << np << "\n(\n";
            for (label ci = 0; ci < polyMesh_->nCells; ++ci) {
                if (r->engine->hex().isProtected(ci)) os << ci << "\n";
            }
            os << ")\n" << io::fileFooter();
        }
    }
    if (restart) {
        // A restart from a refined mesh: OpenFOAM reads <time>/polyMesh (and
        // its refinement levels) and continues refining and unrefining it.
        // The engine replays the refinement of the starting mesh
        // (constant/polyMesh) and takes over the written mesh's numbering;
        // the solver then runs on the written mesh.
        auto overlay = std::make_shared<io::CaseOverlay>();
        overlay->time = io::TimeDir{startTimeValue_, startTimeName_};
        overlay->mesh = io::readPolyMesh(timeMesh, &overlay->extras);
        overlay->fieldDir = case_.dataDir() + "/" + startTimeName_;
        try {
            r->engine->hex().restore(overlay->mesh, io::readSetLabels(timeMesh + "/pointLevel"));
        } catch (const std::runtime_error& e) {
            io::refuse("dynamicMesh",
                       "restarting dynamicRefineFvMesh from " + startTimeName_ + "/polyMesh: " + e.what());
        }
        io::setCaseOverlay(overlay);
        polyMesh_ = &case_.readMesh();
        io::setCaseOverlay(nullptr);
        r->meshWritten = true;
    }
    {
        std::random_device rd;
        const fs::path dir =
            fs::temp_directory_path() / ("vela-refine-" + std::to_string(::getpid()) + "-" + std::to_string(rd()));
        fs::create_directories(dir);
        r->snapshotDir = dir.string();
    }
    r->dict = std::move(dict);
    refinement_ = std::move(r);
}

const fv::volScalarField* IncompressibleSolver::refinementField(const std::string& name) const {
    if (!setup_.passive && name == p_->name()) return p_.get();
    if (const fv::volScalarField* f = findExtraScalarField(name)) return f;
    return turbulence_ ? turbulence_->findField(name) : nullptr;
}

scalar IncompressibleSolver::startValue(const std::string& name, scalar value) {
    if (!refinement_) return value;
    return refinement_->startValues.emplace(name, value).first->second;
}

// ---- the update ---------------------------------------------------------------------

bool IncompressibleSolver::refineMesh() {
    if (!refinement_) return false;
    const DynamicRefinementControls& c = refinement_->controls;
    if (c.refineInterval <= 0 || time_->timeIndex() % c.refineInterval != 0) return false;
    const fv::volScalarField* field = refinementField(c.field);
    if (!field) throw std::runtime_error("dynamicRefineFvMesh: no field " + c.field);
    mem::synchronize();
    const std::vector<scalar> values = field->internal().toHost();

    std::vector<std::unique_ptr<PolyMesh>> meshes;
    std::vector<HexRefinementMap> maps;
    std::vector<std::vector<scalar>> oldVolumes;
    meshes.push_back(std::make_unique<PolyMesh>(refinement_->engine->hex().mesh()));
    const auto geometry = [](const PolyMesh& m, std::vector<Vec3>& cc, std::vector<Vec3>& fc) {
        MeshGeometry g = computeGeometry(m);
        cc = std::move(g.cellCentres);
        fc = std::move(g.faceCentres);
    };
    const bool changed = refinement_->engine->update(
        values, geometry,
        [&](const HexRefinementMap& map) {
            oldVolumes.push_back(computeGeometry(*meshes.back()).cellVolumes);
            maps.push_back(map);
            meshes.push_back(std::make_unique<PolyMesh>(refinement_->engine->hex().mesh()));
        },
        log_);
    if (!changed) return false;

    // The fields mapped to the new mesh, written for the rebuilt solver.
    std::vector<io::FieldData> data = collectFieldData(true);
    // OpenFOAM maps every boundary value and evaluates the conditions only
    // when the solver next corrects them, so the snapshot keeps the current
    // values of conditions that do not write one (zeroGradient), and the
    // rebuilt solver restores the mapped values (resume()).
    for (io::FieldData& f : data) {
        if (const fv::volScalarField* sf = ctx_->registry().scalarField(f.name)) {
            fillBoundaryValues(*sf, f);
        } else if (const fv::volVectorField* vf = ctx_->registry().vectorField(f.name)) {
            fillBoundaryValues(*vf, f);
        }
    }
    std::vector<MeshGeometry> newGeometry;
    for (std::size_t i = 0; i < maps.size(); ++i) newGeometry.push_back(computeGeometry(*meshes[i + 1]));
    auto map = [&](io::FieldData& f) {
        for (std::size_t i = 0; i < maps.size(); ++i) {
            const MeshChange ch{meshes[i].get(), meshes[i + 1].get(), &maps[i]};
            mapField(f, ch, oldVolumes[i], &newGeometry[i]);
        }
    };
    for (io::FieldData& f : data) map(f);
    const std::string& dir = refinement_->snapshotDir;
    {
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(dir, ec)) fs::remove(e.path(), ec);
    }
    io::WriteOptions wo;
    wo.binary = true;
    for (const io::FieldData& f : data) io::writeField(dir + "/" + f.name, f, time_->timeName(), wo);

    auto overlay = std::make_shared<io::CaseOverlay>();
    overlay->time = io::TimeDir{time_->value(), time_->timeName()};
    overlay->mesh = refinement_->engine->hex().mesh();
    overlay->extras = case_.meshExtras();
    // cellZones: a refined cell's children stay in its zone, a merged cell
    // takes its children's (OpenFOAM v1912).
    if (!overlay->extras.cellZones.empty()) {
        std::vector<label> zone(static_cast<std::size_t>(meshes.front()->nCells), -1);
        for (std::size_t z = 0; z < overlay->extras.cellZones.size(); ++z)
            for (label c : overlay->extras.cellZones[z].labels)
                zone[static_cast<std::size_t>(c)] = static_cast<label>(z);
        for (const HexRefinementMap& m : maps) {
            std::vector<label> next(m.cellMap.size(), -1);
            for (std::size_t c = 0; c < next.size(); ++c) {
                const label src = m.cellMap[c] >= 0 ? m.cellMap[c] : m.cellSources[c][0];
                next[c] = zone[static_cast<std::size_t>(src)];
            }
            zone = std::move(next);
        }
        for (io::Zone& z : overlay->extras.cellZones) z.labels.clear();
        for (std::size_t c = 0; c < zone.size(); ++c) {
            if (zone[c] >= 0)
                overlay->extras.cellZones[static_cast<std::size_t>(zone[c])].labels.push_back(static_cast<label>(c));
        }
    }
    // faceZones: a split face's parts take its zone and flip as they are
    // (also where a part's owner and neighbour are swapped, as v1912 does),
    // new faces inside a refined cell are in no zone, and a merged face
    // takes the zone of its first part. pointZones keep their points; new
    // points are in no zone. A face or point in several zones keeps only
    // the first (OpenFOAM's whichZone).
    if (!overlay->extras.faceZones.empty()) {
        std::vector<label> zone(static_cast<std::size_t>(meshes.front()->nFaces()), -1);
        std::vector<char> flip(zone.size(), 0);
        auto& zs = overlay->extras.faceZones;
        for (std::size_t z = zs.size(); z-- > 0;) {
            for (std::size_t k = 0; k < zs[z].labels.size(); ++k) {
                zone[static_cast<std::size_t>(zs[z].labels[k])] = static_cast<label>(z);
                flip[static_cast<std::size_t>(zs[z].labels[k])] = k < zs[z].flipMap.size() && zs[z].flipMap[k];
            }
        }
        for (const HexRefinementMap& m : maps) {
            std::vector<label> next(m.faceKind.size(), -1);
            std::vector<char> nflip(next.size(), 0);
            for (std::size_t f = 0; f < next.size(); ++f) {
                label src = -1;
                if (m.faceKind[f] == HexRefinementMap::FaceKind::copy)
                    src = m.faceMap[f];
                else if (m.faceKind[f] == HexRefinementMap::FaceKind::merged)
                    src = m.faceSources[f][0];
                if (src < 0) continue;
                next[f] = zone[static_cast<std::size_t>(src)];
                nflip[f] = flip[static_cast<std::size_t>(src)];
            }
            zone = std::move(next);
            flip = std::move(nflip);
        }
        for (io::Zone& z : zs) {
            z.labels.clear();
            z.flipMap.clear();
        }
        for (std::size_t f = 0; f < zone.size(); ++f) {
            if (zone[f] < 0) continue;
            zs[static_cast<std::size_t>(zone[f])].labels.push_back(static_cast<label>(f));
            zs[static_cast<std::size_t>(zone[f])].flipMap.push_back(flip[f] != 0);
        }
    }
    if (!overlay->extras.pointZones.empty()) {
        std::vector<label> zone(meshes.front()->points.size(), -1);
        auto& zs = overlay->extras.pointZones;
        for (std::size_t z = zs.size(); z-- > 0;) {
            for (label p : zs[z].labels) zone[static_cast<std::size_t>(p)] = static_cast<label>(z);
        }
        for (const HexRefinementMap& m : maps) {
            std::vector<label> next(m.pointMap.size(), -1);
            for (std::size_t p = 0; p < next.size(); ++p) {
                if (m.pointMap[p] >= 0) next[p] = zone[static_cast<std::size_t>(m.pointMap[p])];
            }
            zone = std::move(next);
        }
        for (io::Zone& z : zs) z.labels.clear();
        for (std::size_t p = 0; p < zone.size(); ++p) {
            if (zone[p] >= 0) zs[static_cast<std::size_t>(zone[p])].labels.push_back(static_cast<label>(p));
        }
    }
    overlay->fieldDir = dir;
    refinement_->meshWritten = false;

    auto st = std::make_unique<ResumeState>();
    st->time = std::move(time_);
    st->refinement = refinement_;
    st->overlay = std::move(overlay);
    st->nIterations = nIterations_;
    st->cumulativeContErr = cumulativeContErr_;
    st->unreadScanned = unreadScanned_;
    st->setupSeconds = setupSeconds_;
    st->writeSeconds = writeSeconds_;
    st->cpu0 = cpu0_;
    st->start = start_;
    st->loopStart = loopStart_;
    st->lastMark = lastMark_;
    carryFunctionObjects(*st, map);
    oldTimeLevelNames(st->oldTimeLevels);
    resumeOut_ = std::move(st);
    return true;
}

std::unique_ptr<ResumeState> IncompressibleSolver::takeResumeState() {
    if (resumeOut_) {
        io::setCaseOverlay(resumeOut_->overlay);
        carriedRefinement() = resumeOut_->refinement;
    } else {
        io::setCaseOverlay(nullptr);
        carriedRefinement().reset();
    }
    return std::move(resumeOut_);
}

namespace {
// OpenFOAM maps the boundary values with the fields and evaluates them only
// when the field is next corrected: the rebuilt solver's fields take the
// mapped values (a zeroGradient face of a merged cell keeps the mean of
// its parts' values, not the merged cell's value).
template <class T>
void restoreBoundaryValues(fv::VolField<T>& f, const io::FieldData& d) {
    std::vector<T> b = f.boundary().toHost();
    bool any = false;
    for (label i = 0; i < f.nPatches() && static_cast<std::size_t>(i) < d.patches.size(); ++i) {
        const fv::PatchField<T>& pf = f.patchField(i);
        if (pf.isEmpty() || pf.coupled() || pf.size() == 0 || !d.patches[i].hasValue) continue;
        const std::vector<double> v = d.patchValues(static_cast<std::size_t>(i), static_cast<std::size_t>(pf.size()));
        for (label k = 0; k < pf.size(); ++k) {
            if constexpr (std::is_same_v<T, scalar>) {
                b[pf.boundaryStart() + k] = static_cast<scalar>(v[k]);
            } else {
                b[pf.boundaryStart() + k] = Vec3{static_cast<scalar>(v[3 * k]), static_cast<scalar>(v[3 * k + 1]),
                                                 static_cast<scalar>(v[3 * k + 2])};
            }
        }
        pf.valueMapped();
        any = true;
    }
    if (any) f.boundary().assign(b);
}
}  // namespace

void IncompressibleSolver::resume(std::unique_ptr<ResumeState> st) {
    time_ = std::move(st->time);
    nIterations_ = st->nIterations;
    cumulativeContErr_ = st->cumulativeContErr;
    unreadScanned_ = st->unreadScanned;
    setupSeconds_ = st->setupSeconds;
    writeSeconds_ = st->writeSeconds;
    cpu0_ = st->cpu0;
    start_ = st->start;
    loopStart_ = st->loopStart;
    lastMark_ = st->lastMark;
    ctx_->registry().setTime(time_->value());
    ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
    adoptFunctionObjects(*st);
    resuming_ = true;
    topoChanged_ = true;
    for (const auto& e : fs::directory_iterator(st->overlay->fieldDir)) {
        const std::string name = e.path().filename().string();
        const fv::FieldRegistry& reg = ctx_->registry();
        if (const fv::volScalarField* f = reg.scalarField(name)) {
            restoreBoundaryValues(const_cast<fv::volScalarField&>(*f), case_.readField(name, time_->timeName()));
        } else if (const fv::volVectorField* v = reg.vectorField(name)) {
            restoreBoundaryValues(const_cast<fv::volVectorField&>(*v), case_.readField(name, time_->timeName()));
        }
    }
    restoreOldTimeLevels(st->oldTimeLevels);
}

void IncompressibleSolver::correctPhiTopoChange() {
    const fv::FvView v = ctx_->view();
    const Vec3* uf = Uf_.data();
    scalar* ph = phi_->values().data();
    parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { ph[f] = v.active(f) != 0 ? dot(v.m.Sf[f], uf[f]) : scalar(0); });
    U_->correctFixedValueBoundaries();
    correctPhiAfterMotion();
}

// ---- output -------------------------------------------------------------------------

namespace {
void writeLabelList(const std::string& path, const std::string& location, const std::string& object,
                    const std::vector<label>& values, const io::WriteOptions& opts) {
    std::ofstream os(path);
    io::WriteOptions ascii = opts;
    ascii.binary = false;
    os << io::fileHeader("labelList", location, object, ascii);
    os << values.size() << "\n(\n";
    for (label v : values) os << v << "\n";
    os << ")\n" << io::fileFooter();
}
}  // namespace

void IncompressibleSolver::writeRefinedMesh() const {
    if (!refinement_) return;
    const std::string tname = time_->timeName();
    const std::string tdir = case_.dataDir() + "/" + tname;
    const HexRefinement& hex = refinement_->engine->hex();
    const io::WriteOptions opts = case_.control().writeOptions();
    if (!refinement_->meshWritten) {
        io::writePolyMesh(hex.mesh(), tdir + "/polyMesh", opts, &case_.meshExtras(), tname + "/polyMesh");
        writeLabelList(tdir + "/polyMesh/cellLevel", tname + "/polyMesh", "cellLevel", hex.cellLevel(), opts);
        writeLabelList(tdir + "/polyMesh/pointLevel", tname + "/polyMesh", "pointLevel", hex.pointLevel(), opts);
        // refinementHistory and level0Edge, so that OpenFOAM can restart
        // from this mesh too.
        {
            std::vector<std::pair<label, std::vector<label>>> splitCells;
            std::vector<label> visible;
            hex.refinementHistory(splitCells, visible);
            std::ostringstream os;
            io::WriteOptions ascii = opts;
            ascii.binary = false;
            os << io::fileHeader("refinementHistory", tname + "/polyMesh", "refinementHistory", ascii);
            os << "// splitCells\n\n" << splitCells.size() << "\n(\n";
            for (const auto& [parent, children] : splitCells) {
                os << parent << " " << children.size() << "(";
                for (std::size_t k = 0; k < children.size(); ++k) os << (k ? " " : "") << children[k];
                os << ")\n";
            }
            os << ")\n\n// visibleCells\n\n" << visible.size() << "\n(\n";
            for (label v : visible) os << v << "\n";
            os << ")\n" << io::fileFooter();
            std::ofstream(tdir + "/polyMesh/refinementHistory") << os.str();
            std::ostringstream ls;
            ls << io::fileHeader("uniformDimensionedScalarField", tname + "/polyMesh", "level0Edge", ascii);
            ls.precision(case_.control().writePrecision);  // as OpenFOAM
            ls << "dimensions      [0 1 0 0 0 0 0];\nvalue           " << hex.level0Edge() << ";\n" << io::fileFooter();
            std::ofstream(tdir + "/polyMesh/level0Edge") << ls.str();
        }
        refinement_->meshWritten = true;
    }
    if (refinement_->controls.dumpLevel) {
        // dumpLevel: the refinement level as a cell field.
        fv::volScalarField level(*ctx_, "cellLevel", scalar(0), "calculated");
        std::vector<scalar> lv(hex.cellLevel().begin(), hex.cellLevel().end());
        level.setInternal(lv);
        io::writeField(tdir + "/cellLevel", toFieldData(level, dimensions(0, 0, 0), "calculated"), tname, opts);
    }
}

}  // namespace vela::solvers

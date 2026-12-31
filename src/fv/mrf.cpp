// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Multiple reference frames: constant/MRFProperties zones, face
// classification and the device kernels for the Coriolis source, relative
// fluxes and rotating walls. Written from the OpenFOAM v1912 user
// documentation and checked against its solvers (tests/fvOptions).
#include "vela/fv/mrf.hpp"

#include <filesystem>
#include <ostream>
#include <regex>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"

namespace fs = std::filesystem;

namespace vela::fv {

struct MRFZoneList::Zone {
    std::string name;
    Vec3 origin, axis;
    std::unique_ptr<Function1<scalar>> omega;
    Array<label> cells;
    Array<label> internalFaces;  // global face indices
    Array<label> includedFaces;  // global boundary face indices (rotating walls)
    Array<label> excludedFaces;  // global boundary face indices (non-rotating)
    // cyclicAMI faces on the zone side that OpenFOAM treats as rotating-wall
    // faces (their polyPatch is not `coupled`): coupled-face indices.
    Array<label> amiIncludedFaces;
    // Rotating-wall faces grouped by patch: patch index and patch-local faces.
    std::vector<std::pair<label, Array<label>>> includedByPatch;
    // includedFaces and excludedFaces as patch and patch-local face, so a
    // couple stitched again (patch starts shift) can renumber them.
    std::vector<std::pair<label, label>> includedLocal, excludedLocal;
    Vec3 Omega(double t) const { return omega->value(t) * axis; }
};

bool MRFZoneList::hasRotatingWalls() const {
    for (const auto& z : zones_) {
        if (z->includedFaces.size() > 0) return true;
    }
    return false;
}

namespace {

// src -= V*rho*(Omega x U); rho is per cell, or 1 when null.
void coriolisKernel(fvVectorMatrix& eqn, const Array<label>& cellsA, Vec3 Om, const scalar* rho = nullptr) {
    const FvView v = eqn.context().view();
    const label* cells = cellsA.data();
    Vec3* src = eqn.source().data();
    const Vec3* U = eqn.psi().internal().data();
    parallel_for(
        cellsA.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar r = rho ? rho[c] : scalar(1);
            src[c] -= (v.m.V[c] * r) * cross(Om, U[c]);
        });
}

// phi[f - offset] -= rhof[f]*(Omega x (Cf - origin)).Sf (rhof = 1 when null),
// or = 0 with `zero`; += with `absolute`.
void relativeKernel(const FvMeshView m, scalar* phi, label offset, const Array<label>& facesA, Vec3 Om, Vec3 o,
                    bool zero, const scalar* rhof = nullptr, bool absolute = false) {
    const label* faces = facesA.data();
    parallel_for(
        facesA.size(), VELA_LAMBDA(label i) {
            const label f = faces[i];
            if (zero) {
                phi[f - offset] = 0;
            } else {
                const scalar r = rhof ? rhof[f] : scalar(1);
                const scalar x = r * dot(cross(Om, m.Cf[f] - o), m.Sf[f]);
                if (absolute)
                    phi[f - offset] += x;
                else
                    phi[f - offset] -= x;
            }
        });
}

void accelerationKernel(const Array<label>& cellsA, Vec3 Om, const Vec3* U, Vec3* ddtU) {
    const label* cells = cellsA.data();
    parallel_for(
        cellsA.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            ddtU[c] += cross(Om, U[c]);
        });
}

void wallVelocityKernel(const FvMeshView m, Vec3* ub, Vec3* ref, label patchStart, label b0, const Array<label>& localA,
                        Vec3 Om, Vec3 o) {
    const label* local = localA.data();
    parallel_for(
        localA.size(), VELA_LAMBDA(label i) {
            const label k = local[i];
            const Vec3 u = cross(Om, m.Cf[patchStart + k] - o);
            ub[b0 + k] = u;
            if (ref) ref[k] = u;
        });
}

bool matchesAny(const std::vector<std::string>& pats, const std::string& name) {
    for (const auto& p : pats) {
        if (p == name) return true;
        if (p.find_first_of(".*+?[](|") != std::string::npos && std::regex_match(name, std::regex(p))) return true;
    }
    return false;
}

}  // namespace

namespace {
const MRFZoneList*& activeMrfStore() {
    static thread_local const MRFZoneList* a = nullptr;
    return a;
}
}  // namespace

const MRFZoneList* activeMrfZones() { return activeMrfStore(); }

MRFZoneList::MRFZoneList(const OptionsHost& host, bool read) : host_(host) {
    subtractOnWalls_ = io::foundationDialect();
    if (!read) return;
    const fs::path file = fs::path(host.dir("constant")) / "MRFProperties";
    if (!fs::exists(file)) {
        host_.log << "No MRF models present\n\n";
        return;
    }
    io::ParseOptions po;
    po.caseDir = host.caseDir;
    dict_ = io::readDictionary(file.string(), po);
    io::notices().watch(dict_, "constant/MRFProperties");
    const PolyMesh& pm = host.polyMesh;
    const MeshGeometry& g = host.ctx.mesh().hostGeometry();
    (void)g;
    for (const io::Entry* e : dict_.entries()) {
        if (!e->isDict()) continue;
        e->markUsed();
        const io::Dictionary& d = e->dict();
        bool active = true;
        d.readIfPresent("active", active);
        host_.log << "Creating MRF zone: " << e->keyword() << "\n";
        if (!active) {
            host_.log << "    MRF zone " << e->keyword() << " is inactive\n";
            continue;
        }
        auto z = std::make_unique<Zone>();
        z->name = e->keyword();
        z->origin = d.get<Vec3>("origin");
        const Vec3 ax = d.get<Vec3>("axis");
        if (mag(ax) < 1e-300) throw std::runtime_error(d.path() + "/axis: zero vector");
        z->axis = ax / mag(ax);
        if (d.found("rpm") && !d.found("omega"))
            io::refuse("MRF", d.path() + "/rpm: give the angular velocity as omega [rad/s] (OpenFOAM v1912 form)");
        z->omega = Function1<scalar>::New("omega", d);
        std::vector<std::string> nonRot;
        if (!d.readIfPresent("nonRotatingPatches", nonRot)) d.readIfPresent("excludedPatches", nonRot);
        for (const auto& pn : nonRot) {
            bool found = false;
            for (const Patch& p : pm.patches) found = found || matchesAny({pn}, p.name);
            if (!found) throw std::runtime_error(d.path() + "/nonRotatingPatches: no patch matches " + pn);
        }

        const std::string zn = d.get<std::string>("cellZone");
        const io::Zone* cz = nullptr;
        for (const auto& c : host.extras.cellZones)
            if (c.name == zn) cz = &c;
        // OpenFOAM 13 fvCellSet: `cellZone all` selects every cell.
        io::Zone allCells;
        if (!cz && zn == "all" && io::foundationDialect()) {
            allCells.name = "all";
            allCells.labels.resize(static_cast<std::size_t>(pm.nCells));
            for (label c = 0; c < pm.nCells; ++c) allCells.labels[static_cast<std::size_t>(c)] = c;
            cz = &allCells;
        }
        if (!cz) throw std::runtime_error(d.path() + "/cellZone: cannot find MRF cellZone " + zn);
        std::vector<bool> inZone(pm.nCells, false);
        for (label c : cz->labels) inZone[c] = true;

        // Face lists in the FvMesh numbering (coupled faces are internal
        // faces there, after the PolyMesh's internal faces).
        const FvMesh& fm = host.ctx.mesh();
        if (fm.patches().size() != pm.patches.size())
            throw std::runtime_error("MRF: the finite-volume and polyMesh patch lists differ");
        // OpenFOAM's setMRFFaces: a coupled face is excluded (relative flux,
        // no wall velocity) when the cell on either side is in the zone
        // (faceType synchronised with max across cyclic and processor
        // patches): the zone indicator's ghost values give the other side.
        std::vector<scalar> otherSide;
        {
            bool anyCoupled = false;
            for (label pi = 0; pi < static_cast<label>(pm.patches.size()); ++pi)
                anyCoupled = anyCoupled || fm.coupledPatch(pi);
            if (parallel::any(anyCoupled)) {
                std::vector<scalar> ind(static_cast<std::size_t>(pm.nCells), scalar(0));
                for (label c : cz->labels) ind[static_cast<std::size_t>(c)] = 1;
                volScalarField zf(host.ctx, "MRFZone", scalar(0), "calculated");
                zf.setInternal(Array<scalar>(ind));
                zf.updateGhosts();
                otherSide = zf.internal().toHost();
            }
        }
        // OpenFOAM 13 (MRFZone::makeRelative): every boundary face of the
        // zone gets the relative flux; walls rotate through their MRFnoSlip
        // condition, which the included faces reproduce (zero relative
        // flux, U = Omega x r). Other patches are excluded faces.
        std::vector<bool> foundationRotating;
        // OpenFOAM 13 MRFnoSlip sets Omega x r on every face of its patch
        // (MRFPatchField::makeAbsolute), in the zone named by MRFZoneName or
        // the only zone, also on faces whose cells are outside the zone.
        std::vector<bool> foundationAllFaces;
        if (io::foundationDialect()) {
            label nZones = 0;
            for (const io::Entry* ze : dict_.entries())
                if (ze->isDict()) ++nZones;
            foundationAllFaces.assign(pm.patches.size(), false);
            foundationRotating.assign(pm.patches.size(), false);
            // The region's U, or (multiphaseEuler) each phase's U.<phase>.
            // (Decomposed: this processor's own start time, not the case's.)
            fs::path dir = fs::path(host.timeDir(host.startTime));
            // A solver rebuilt after a mesh change reads its fields from the
            // change's overlay, not from a time directory.
            if (const io::CaseOverlay* ov = io::caseOverlay();
                ov && !ov->fieldDir.empty() && ov->time.name == host.startTime && !fs::exists(dir / "U") &&
                fs::exists(fs::path(ov->fieldDir) / "U"))
                dir = fs::path(ov->fieldDir);
            std::vector<fs::path> ufiles;
            if (fs::exists(dir / "U")) {
                ufiles.push_back(dir / "U");
            } else if (fs::is_directory(dir)) {
                for (const auto& de : fs::directory_iterator(dir)) {
                    const std::string fn = de.path().filename().string();
                    if (fn.rfind("U.", 0) == 0 && fn.find(".orig") == std::string::npos && de.is_regular_file())
                        ufiles.push_back(de.path());
                }
                std::sort(ufiles.begin(), ufiles.end());
            }
            if (ufiles.empty()) ufiles.push_back(dir / "U");  // (reports the missing file)
            io::ParseOptions po;
            po.caseDir = host.caseDir;
            for (const fs::path& ufile : ufiles) {
                const io::Dictionary ud = io::readDictionary(ufile.string(), po);
                const io::Dictionary* bf = ud.findDict("boundaryField");
                if (!bf) continue;
                const std::vector<std::string> keys = bf->keys();
                for (std::size_t pi = 0; pi < pm.patches.size(); ++pi) {
                    const std::string& pn = pm.patches[pi].name;
                    const io::Dictionary* pd = bf->findDict(pn);
                    for (std::size_t k = 0; !pd && k < keys.size(); ++k)
                        if (matchesAny({keys[k]}, pn)) pd = bf->findDict(keys[k]);
                    if (!(pd && pd->getOrDefault<std::string>("type", "") == "MRFnoSlip")) continue;
                    foundationRotating[pi] = true;
                    const std::string zname = pd->getOrDefault<std::string>("MRFZoneName", "");
                    foundationAllFaces[pi] = zname.empty() ? nZones == 1 : zname == z->name;
                }
            }
        }
        std::vector<label> internal, included, excluded, amiIncluded;
        for (label f = 0; f < pm.nInternalFaces(); ++f)
            if (inZone[pm.owner[f]] || inZone[pm.neighbour[f]]) internal.push_back(f);
        for (label pi = 0; pi < static_cast<label>(pm.patches.size()); ++pi) {
            const Patch& p = pm.patches[pi];
            if (p.type == "empty") continue;
            if (fm.coupledPatch(pi)) {
                // cyclicAMI / cyclicACMI / cyclicPeriodicAMI: OpenFOAM's
                // cyclicAMIPolyPatch is not `coupled` (v1912 and v2412), so
                // setMRFFaces takes the faces whose own cell is in the zone
                // as rotating-wall faces (zero relative flux), or, when the
                // patch is in nonRotatingPatches, as excluded faces
                // (relative flux); the other side keeps its absolute flux.
                const bool ami = p.type == "cyclicAMI" || p.type == "cyclicACMI" || p.type == "cyclicPeriodicAMI";
                if ((p.type == "nonConformalCyclic" || p.type == "nonConformalProcessorCyclic") &&
                    io::foundationDialect()) {
                    // A zone away from the couple has none of its faces
                    // (in a split run, the couple's faces across processors
                    // too).
                    // (OpenFOAM 13 makes the zone's face lists once, and a
                    // move that stitches the couple again is no topology
                    // change: MRFZone::update keeps the start's lists.)
                    // (The stitched faces are the patch's ghosts, up to the
                    // next patch's.)
                    const auto& cp = fm.couplings();
                    const label g0 = cp.patchGhostStart[static_cast<std::size_t>(pi)];
                    label g1 = cp.nGhosts;
                    for (const label gs : cp.patchGhostStart)
                        if (gs > g0 && gs < g1) g1 = gs;
                    const label nfv = g1 - g0;
                    bool touches = false;
                    for (label k = 0; k < nfv && !touches; ++k)
                        touches = inZone[pm.owner[fm.couplings().ghostFace[static_cast<std::size_t>(g0 + k)]]];
                    if (!touches) continue;
                    io::refuse("MRF", "MRF zone " + z->name + " with cells on the non-conformal couple " + p.name +
                                          " is not supported yet (only zones away from the couple are)");
                }
                if (ami && io::foundationDialect())
                    io::refuse("MRF", "coupled patch " + p.name + " (" + p.type +
                                          ") in an OpenFOAM 13 case with MRF zones is not supported yet");
                if (!ami && p.type != "cyclic" && p.type != "processor" && p.type != "processorCyclic")
                    io::refuse("MRF", "coupled patch " + p.name + " (" + p.type +
                                          ") in a case with MRF zones is not supported yet");
                const bool amiExcluded = ami && matchesAny(nonRot, p.name);
                const label g0 = fm.couplings().patchGhostStart[static_cast<std::size_t>(pi)];
                // Treated as internal faces (relative flux; zeroFilter,
                // makeAbsolute alike): they are internal in this numbering.
                for (label k = 0; k < p.size; ++k) {
                    if (ami) {
                        if (!inZone[pm.owner[p.start + k]]) continue;
                        (amiExcluded ? internal : amiIncluded).push_back(fm.coupledFace(pi, k));
                        continue;
                    }
                    const scalar o = otherSide[static_cast<std::size_t>(pm.nCells + g0 + k)];
                    if (inZone[pm.owner[p.start + k]] || o > scalar(0.5)) internal.push_back(fm.coupledFace(pi, k));
                }
                continue;
            }
            const bool exclude = matchesAny(nonRot, p.name) ||
                                 (!foundationRotating.empty() && !foundationRotating[static_cast<std::size_t>(pi)]);
            const label fvStart = fm.patches()[static_cast<std::size_t>(pi)].start;
            std::vector<label> local;
            const bool allFaces = !foundationAllFaces.empty() && foundationAllFaces[static_cast<std::size_t>(pi)];
            for (label k = 0; k < p.size; ++k) {
                const label f = p.start + k;
                if (!inZone[pm.owner[f]]) {
                    if (allFaces) local.push_back(k);  // wall velocity only
                    continue;
                }
                if (exclude) {
                    excluded.push_back(fvStart + k);
                    z->excludedLocal.push_back({pi, k});
                } else {
                    included.push_back(fvStart + k);
                    z->includedLocal.push_back({pi, k});
                    local.push_back(k);
                }
            }
            if (!local.empty()) z->includedByPatch.emplace_back(pi, Array<label>(local));
        }
        z->cells.assign(cz->labels);
        z->internalFaces.assign(internal);
        z->includedFaces.assign(included);
        z->excludedFaces.assign(excluded);
        z->amiIncludedFaces.assign(amiIncluded);
        host_.log << "    cellZone " << zn << " (" << cz->labels.size() << " cells), " << internal.size()
                  << " internal faces, " << included.size() << " rotating and " << excluded.size()
                  << " non-rotating boundary faces";
        if (!amiIncluded.empty())
            host_.log << ", " << amiIncluded.size()
                      << " cyclicAMI faces taken as rotating walls (OpenFOAM: list the AMI patches in "
                         "nonRotatingPatches to keep their flux)";
        host_.log << "\n";
        zones_.push_back(std::move(z));
    }
    host_.log << "\n";
    if (!zones_.empty()) activeMrfStore() = this;
}

void MRFZoneList::patchStartsChanged() {
    const FvMesh& fm = host_.ctx.mesh();
    for (const auto& z : zones_) {
        for (auto [list, local] :
             {std::pair{&z->includedFaces, &z->includedLocal}, std::pair{&z->excludedFaces, &z->excludedLocal}}) {
            if (local->empty()) continue;
            std::vector<label> f;
            f.reserve(local->size());
            for (const auto& [pi, k] : *local) f.push_back(fm.patches()[static_cast<std::size_t>(pi)].start + k);
            list->assign(f);
        }
    }
}

MRFZoneList::~MRFZoneList() {
    if (activeMrfStore() == this) activeMrfStore() = nullptr;
}

bool MRFZoneList::zoneOmega(const std::string& name, double t, Vec3& Omega) const {
    if (name.empty()) {
        if (zones_.size() != 1) return false;
        Omega = zones_.front()->Omega(t);
        return true;
    }
    for (const auto& z : zones_) {
        if (z->name == name) {
            Omega = z->Omega(t);
            return true;
        }
    }
    return false;
}

std::vector<MRFZoneList::Frame> MRFZoneList::frames(double t) const {
    std::vector<Frame> out;
    for (const auto& z : zones_) out.push_back({z->name, z->cells.toHost(), z->origin, z->Omega(t)});
    return out;
}

bool MRFZoneList::zoneFrame(const std::string& name, double t, Vec3& Omega, Vec3& origin) const {
    for (const auto& z : zones_) {
        if (name.empty() ? zones_.size() == 1 : z->name == name) {
            Omega = z->Omega(t);
            origin = z->origin;
            return true;
        }
    }
    return false;
}

void MRFZoneList::correctBoundaryVelocity(volVectorField& U) {
    const double t = host_.time();
    const FvMeshView m = host_.ctx.view().m;
    for (const auto& z : zones_) {
        const Vec3 Om = z->Omega(t);
        for (auto& [pi, local] : z->includedByPatch) {
            PatchField<Vec3>& pf = U.patchField(pi);
            Vec3* ref = nullptr;
            if (auto* mp = dynamic_cast<MixedPatchField<Vec3>*>(&pf);
                mp && mp->kind() == MixedPatchField<Vec3>::Kind::fixedValue)
                ref = mp->refValue().data();
            wallVelocityKernel(m, U.boundary().data(), ref, pf.start(), pf.boundaryStart(), local, Om, z->origin);
        }
    }
}

void MRFZoneList::addCoriolis(fvVectorMatrix& UEqn) const {
    const double t = host_.time();
    for (const auto& z : zones_) coriolisKernel(UEqn, z->cells, z->Omega(t));
}

void MRFZoneList::makeRelative(surfaceScalarField& phi) const {
    const double t = host_.time();
    const FvMeshView m = host_.ctx.view().m;
    scalar* p = phi.values().data();
    for (const auto& z : zones_) {
        const Vec3 Om = z->Omega(t);
        relativeKernel(m, p, 0, z->internalFaces, Om, z->origin, false);
        relativeKernel(m, p, 0, z->includedFaces, Om, z->origin, !subtractOnWalls_);
        relativeKernel(m, p, 0, z->amiIncludedFaces, Om, z->origin, !subtractOnWalls_);
        relativeKernel(m, p, 0, z->excludedFaces, Om, z->origin, false);
    }
}

void MRFZoneList::addCoriolis(const volScalarField& rho, fvVectorMatrix& UEqn) const {
    const double t = host_.time();
    const scalar* r = rho.internal().data();
    for (const auto& z : zones_) coriolisKernel(UEqn, z->cells, z->Omega(t), r);
}

void MRFZoneList::makeRelative(const surfaceScalarField& rhof, surfaceScalarField& phi) const {
    const double t = host_.time();
    const FvMeshView m = host_.ctx.view().m;
    scalar* p = phi.values().data();
    const scalar* r = rhof.values().data();
    for (const auto& z : zones_) {
        const Vec3 Om = z->Omega(t);
        relativeKernel(m, p, 0, z->internalFaces, Om, z->origin, false, r);
        relativeKernel(m, p, 0, z->includedFaces, Om, z->origin, !subtractOnWalls_, r);
        relativeKernel(m, p, 0, z->amiIncludedFaces, Om, z->origin, !subtractOnWalls_, r);
        relativeKernel(m, p, 0, z->excludedFaces, Om, z->origin, false, r);
    }
}

void MRFZoneList::makeRelativeBoundary(Array<scalar>& phiB) const {
    const double t = host_.time();
    const FvMeshView m = host_.ctx.view().m;
    scalar* p = phiB.data();
    for (const auto& z : zones_) {
        const Vec3 Om = z->Omega(t);
        relativeKernel(m, p, m.nInternalFaces, z->includedFaces, Om, z->origin, !subtractOnWalls_);
        relativeKernel(m, p, m.nInternalFaces, z->excludedFaces, Om, z->origin, false);
    }
}

void MRFZoneList::zeroFilter(surfaceScalarField& phi) const {
    const FvMeshView m = host_.ctx.view().m;
    scalar* p = phi.values().data();
    for (const auto& z : zones_) {
        relativeKernel(m, p, 0, z->internalFaces, Vec3{}, Vec3{}, true);
        relativeKernel(m, p, 0, z->includedFaces, Vec3{}, Vec3{}, true);
        relativeKernel(m, p, 0, z->amiIncludedFaces, Vec3{}, Vec3{}, true);
        relativeKernel(m, p, 0, z->excludedFaces, Vec3{}, Vec3{}, true);
    }
}

void MRFZoneList::makeRelative(Array<scalar>& phi) const {
    const double t = host_.time();
    const FvMeshView m = host_.ctx.view().m;
    scalar* p = phi.data();
    for (const auto& z : zones_) {
        const Vec3 Om = z->Omega(t);
        relativeKernel(m, p, 0, z->internalFaces, Om, z->origin, false);
        relativeKernel(m, p, 0, z->includedFaces, Om, z->origin, !subtractOnWalls_);
        relativeKernel(m, p, 0, z->amiIncludedFaces, Om, z->origin, !subtractOnWalls_);
        relativeKernel(m, p, 0, z->excludedFaces, Om, z->origin, false);
    }
}

void MRFZoneList::makeAbsolute(Array<scalar>& phi) const {
    const double t = host_.time();
    const FvMeshView m = host_.ctx.view().m;
    scalar* p = phi.data();
    for (const auto& z : zones_) {
        const Vec3 Om = z->Omega(t);
        relativeKernel(m, p, 0, z->internalFaces, Om, z->origin, false, nullptr, true);
        relativeKernel(m, p, 0, z->includedFaces, Om, z->origin, false, nullptr, true);
        relativeKernel(m, p, 0, z->amiIncludedFaces, Om, z->origin, false, nullptr, true);
        relativeKernel(m, p, 0, z->excludedFaces, Om, z->origin, false, nullptr, true);
    }
}

void MRFZoneList::makeAbsolute(surfaceScalarField& phi) const { makeAbsolute(phi.values()); }

void MRFZoneList::addAcceleration(const volVectorField& U, Array<Vec3>& ddtU) const {
    const double t = host_.time();
    for (const auto& z : zones_) accelerationKernel(z->cells, z->Omega(t), U.internal().data(), ddtU.data());
}

}  // namespace vela::fv

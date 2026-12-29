// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// activeBaffleVelocity and activePressureForceBaffleVelocity (OpenFOAM
// v1912): baffles that open or close by rescaling the face areas of a wall
// patch and of the cyclic pair on the same faces.

#include <cmath>
#include <cstdio>
#include <set>
#include <stdexcept>

#include "vela/io/notices.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

void IncompressibleSolver::readActiveBaffles() {
    activeBaffles_.clear();
    bool any = false;
    for (const io::PatchFieldData& pf : Udata_.patches)
        any = any || pf.type == "activeBaffleVelocity" || pf.type == "activePressureForceBaffleVelocity";
    if (!any) return;
    std::string app;
    case_.control().dict.readIfPresent("application", app);
    // The solvers whose momentum matrix calls updateActiveBaffles (and that
    // were validated with these conditions).
    static const std::set<std::string> apps = {"pimpleFoam", "simpleFoam", "PDRFoam"};
    const FvMesh& fm = *mesh_;
    const std::vector<Vec3>& Sf = fm.hostGeometry().faceAreas;
    const auto patchIndex = [&](const std::string& name, const std::string& type) {
        for (std::size_t i = 0; i < fm.patches().size(); ++i)
            if (fm.patches()[i].name == name) return static_cast<label>(i);
        throw std::runtime_error(type + ": no patch " + name);
    };
    const auto slice = [&](label patchi) {
        const Patch& pt = fm.patches()[patchi];
        return std::vector<Vec3>(Sf.begin() + pt.start, Sf.begin() + pt.start + pt.size);
    };
    for (std::size_t i = 0; i < Udata_.patches.size(); ++i) {
        const io::PatchFieldData& pf = Udata_.patches[i];
        const bool pressureForce = pf.type == "activePressureForceBaffleVelocity";
        if (!pressureForce && pf.type != "activeBaffleVelocity") continue;
        if (!apps.count(app))
            io::refuse(pf.type, "patch " + pf.name + ": " + pf.type + " is supported by " +
                                    "pimpleFoam, simpleFoam and PDRFoam (application " +
                                    (app.empty() ? std::string("not named") : app) + ")");
        const io::Dictionary& d = pf.dict;
        ActiveBaffle b;
        b.pressureForce = pressureForce;
        b.wall = static_cast<label>(i);
        b.pName = d.getOrDefault<std::string>("p", "p");
        b.cyc = patchIndex(d.get<std::string>("cyclicPatch"), pf.type);
        if (fm.patches()[b.cyc].type != "cyclic")
            io::refuse(pf.type,
                       "patch " + pf.name + ": cyclicPatch " + fm.patches()[b.cyc].name + " is not a cyclic patch");
        b.nbr = patchIndex(fm.patches()[b.cyc].coupling.neighbourPatch, pf.type);
        if (!p_ || b.pName != p_->name())
            io::refuse(pf.type, "patch " + pf.name + ": p " + b.pName + " (only the solved pressure, " +
                                    (p_ ? p_->name() : std::string("none")) + ", is supported)");
        b.openFraction = static_cast<scalar>(d.get<double>("openFraction"));
        b.openingTime = static_cast<scalar>(d.get<double>("openingTime"));
        b.maxOpenFractionDelta = static_cast<scalar>(d.get<double>("maxOpenFractionDelta"));
        if (pressureForce) {
            b.minThresholdValue = static_cast<scalar>(d.get<double>("minThresholdValue"));
            b.forceBased = d.get<bool>("forceBased");
            b.opening = d.get<bool>("opening");
            // orientation is read by neither (the tutorial gives one).
            (void)d.findEntry("orientation");
        } else {
            b.orientation = static_cast<scalar>(d.get<int64_t>("orientation"));
        }
        if (fm.patches()[b.wall].size > 0) {
            b.initWallSf = slice(b.wall);
            b.initCyclicSf = slice(b.cyc);
            b.nbrCyclicSf = slice(b.nbr);
        }
        activeBaffles_.push_back(std::move(b));
    }
}

void IncompressibleSolver::updateActiveBaffles() {
    if (activeBaffles_.empty()) return;
    const long long ti = time_->timeIndex();
    FvMesh& fm = *mesh_;
    std::vector<scalar> pc;
    for (ActiveBaffle& b : activeBaffles_) {
        if (b.curTimeIndex == ti) continue;
        if (pc.empty()) pc = p_->internal().toHost();
        const std::vector<Patch>& pp = polyMesh_->patches;
        const std::vector<label>& own = polyMesh_->owner;
        const Patch& cp = pp[b.cyc];
        const Patch& np = pp[b.nbr];
        const scalar dt = static_cast<scalar>(time_->deltaT());
        scalar af = 0;  // the cyclic's area fraction
        if (b.pressureForce) {
            // This side (p*area), then the other side, both with this
            // side's initial areas.
            scalar valueDiff = 0, area = 0;
            for (label f = 0; f < static_cast<label>(b.initCyclicSf.size()); ++f) {
                valueDiff += pc[own[cp.start + f]] * mag(b.initCyclicSf[f]);
                area += mag(b.initCyclicSf[f]);
            }
            for (label f = 0; f < np.size; ++f) valueDiff -= pc[own[np.start + f]] * mag(b.initCyclicSf[f]);
            if (!b.forceBased) {
                if (io::v2412Dialect()) {
                    // v2412: by this processor's initial cyclic area, then
                    // summed over the processors.
                    valueDiff = area > 0 ? valueDiff / area : scalar(0);  // (OpenFOAM: area + VSMALL)
                } else {
                    // v1912: by the wall patch's current area over all
                    // processors (each processor's part, then summed).
                    const Patch& wp = fm.patches()[b.wall];
                    const std::vector<Vec3>& Sf = fm.hostGeometry().faceAreas;
                    scalar sumMagSf = 0;
                    for (label f = 0; f < wp.size; ++f) sumMagSf += mag(Sf[wp.start + f]);
                    valueDiff = valueDiff / parallel::sum(sumMagSf);
                }
            }
            valueDiff = parallel::sum(valueDiff);
            log_ << (b.forceBased ? "Force difference = " : "Area-averaged pressure difference = ") << num(valueDiff)
                 << "\n";
            if (std::abs(valueDiff) > std::abs(b.minThresholdValue) || b.activated) {
                b.openFraction =
                    std::max(std::min(b.openFraction + std::min(dt / b.openingTime, b.maxOpenFractionDelta),
                                      scalar(1) - scalar(1e-6)),
                             scalar(1e-6));
                b.activated = true;
            } else {
                b.openFraction = std::max(std::min(scalar(1) - scalar(1e-6), b.openFraction), scalar(1e-6));
            }
            log_ << "Open fraction = " << num(b.openFraction) << "\n";
            af = b.opening ? b.openFraction : 1 - b.openFraction;
        } else {
            // activeBaffleVelocity: the force difference with each side's
            // own initial areas; only its sign moves the fraction (not
            // summed over processors: each one moves its own fraction, as
            // OpenFOAM does).
            scalar forceDiff = 0;
            for (label f = 0; f < static_cast<label>(b.initCyclicSf.size()); ++f)
                forceDiff += pc[own[cp.start + f]] * mag(b.initCyclicSf[f]);
            for (label f = 0; f < np.size; ++f) forceDiff -= pc[own[np.start + f]] * mag(b.nbrCyclicSf[f]);
            const scalar sgn = forceDiff >= 0 ? scalar(1) : scalar(-1);
            b.openFraction = std::max(
                std::min(b.openFraction + std::min(dt / b.openingTime, b.maxOpenFractionDelta) * (b.orientation * sgn),
                         scalar(1) - scalar(1e-6)),
                scalar(1e-6));
            log_ << "openFraction = " << num(b.openFraction) << "\n";
            af = b.openFraction;
        }
        const Patch& wp = fm.patches()[b.wall];
        std::vector<std::pair<label, Vec3>> faces;
        for (label f = 0; f < wp.size; ++f) faces.emplace_back(wp.start + f, (1 - af) * b.initWallSf[f]);
        // Both cyclic halves: the coupled (internal) faces and their
        // boundary copies.
        const auto scaleHalf = [&](label patchi, const std::vector<Vec3>& init) {
            const Patch& h = fm.patches()[patchi];
            for (label f = 0; f < h.size; ++f) {
                const Vec3 s = af * init[f];
                faces.emplace_back(fm.coupledFace(patchi, f), s);
                faces.emplace_back(h.start + f, s);
            }
        };
        scaleHalf(b.cyc, b.initCyclicSf);
        scaleHalf(b.nbr, b.nbrCyclicSf);
        fm.setFaceAreas(faces);
        b.curTimeIndex = ti;
        // Written with U (restarts read it back).
        char buf[32];
        std::snprintf(buf, sizeof(buf), "%.17g", static_cast<double>(b.openFraction));
        Udata_.patches[static_cast<std::size_t>(b.wall)].dict.setText("openFraction", buf);
    }
}

}  // namespace vela::solvers

namespace vela::solvers {

void IncompressibleSolver::readAcmiScales(double t0) {
    acmiScales_.clear();
    // (interFoam rescales the overlap itself, fv::AcmiScaling.)
    if (acmiScaleAllowed()) return;
    const PolyMesh& pm = *polyMesh_;
    for (std::size_t pi = 0; pi < pm.patches.size(); ++pi) {
        const Patch& p = pm.patches[pi];
        if (p.type != "cyclicACMI" || !p.coupling.acmiScale) continue;
        std::size_t nb = pm.patches.size();
        for (std::size_t q = 0; q < pm.patches.size(); ++q)
            if (pm.patches[q].name == p.coupling.neighbourPatch) nb = q;
        // OpenFOAM ignores (with a warning) the scale of the other half.
        if (nb < pi) continue;
        std::string app;
        case_.control().dict.readIfPresent("application", app);
        if (app != "pimpleFoam" && app != "simpleFoam")
            io::refuse("cyclicACMIScale", "cyclicACMI patch " + p.name +
                                              ": a time-varying scale is only supported by pimpleFoam and simpleFoam");
        AcmiScale s;
        s.patch = static_cast<label>(pi);
        s.fn = fv::Function1<scalar>::New("scale", *p.coupling.acmiScale);
        p.coupling.acmiScaleValue = s.fn->value(t0);
        acmiScales_.push_back(std::move(s));
    }
}

void IncompressibleSolver::updateAcmiScales() {
    if (acmiScales_.empty()) return;
    const long long ti = time_->timeIndex();
    if (ti == acmiScaleTimeIndex_) return;
    acmiScaleTimeIndex_ = ti;
    const PolyMesh& pm = *polyMesh_;
    bool changed = false;
    for (const AcmiScale& s : acmiScales_) {
        const scalar v = s.fn->value(time_->value());
        const Patch& p = pm.patches[static_cast<std::size_t>(s.patch)];
        if (v != p.coupling.acmiScaleValue) changed = true;
        p.coupling.acmiScaleValue = v;
    }
    if (!changed) return;
    // The areas from the masks at the new time and the unscaled faces.
    MeshGeometry g;
    g.faceCentres.resize(static_cast<std::size_t>(pm.nFaces()));
    g.faceAreas.resize(g.faceCentres.size());
    for (label f = 0; f < pm.nFaces(); ++f) faceCentreAndArea(pm, f, g.faceCentres[f], g.faceAreas[f]);
    FvMesh& fm = *mesh_;
    const label nIn = pm.nInternalFaces();
    std::vector<label> patchOf(static_cast<std::size_t>(pm.nFaces() - nIn), -1);
    for (std::size_t pi = 0; pi < pm.patches.size(); ++pi)
        for (label i = 0; i < pm.patches[pi].size; ++i)
            patchOf[static_cast<std::size_t>(pm.patches[pi].start + i - nIn)] = static_cast<label>(pi);
    std::vector<std::pair<label, Vec3>> faces;
    for (const auto& [f, sc] : acmiFaceScales(pm, g)) {
        const label pi = patchOf[static_cast<std::size_t>(f - nIn)];
        const label i = f - pm.patches[static_cast<std::size_t>(pi)].start;
        const Vec3 a = sc * g.faceAreas[f];
        if (fm.coupledPatch(pi)) faces.emplace_back(fm.coupledFace(pi, i), a);
        faces.emplace_back(fm.patches()[static_cast<std::size_t>(pi)].start + i, a);
    }
    fm.setFaceAreas(faces);
    if (turbulence_) turbulence_->acmiAreasChanged();
}

}  // namespace vela::solvers
